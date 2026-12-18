/*
 * seqSim -- Illumina sequencing simulation for gargammel
 *
 * Takes the fragments deamSim writes (or the amplicons adptSim writes, with
 * -amp), adds the adapters the way adptSim does, and simulates Illumina reads
 * with sequencing errors and calibrated quality scores the way art_illumina
 * does in amplicon mode.  It replaces the adptSim + art_illumina stage of
 * gargammel with one program that needs nothing but zlib.
 *
 * seqSim is a re-implementation of, and a derived work of, ART:
 *
 *   ART -- Artificial Read Transcription, Illumina Q version
 *   (art_illumina, MountRainier 2016-06-05)
 *   Copyright (c) 2008-2016 Weichun Huang, contributors Jason Myers (2011)
 *   License: GNU GPL version 3 or later
 *
 *   Huang W, Li L, Myers JR, Marth GT. "ART: a next-generation sequencing
 *   read simulator." Bioinformatics 28.4 (2012): 593-594.
 *
 * The read model (the per-position empirical quality-score distributions,
 * the quality-dependent substitution errors, the insertion/deletion model and
 * the amplicon read layout), the order in which it draws its random numbers
 * and its random number generator (glibc's rand(), as built into the copy of
 * art_illumina patched for gargammel) follow art_illumina as patched by
 * patches/art_illumina_gargammel.patch, so that given the same amplicons and
 * the same seed seqSim writes the same reads.  The built-in quality profiles
 * are ART's, embedded from src/seqsim_profiles/ (see seqSimProfiles.h).
 *
 * This program is free software: you can redistribute it and/or modify it
 * under the terms of the GNU General Public License as published by the Free
 * Software Foundation, either version 3 of the License, or (at your option)
 * any later version.  This program is distributed in the hope that it will
 * be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General
 * Public License for more details: <http://www.gnu.org/licenses/>.
 */

#include <cerrno>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <deque>
#include <future>
#include <iostream>
#include <map>
#include <memory>
#include <new>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

#include "seqSimProfiles.h"

using namespace std;

static const char* SEQSIM_VERSION = "1.0";

// The output files opened and not yet closed: after an error they hold only
// part of the reads, which fatal() says.
static vector<string> g_open_outputs;

static void fatal(const string& msg){
    cerr << "seqSim: error: " << msg << endl;
    if(!g_open_outputs.empty()){
        cerr << "seqSim: the output written so far is incomplete and should be deleted:";
        for(size_t i=0; i<g_open_outputs.size(); i++)
            cerr << " " << (g_open_outputs[i] == "-" ? string("(standard output)") : g_open_outputs[i]);
        cerr << endl;
    }
    exit(1);
}

/////////////////////////////////////////////////////////////////////////////
// Random numbers
//
// art_illumina draws all its random numbers in amplicon mode from rand(), and
// the gargammel copy carries a bit-exact re-implementation of glibc's rand()
// (TYPE_3 additive feedback generator, art_illumina_src/artrand.h).  The same
// generator is used here, so that a seed gives the same stream on every
// platform and the same stream art_illumina -rs would use.  adptSim pads
// short fragments with "ACGT"[rand()%4] after srand(seed); the padding draws
// come from a second, separately seeded instance of the same generator.
/////////////////////////////////////////////////////////////////////////////

static const int32_t ART_RAND_MAX = 2147483647;

class GlibcRand {
public:
    explicit GlibcRand(unsigned int seed=1){ srand(seed); }

    // glibc srand(): a Lehmer generator fills the state, then 310 values
    // are discarded.  A seed of 0 behaves like 1.
    void srand(unsigned int seed){
        r[0] = (seed == 0) ? 1u : seed;
        for(int i=1; i<31; i++){
            int32_t prev = (int32_t)r[i-1];
            int32_t hi = prev / 127773;
            int32_t lo = prev % 127773;
            int32_t word = 16807 * lo - 2836 * hi;
            if(word < 0) word += 2147483647;
            r[i] = (uint32_t)word;
        }
        f = 3;
        rear = 0;
        for(int i=0; i<310; i++) rand();
    }

    // x[n] = x[n-3] + x[n-31] (mod 2^32), returning x[n] >> 1
    inline int32_t rand(){
        uint32_t v = r[f] + r[rear];
        r[f] = v;
        if(++f >= 31) f = 0;
        if(++rear >= 31) rear = 0;
        return (int32_t)(v >> 1);
    }

    // ART's r_prob(): uniform on [0,1], both ends included
    inline double prob(){ return rand() / (double)ART_RAND_MAX; }

private:
    // the indices are size_t, not int, so that a store into r cannot alias
    // them and force the compiler to reload them on every draw
    uint32_t r[31];
    size_t f;
    size_t rear;
};

// ART's art_floor_nonneg() and art_ceil_nonneg(), for non-negative values
static inline double floor_nonneg(double v){ return (double)(long long)v; }
static inline double ceil_nonneg(double v){
    long long t = (long long)v;
    return (v > (double)t) ? (double)(t + 1) : (double)t;
}

// Every test art_illumina makes against a draw has the form "some monotone
// function of r_prob() against a constant".  Since r_prob() is r/ART_RAND_MAX
// for an integer r, each such test is equivalent to comparing r with an
// integer threshold, found here once by bisection on the very same double
// expression.  The hot loops then compare integers, with the same outcome
// for every r.

// The largest r in [0, ART_RAND_MAX] for which pred(r) holds, pred being true
// on a prefix [0, T] of the range; -1 if it fails already at 0.
template <class Pred> static int32_t last_true(Pred pred){
    if(!pred(0)) return -1;
    int32_t lo = 0, hi = ART_RAND_MAX;     // pred(lo) holds
    if(pred(hi)) return hi;
    while(hi - lo > 1){                    // pred(hi) fails
        int32_t mid = lo + (hi - lo) / 2;
        if(pred(mid)) lo = mid; else hi = mid;
    }
    return lo;
}
static inline double r2prob(int32_t r){ return r / (double)ART_RAND_MAX; }

/////////////////////////////////////////////////////////////////////////////
// Input: FASTA, plain or gzipped, from a file or a descriptor
/////////////////////////////////////////////////////////////////////////////

// "-", "/dev/stdin", "/dev/stdout", "/dev/fd/N", "fd:N" -> descriptor number,
// or -1 for an ordinary path.  The same spellings art_illumina accepts.
static int parse_fd_spec(const string& spec, bool for_write){
    if(spec.empty()) return -1;
    if(spec == "-") return for_write ? 1 : 0;
    if(spec == "/dev/stdin")  return 0;
    if(spec == "/dev/stdout") return 1;
    if(spec == "/dev/stderr") return 2;
    const char* num = NULL;
    if(spec.compare(0, 3, "fd:") == 0)                  num = spec.c_str() + 3;
    else if(spec.compare(0, 8, "/dev/fd/") == 0)        num = spec.c_str() + 8;
    else if(spec.compare(0, 14, "/proc/self/fd/") == 0) num = spec.c_str() + 14;
    if(num == NULL || *num == '\0') return -1;
    char* endp = NULL;
    long v = strtol(num, &endp, 10);
    if(endp == num || *endp != '\0' || v < 0 || v > 1000000) return -1;
    return (int)v;
}

// an existing file that is neither a regular file nor a directory (a device,
// a FIFO, a socket), or a descriptor: -o uses it as the output itself
static bool special_target(const string& spec){
    if(parse_fd_spec(spec, true) >= 0) return true;
    struct stat st;
    if(stat(spec.c_str(), &st) != 0) return false;
    return !S_ISREG(st.st_mode) && !S_ISDIR(st.st_mode);
}
static bool char_device(const string& spec){
    struct stat st;
    return stat(spec.c_str(), &st) == 0 && S_ISCHR(st.st_mode);
}

static bool has_gz_suffix(const string& s){
    return s.size() > 3 && s.compare(s.size()-3, 3, ".gz") == 0;
}

class FastaReader {
public:
    explicit FastaReader(const string& spec) : name(spec), buf(1<<20), bpos(0), blen(0), eof(false) {
        int fd = parse_fd_spec(spec, false);
        if(fd >= 0){
            int d = dup(fd);
            if(d < 0) fatal("cannot use descriptor "+spec+": "+strerror(errno));
            gz = gzdopen(d, "rb");
        }else{
            gz = gzopen(spec.c_str(), "rb");
        }
        if(gz == NULL) fatal("cannot open input "+spec);
        gzbuffer(gz, 256*1024);
    }
    ~FastaReader(){ if(gz) gzclose(gz); }

    // One record, art_illumina's readSeqFile::next_seq(): skip to the next
    // '>', the rest of that line is the header, then append lines (without a
    // trailing '\r') until one starts with '>'.
    bool next(string& header, string& seq){
        seq.clear();
        for(;;){
            if(!skip_to_header()) return false;
            if(!read_line(header)) return false;
            if(header.empty()) continue;
            string line;
            while(peek() >= 0 && peek() != '>'){
                if(!read_line(line)) break;
                if(!line.empty() && line[line.size()-1] == '\r') line.resize(line.size()-1);
                seq.append(line);
            }
            return true;
        }
    }

private:
    string name;
    gzFile gz;
    vector<char> buf;
    size_t bpos, blen;
    bool eof;

    bool fill(){
        if(eof) return false;
        int n = gzread(gz, &buf[0], (unsigned)buf.size());
        if(n < 0){
            int errnum = 0;
            const char* m = gzerror(gz, &errnum);
            fatal("cannot read input "+name+": "+(m ? m : "unknown error"));
        }
        if(n == 0){
            // zlib ends a gzip stream cut short like a complete one, but
            // leaves Z_BUF_ERROR ("unexpected end of file") behind
            int errnum = Z_OK;
            const char* m = gzerror(gz, &errnum);
            if(errnum != Z_OK)
                fatal("the input "+name+" is truncated or corrupt ("+(m ? m : "gzip error")+
                      "): it ends in the middle of a gzip stream");
            eof = true; bpos = blen = 0; return false;
        }
        blen = (size_t)n; bpos = 0;
        return true;
    }
    int peek(){
        if(bpos >= blen && !fill()) return -1;
        return (unsigned char)buf[bpos];
    }
    bool skip_to_header(){
        for(;;){
            if(bpos >= blen && !fill()) return false;
            const void* gt = memchr(&buf[bpos], '>', blen - bpos);
            if(gt != NULL){ bpos = (size_t)((const char*)gt - &buf[0]) + 1; return true; }
            bpos = blen;
        }
    }
    bool read_line(string& line){
        line.clear();
        bool got = false;
        for(;;){
            if(bpos >= blen && !fill()) return got;
            got = true;
            const void* nl = memchr(&buf[bpos], '\n', blen - bpos);
            if(nl != NULL){
                size_t idx = (size_t)((const char*)nl - &buf[0]);
                line.append(&buf[bpos], idx - bpos);
                bpos = idx + 1;
                return true;
            }
            line.append(&buf[bpos], blen - bpos);
            bpos = blen;
        }
    }
};

/////////////////////////////////////////////////////////////////////////////
// Output: buffered, optionally gzip
//
// Compressed output is written as a series of independent gzip members of a
// fixed uncompressed size (concatenated members are a valid gzip file, the
// same layout BGZF and pigz -i use).  Fixing the block size keeps the bytes
// independent of the number of threads, and lets the blocks be deflated in
// parallel with -t.
/////////////////////////////////////////////////////////////////////////////

class OutSink {
public:
    OutSink() : fd(-1), gz(false), level(6), threads(1), name("") {}
    // A destructor must not throw: while an error unwinds the stack, close()
    // would flush again, and a failed compression block rethrows its error
    // from the future, which ends in std::terminate.  So during an error the
    // file is just closed, without flushing and without leaving
    // g_open_outputs: it holds only part of the reads, and fatal() says so.
    ~OutSink(){
        if(std::uncaught_exception()){
            if(fd >= 0){ ::close(fd); fd = -1; }
            return;
        }
        try{ close(); }catch(...){}
    }

    void open(const string& spec, bool compress, int lvl, int nthreads){
        name = spec;
        gz = compress || has_gz_suffix(spec);
        level = lvl;
        threads = nthreads < 1 ? 1 : nthreads;
        int sfd = parse_fd_spec(spec, true);
        if(sfd >= 0){
            fd = dup(sfd);
            if(fd < 0) fatal("cannot use descriptor "+spec+": "+strerror(errno));
        }else{
            fd = ::open(spec.c_str(), O_WRONLY|O_CREAT|O_TRUNC, 0666);
            if(fd < 0) fatal("cannot open output file "+spec+": "+strerror(errno));
        }
        buf.reserve(gz ? GZBLOCK : PLAINBUF);
        g_open_outputs.push_back(spec);
    }

    bool is_open() const { return fd >= 0; }

    inline void write(const char* s, size_t n){
        buf.append(s, n);
        if(buf.size() >= (gz ? GZBLOCK : PLAINBUF)) flush_block();
    }

    void close(){
        if(fd < 0) return;
        flush_block();
        if(gz){
            while(!pending.empty()) write_pending_front();
        }
        if(::close(fd) != 0) fatal("cannot close "+name+": "+strerror(errno));
        fd = -1;
        for(size_t i=0; i<g_open_outputs.size(); i++)
            if(g_open_outputs[i] == name){ g_open_outputs.erase(g_open_outputs.begin() + i); break; }
    }

private:
    static const size_t GZBLOCK  = 4u << 20;  // uncompressed bytes per gzip member
    static const size_t PLAINBUF = 1u << 20;

    int fd;
    bool gz;
    int level;
    int threads;
    string name;
    string buf;
    deque< future<string> > pending;

    static string deflate_block(const string& in, int lvl){
        z_stream zs;
        memset(&zs, 0, sizeof(zs));
        // windowBits 15+16: a gzip header and trailer around raw deflate
        if(deflateInit2(&zs, lvl, Z_DEFLATED, 15+16, 8, Z_DEFAULT_STRATEGY) != Z_OK)
            throw runtime_error("zlib could not start compressing (deflateInit2 failed)");
        string out;
        out.resize(deflateBound(&zs, (uLong)in.size()));
        zs.next_in   = (Bytef*)in.data();
        zs.avail_in  = (uInt)in.size();
        zs.next_out  = (Bytef*)&out[0];
        zs.avail_out = (uInt)out.size();
        if(deflate(&zs, Z_FINISH) != Z_STREAM_END){ deflateEnd(&zs); throw runtime_error("zlib could not compress a block (deflate failed)"); }
        out.resize(zs.total_out);
        deflateEnd(&zs);
        return out;
    }

    void raw_write(const char* d, size_t n){
        size_t off = 0;
        while(off < n){
            ssize_t w = ::write(fd, d + off, n - off);
            if(w < 0){
                if(errno == EINTR) continue;
                fatal("cannot write to "+name+": "+strerror(errno));
            }
            off += (size_t)w;
        }
    }

    void write_pending_front(){
        string z = pending.front().get();
        pending.pop_front();
        raw_write(z.data(), z.size());
    }

    void flush_block(){
        if(buf.empty()) return;
        if(!gz){
            raw_write(buf.data(), buf.size());
            buf.clear();
            return;
        }
        if(threads <= 1){
            string z = deflate_block(buf, level);
            raw_write(z.data(), z.size());
            buf.clear();
            return;
        }
        while((int)pending.size() >= threads) write_pending_front();
        shared_ptr<string> block = make_shared<string>();
        block->swap(buf);
        buf.reserve(GZBLOCK);
        int lvl = level;
        try{
            pending.push_back(async(launch::async, [block, lvl](){ return deflate_block(*block, lvl); }));
        }catch(const system_error&){
            // no thread to be had: compress this block here, in order
            while(!pending.empty()) write_pending_front();
            string z = deflate_block(*block, lvl);
            raw_write(z.data(), z.size());
        }
    }
};

/////////////////////////////////////////////////////////////////////////////
// Quality profiles
/////////////////////////////////////////////////////////////////////////////

static const unsigned int MAX_DIST_NUMBER = 1000000;  // empdist::max_dist_number
static const int MAX_QUAL = 93;

// One read position.  art_illumina keeps the cumulative distribution as a
// std::map<cum,qual> on [0,1000000], draws cc = ceil(r_prob()*1000000) and
// takes the first breakpoint >= cc (map::lower_bound, clamped to the last).
// Here each breakpoint is turned into the largest r that reaches it, so a
// draw is resolved on r directly, through a table over the top bits of r
// that answers outright unless the bucket straddles a breakpoint.
struct PosDist {
    vector<int32_t> rmax;        // largest r whose cc is <= the breakpoint
    vector<unsigned char> qual;
    vector<unsigned char> lut;   // per bucket of 2^LUT_SHIFT values of r, or LUT_NONE
};
static const int LUT_SHIFT = 20;
static const unsigned char LUT_NONE = 255;

static inline size_t dist_index(const PosDist& d, int32_t r){
    size_t idx = 0, n = d.rmax.size();
    for(size_t k=0; k<n; k++) idx += (d.rmax[k] < r);
    if(idx >= n) idx = n - 1;
    return idx;
}

static inline int dist_lookup(const PosDist& d, int32_t r){
    unsigned char q = d.lut[(uint32_t)r >> LUT_SHIFT];
    if(q != LUT_NONE) return q;
    return d.qual[dist_index(d, r)];
}

struct Profile {
    string desc;
    vector< map<unsigned int, unsigned short> > maps;
    vector<PosDist> pos;
};

// art_illumina's empdist::read_emp_dist() with the combined ('.') profile:
// a pair of lines per read position, the quality scores, then their
// cumulative counts, rescaled onto [0, 1000000].
static void parse_profile(const string& text, const string& what, Profile& prof){
    prof.maps.clear();
    size_t p = 0, n = text.size();
    int linenum = 0;
    string line;
    while(p < n){
        size_t e = text.find('\n', p);
        if(e == string::npos) e = n;
        line.assign(text, p, e - p);
        p = e + 1;
        if(line.empty() || line[0] == '#' || line[0] != '.') continue;

        const char* s = line.c_str() + 1;
        char* endp;
        long read_pos = strtol(s, &endp, 10);
        if(endp == s) fatal("malformed quality profile "+what+": "+line.substr(0,40));
        if(read_pos != linenum){
            linenum = 0;
            if(read_pos != linenum) fatal("wrong format of the quality profile "+what+" (1)");
        }
        vector<unsigned short> qual;
        s = endp;
        for(;;){
            long v = strtol(s, &endp, 10);
            if(endp == s) break;
            if(v < 0 || v > 65535) fatal("bad quality score in profile "+what);
            qual.push_back((unsigned short)v);
            s = endp;
        }

        // the count line is whatever line comes next
        if(p >= n) fatal("wrong format of the quality profile "+what+" (2)");
        e = text.find('\n', p);
        if(e == string::npos) e = n;
        line.assign(text, p, e - p);
        p = e + 1;
        s = line.c_str();
        while(*s == ' ' || *s == '\t') s++;
        if(*s) s++;  // the symbol
        long read_pos2 = strtol(s, &endp, 10);
        if(endp == s || read_pos2 != linenum) fatal("wrong format of the quality profile "+what+" (2)");
        vector<unsigned long> count;
        s = endp;
        for(;;){
            unsigned long v = strtoul(s, &endp, 10);
            if(endp == s) break;
            count.push_back(v);
            s = endp;
        }
        if(count.size() != qual.size() || count.empty())
            fatal("wrong format of the quality profile "+what+" (3)");

        double denom = count[count.size()-1] / (double)MAX_DIST_NUMBER;
        map<unsigned int, unsigned short> dist;
        for(size_t i=0; i<count.size(); i++){
            unsigned int cc = (unsigned int)ceil(count[i] / denom);
            dist[cc] = qual[i];
        }
        if(!dist.empty()){
            linenum++;
            prof.maps.push_back(dist);
        }
    }
}

// The -qs/-qs2 shift and the -qL/-qU limits, as art_illumina applies them to
// every breakpoint of the profile.
static void shift_profile(Profile& prof, int shift, int minq, int maxq, bool first){
    for(size_t i=0; i<prof.maps.size(); i++){
        for(map<unsigned int, unsigned short>::iterator it=prof.maps[i].begin(); it!=prof.maps[i].end(); ++it){
            int q = it->second;
            if(shift != 0){
                if(shift < 0 && (-shift > q)) q = first ? minq : 0;
                else { q += shift; if(q > maxq) q = maxq; }
            }
            if(q < minq) q = minq;
            if(q > maxq) q = maxq;
            it->second = (unsigned short)q;
        }
    }
}

static inline unsigned int draw_cc(int32_t r){
    return (unsigned int)ceil_nonneg(r2prob(r) * MAX_DIST_NUMBER);
}

static void finalize_profile(Profile& prof){
    const uint32_t nbucket = ((uint32_t)ART_RAND_MAX >> LUT_SHIFT) + 1;
    prof.pos.assign(prof.maps.size(), PosDist());
    for(size_t i=0; i<prof.maps.size(); i++){
        PosDist& d = prof.pos[i];
        for(map<unsigned int, unsigned short>::const_iterator it=prof.maps[i].begin(); it!=prof.maps[i].end(); ++it){
            unsigned int key = it->first;
            // cc is non-decreasing in r, so {r : cc <= key} is a prefix
            d.rmax.push_back(last_true([key](int32_t r){ return draw_cc(r) <= key; }));
            d.qual.push_back((unsigned char)it->second);
        }
        d.lut.assign(nbucket, LUT_NONE);
        for(uint32_t b=0; b<nbucket; b++){
            int32_t lo = (int32_t)(b << LUT_SHIFT);
            int32_t hi = (int32_t)min((uint32_t)ART_RAND_MAX, lo + (1u << LUT_SHIFT) - 1);
            size_t a = dist_index(d, lo), z = dist_index(d, hi);
            if(a == z && d.qual[a] < LUT_NONE) d.lut[b] = d.qual[a];
        }
    }
}

// The built-in profiles of art_illumina -ss, by system and profile length
// (empdist::setdist()).  MinS has a first-read profile only.
struct BuiltIn { const char* sys; const char* longname; int len; const char* r1; const char* r2; };
static const BuiltIn BUILTINS[] = {
    { "GA1",  "Genome Analyzer I",     36,  "EmpR36R1",              "EmpR36R2" },
    { "GA1",  "Genome Analyzer I",     44,  "EmpR44R1",              "EmpR44R2" },
    { "GA2",  "Genome Analyzer II",    50,  "EmpR50R1",              "EmpR50R2" },
    { "GA2",  "Genome Analyzer II",    75,  "EmpR75R1",              "EmpR75R2" },
    { "HS10", "HiSeq 1000",            100, "Emp100R1",              "Emp100R2" },
    { "HS20", "HiSeq 2000",            100, "HiSeq2kL100R1",         "HiSeq2kL100R2" },
    { "HS25", "HiSeq 2500",            125, "HiSeq2500L125R1",       "HiSeq2500L125R2" },
    { "HS25", "HiSeq 2500",            150, "HiSeq2500L150R1filter", "HiSeq2500L150R2filter" },
    { "HSXn", "HiSeqX v2.5 PCR free",  150, "HiSeqXPCRfreeL150R1",   "HiSeqXPCRfreeL150R2" },
    { "HSXt", "HiSeqX v2.5 TruSeq",    150, "HiSeqXtruSeqL150R1",    "HiSeqXtruSeqL150R2" },
    { "MinS", "MiniSeq TruSeq",        50,  "MiniSeqTruSeqL50",      NULL },
    { "MSv1", "MiSeq v1",              250, "EmpMiSeq250R1",         "EmpMiSeq250R2" },
    { "MSv3", "MiSeq v3",              250, "MiSeqv3L250R1",         "MiSeqv3L250R2" },
    { "NS50", "NextSeq 500 v2",        75,  "NextSeq500v2L75R1",     "NextSeq500v2L75R2" },
    // Not from ART: measured by seqProf on Genome in a Bottle HG002 data, see
    // src/seqsim_profiles/README.md.
    { "NOV6", "NovaSeq 6000",          151, "NovaSeq6000L151R1",     "NovaSeq6000L151R2" },
    { "NOVX", "NovaSeq X",             150, "NovaSeqXL150R1",        "NovaSeqXL150R2" },
    { "AVTI", "Element AVITI",         150, "AVITIL150R1",           "AVITIL150R2" },
    { "BGI5", "BGISEQ-500",            100, "BGISEQ500L100R1",       "BGISEQ500L100R2" },
    { "G400", "DNBSEQ-G400",           150, "DNBSEQG400L150R1",      "DNBSEQG400L150R2" },
};
static const int NBUILTINS = sizeof(BUILTINS)/sizeof(BUILTINS[0]);

// Default insertion and deletion rates (per base; first read, then second
// read) of the systems whose profiles were measured by seqProf rather than
// taken from ART: the rates seqProf observed in the same data.  They are used
// unless -ir/-dr/-ir2/-dr2 or --noindel are given.  The ART systems keep
// art_illumina's defaults (-ir 9e-5 -dr 1.1e-4 -ir2 1.5e-4 -dr2 2.3e-4).
struct SystemIndels { const char* sys; double ir, dr, ir2, dr2; };
static const SystemIndels SYSTEM_INDELS[] = {
    { "NOV6", 6.25e-06, 7.88e-06, 8.04e-06, 9.87e-06 },
    { "NOVX", 8.16e-06, 8.82e-06, 9.25e-06, 1.03e-05 },
    { "AVTI", 2.39e-06, 2.02e-06, 2.31e-06, 1.77e-06 },
    { "BGI5", 6.37e-06, 3.71e-06, 4.32e-06, 4.76e-06 },
    { "G400", 1.73e-05, 2.61e-05, 2.48e-05, 3.3e-05  },
};
static const int NSYSTEM_INDELS = sizeof(SYSTEM_INDELS)/sizeof(SYSTEM_INDELS[0]);

static const SystemIndels* system_indels(const string& sys){
    for(int i=0; i<NSYSTEM_INDELS; i++)
        if(sys == SYSTEM_INDELS[i].sys) return &SYSTEM_INDELS[i];
    return NULL;
}

static string embedded_profile_text(const string& name){
    for(int i=0; i<seqSimNumEmbeddedProfiles; i++){
        const SeqSimEmbeddedProfile& e = seqSimEmbeddedProfiles[i];
        if(name != e.name) continue;
        string out(e.rawsize, '\0');
        uLongf dlen = (uLongf)e.rawsize;
        if(uncompress((Bytef*)&out[0], &dlen, e.zdata, (uLong)e.zsize) != Z_OK || dlen != e.rawsize)
            fatal("the embedded profile "+name+" is corrupt");
        return out;
    }
    fatal("no embedded profile named "+name);
    return "";
}

static string read_whole_file(const string& spec){
    gzFile f;
    int fd = parse_fd_spec(spec, false);
    if(fd >= 0){
        int d = dup(fd);
        if(d < 0) fatal("cannot use descriptor "+spec);
        f = gzdopen(d, "rb");
    }else{
        f = gzopen(spec.c_str(), "rb");
    }
    if(f == NULL) fatal("cannot open the quality profile "+spec);
    string out;
    vector<char> b(1<<16);
    int n;
    while((n = gzread(f, &b[0], (unsigned)b.size())) > 0) out.append(&b[0], n);
    if(n < 0) fatal("cannot read the quality profile "+spec);
    gzclose(f);
    return out;
}

// -ss: the profile of the smallest built-in length >= the read length
static const BuiltIn* pick_builtin(const string& sys, int read_len){
    const BuiltIn* best = NULL;
    int maxlen = 0;
    bool known = false;
    for(int i=0; i<NBUILTINS; i++){
        if(sys != BUILTINS[i].sys) continue;
        known = true;
        if(BUILTINS[i].len > maxlen) maxlen = BUILTINS[i].len;
        if(BUILTINS[i].len >= read_len && (best == NULL || BUILTINS[i].len < best->len)) best = &BUILTINS[i];
    }
    if(!known){
        string msg = "no built-in profile for the sequencing system \""+sys+"\"; the built-in profiles are:\n";
        for(int i=0; i<NBUILTINS; i++){
            char tmp[160];
            snprintf(tmp, sizeof(tmp), "\t%-5s %-22s %3dbp%s\n", BUILTINS[i].sys, BUILTINS[i].longname,
                     BUILTINS[i].len, BUILTINS[i].r2 ? "" : " (single-end only)");
            msg += tmp;
        }
        fatal(msg);
    }
    if(best == NULL){
        char tmp[200];
        snprintf(tmp, sizeof(tmp), "the read length (%d) is greater than the longest built-in profile for %s (%dbp)",
                 read_len, sys.c_str(), maxlen);
        fatal(tmp);
    }
    return best;
}

/////////////////////////////////////////////////////////////////////////////
// Indels: art_illumina's seqRead::set_rate(), get_indel(), get_indel_2()
// and ref2read(), with the table fix of patches/art_illumina_gargammel.patch
/////////////////////////////////////////////////////////////////////////////

// P(X > k) for X ~ Binomial(n, p): gsl_cdf_binomial_Q(k, p, n)
static double binomial_Q(unsigned int k, double p, unsigned int n){
    if(k >= n) return 0.0;
    if(p <= 0.0) return 0.0;
    if(p >= 1.0) return 1.0;
    if(k == 0) return -expm1((double)n * log1p(-p));
    double lq = log1p(-p), lp = log(p);
    double lgn = lgamma(n + 1.0);
    double s = 0.0;
    for(unsigned int j=k+1; j<=n; j++){
        double t = exp(lgn - lgamma(j + 1.0) - lgamma(n - j + 1.0) + j*lp + (n - j)*lq);
        s += t;
        if(t < s * 1e-18) break;
    }
    return s;
}

// rate[i] = P(X >= i+1): the probability that a read needs at least i+1 of
// them.  The table is cut at -k entries, or once the running sum of its
// entries reaches cdf_cutoff (which, at realistic rates, it never does).
static void set_rate(int read_len, double p, vector<double>& rate, int max_num, double cdf_cutoff=0.999999){
    rate.clear();
    if(max_num == 0) return;
    if(p < 1e-30) return;
    double p_cdf = 0;
    for(int i=0; i<read_len; i++){
        double tp = binomial_Q((unsigned)i, p, (unsigned)read_len);
        rate.push_back(tp);
        if(max_num > 0 && i+1 >= max_num) break;
        p_cdf += tp;
        if(p_cdf >= cdf_cutoff) break;
    }
}

// rate[i] >= r_prob()  <=>  r <= thr[i]
struct IndelRates {
    vector<double> ins, del;
    vector<int32_t> insT, delT;
    void thresholds(){
        insT.resize(ins.size());
        delT.resize(del.size());
        for(size_t i=0; i<ins.size(); i++){ double x = ins[i]; insT[i] = last_true([x](int32_t r){ return x >= r2prob(r); }); }
        for(size_t i=0; i<del.size(); i++){ double x = del[i]; delT[i] = last_true([x](int32_t r){ return x >= r2prob(r); }); }
    }
};

// One read: its indels, keyed by alignment column as in art_illumina's
// std::map<int,char> indel ('-' a deletion, a base an insertion).
struct Read {
    vector<signed char> col;   // per column: 0 none, '-' or the inserted base
    vector<int> used;          // columns set, to reset col cheaply
    string seq;
    string qual;               // phred+33
    vector<int> q;

    void init(int read_len){
        col.assign(2*read_len + 4, 0);
        used.reserve(read_len);
        seq.reserve(read_len);
        q.resize(read_len);
        qual.resize(read_len);
    }
    inline void clear_indels(){
        for(size_t i=0; i<used.size(); i++) col[used[i]] = 0;
        used.clear();
    }
    inline bool has(int k) const { return k >= 0 && k < (int)col.size() && col[k] != 0; }
    inline void set(int k, signed char c){ col[k] = c; used.push_back(k); }
};

static inline signed char ins_base(short b){
    switch(b){
    case 1: return 'A';
    case 2: return 'C';
    case 3: return 'G';
    case 4: return 'T';
    default: return 0;
    }
}

// get_indel(): deletions first, then insertions; returns #ins - #del
static int get_indel(Read& rd, const IndelRates& rt, int read_len, GlibcRand& rng){
    rd.clear_indels();
    int ins_len = 0, del_len = 0;
    for(int i=(int)rt.del.size()-1; i>=0; i--){
        if(rng.rand() <= rt.delT[i]){
            // positions 1..read_len-2 only; art_illumina would loop forever
            // if asked for more deletions than that
            if(i + 1 > read_len - 2) continue;
            del_len = i + 1;
            for(int j=i; j>=0;){
                int pos = (int)floor_nonneg((read_len - 1) * rng.prob());
                if(pos == 0) continue;
                if(!rd.has(pos)){ rd.set(pos, '-'); j--; }
            }
            break;
        }
    }
    for(int i=(int)rt.ins.size()-1; i>=0; i--){
        if((read_len - del_len - ins_len) < (i + 1)) continue;
        if(rng.rand() <= rt.insT[i]){
            ins_len = i + 1;
            for(int j=i; j>=0;){
                int pos = (int)floor_nonneg(rng.prob() * read_len);
                if(!rd.has(pos)){
                    signed char b = ins_base((short)ceil_nonneg(rng.prob() * 4));
                    // art_illumina records nothing for a draw of exactly 0
                    // (and then aborts on the short read); use an A instead
                    rd.set(pos, b ? b : 'A');
                    j--;
                }
            }
            break;
        }
    }
    return ins_len - del_len;
}

// get_indel_2(): insertions first, then deletions only if there was an
// insertion; returns #ins - #del
static int get_indel_2(Read& rd, const IndelRates& rt, int read_len, GlibcRand& rng){
    rd.clear_indels();
    int ins_len = 0, del_len = 0;
    for(int i=(int)rt.ins.size()-1; i>=0; i--){
        if(rng.rand() <= rt.insT[i]){
            ins_len = i + 1;
            for(int j=i; j>=0;){
                int pos = (int)floor_nonneg(rng.prob() * read_len);
                if(!rd.has(pos)){
                    signed char b = ins_base((short)ceil_nonneg(rng.prob() * 4));
                    rd.set(pos, b ? b : 'A');
                    j--;
                }
            }
            break;
        }
    }
    for(int i=(int)rt.del.size()-1; i>=0; i--){
        if(del_len == ins_len) break;
        if((read_len - del_len - ins_len) < (i + 1)) continue;
        if(rng.rand() <= rt.delT[i]){
            int freepos = 0;
            for(int k=1; k<=read_len-2; k++) if(!rd.has(k)) freepos++;
            if(i + 1 > freepos) continue;   // would never terminate in art_illumina
            del_len = i + 1;
            for(int j=i; j>=0;){
                int pos = (int)floor_nonneg((read_len - 1) * rng.prob());
                if(pos == 0) continue;
                if(!rd.has(pos)){ rd.set(pos, '-'); j--; }
            }
            break;
        }
    }
    return ins_len - del_len;
}

// Base tables for the template strands: art_illumina upper-cases the
// amplicon (after turning 'U' into 'T') and complements A/C/G/T, anything
// else becoming N on the reverse strand.
struct BaseTables {
    char fwd[256];
    char rev[256];
    BaseTables(){
        for(int i=0; i<256; i++){
            char c = (char)i;
            if(c == 'U') c = 'T';
            if(c >= 'a' && c <= 'z') c = (char)(c - 'a' + 'A');
            fwd[i] = c;
            switch(c){
            case 'A': rev[i] = 'T'; break;
            case 'C': rev[i] = 'G'; break;
            case 'G': rev[i] = 'C'; break;
            case 'T': rev[i] = 'A'; break;
            default:  rev[i] = 'N';
            }
        }
    }
};
static const BaseTables BT;

// ref2read(): walk the template, applying the indels by column.  `amp` is the
// raw amplicon, `rev` selects its reverse complement, `n` template bases.
static void ref2read(Read& rd, const string& amp, bool rev, int n){
    string& out = rd.seq;
    out.clear();
    const int L = (int)amp.size();
    const unsigned char* a = (const unsigned char*)amp.data();
    if(rd.used.empty()){
        out.resize(n);
        char* o = &out[0];
        if(!rev) for(int i=0; i<n; i++) o[i] = BT.fwd[a[i]];
        else     for(int i=0; i<n; i++) o[i] = BT.rev[a[L-1-i]];
        return;
    }
    const int ncol = (int)rd.col.size();
    int k = 0;
    for(int i=0; i<n;){
        signed char c = (k < ncol) ? rd.col[k] : 0;
        if(c == 0){
            out.push_back(rev ? BT.rev[a[L-1-i]] : BT.fwd[a[i]]);
            i++; k++;
        }else if(c == '-'){
            i++; k++;
        }else{
            out.push_back((char)c); k++;
        }
    }
    while(k < ncol && rd.col[k] != 0){
        out.push_back((char)rd.col[k]);
        k++;
    }
}

/////////////////////////////////////////////////////////////////////////////
// Sequencing errors: empdist::get_read_qual() and seqRead::add_error()
/////////////////////////////////////////////////////////////////////////////

static double PROB_ERR[MAX_QUAL+1];
// r_prob() < PROB_ERR[q]  <=>  r < ERR_THR[q]
static int32_t ERR_THR[MAX_QUAL+1];

static inline void draw_quals(Read& rd, const Profile& prof, int read_len, GlibcRand& rng){
    for(int i=0; i<read_len; i++){
        rd.q[i] = dist_lookup(prof.pos[i], rng.rand());
    }
}

static inline char rand_base(GlibcRand& rng){
    switch((short)ceil_nonneg(rng.prob() * 4)){
    case 1: return 'A';
    case 2: return 'C';
    case 3: return 'G';
    case 4: return 'T';
    default: return 'N';
    }
}

static inline void add_errors(Read& rd, GlibcRand& rng){
    string& s = rd.seq;
    for(size_t i=0; i<s.size(); i++){
        if(s[i] == 'N'){ rd.q[i] = 1; continue; }
        if(rng.rand() < ERR_THR[rd.q[i]]){
            char achar = s[i];
            while(s[i] == achar) achar = rand_base(rng);
            s[i] = achar;
        }
    }
    for(size_t i=0; i<s.size(); i++) rd.qual[i] = (char)(rd.q[i] + 33);
}

/////////////////////////////////////////////////////////////////////////////
// adptSim: fragment -> amplicon
/////////////////////////////////////////////////////////////////////////////

// libgab's reverseComplement(), which adptSim uses: A, C, G, T (either
// case) and N only, anything else is an error.
struct StrictComplement {
    char t[256];
    StrictComplement(){
        memset(t, 0, sizeof(t));
        t[(int)'A']='T'; t[(int)'C']='G'; t[(int)'G']='C'; t[(int)'T']='A';
        t[(int)'a']='t'; t[(int)'c']='g'; t[(int)'g']='c'; t[(int)'t']='a';
        t[(int)'N']='N';
    }
};
static const StrictComplement SC;

static void revcomp_strict(const string& in, string& out){
    const size_t n = in.size();
    out.resize(n);
    const unsigned char* s = (const unsigned char*)in.data();
    char* o = n ? &out[0] : NULL;
    char bad = 0;
    for(size_t i=0; i<n; i++){
        char c = SC.t[s[i]];
        o[n-1-i] = c;
        if(c == 0) bad = 1;
    }
    if(bad){
        for(size_t i=0; i<n; i++)
            if(SC.t[s[i]] == 0) fatal(string("invalid base '")+(char)s[i]+"' (adptSim accepts A, C, G, T and N only)");
    }
}

/////////////////////////////////////////////////////////////////////////////

static void usage(ostream& os){
    os <<
"\n"
"seqSim " << SEQSIM_VERSION << ": Illumina read simulation for gargammel, a re-implementation of\n"
"ART's art_illumina (amplicon mode) with adptSim's adapter step built in.\n"
"\n"
"Usage:  seqSim [options] -l [read length] [fasta file]\n"
"\n"
"  The input is a fasta file, plain or gzipped, or - for stdin (also /dev/stdin,\n"
"  /dev/fd/N, fd:N; -i [file] works too). By default it holds the fragments\n"
"  deamSim writes: each one is turned into an amplicon by adding the adapters as\n"
"  adptSim does (and padded with random bases if still shorter than the read).\n"
"  With -amp it holds amplicons as adptSim -arts/-artp writes them, as given to\n"
"  art_illumina -amp.\n"
"\n"
"  Input:\n"
"    -amp               The input holds amplicons, not fragments (art_illumina -amp)\n"
"    -f [seq]           Adapter read after the forward read  (adptSim -f, default:\n"
"                       AGATCGGAAGAGCACACGTCTGAACTCCAGTCACCGATTCGATCTCGTATGCCGTCTTCTGCTTG)\n"
"    -s [seq]           Adapter read after the reverse read  (adptSim -s, default:\n"
"                       AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTT)\n"
"\n"
"  Reads:\n"
"    -l [length]        Read length (required)\n"
"    -p                 Paired-end reads (default: single-end)\n"
"    -c [n]             Reads (or read pairs) per fragment/amplicon (default: 1)\n"
"    -ss [system]       Built-in quality profile (default: HS25):\n"
"                         GA1  Genome Analyzer I (36bp, 44bp)   GA2  Genome Analyzer II (50bp, 75bp)\n"
"                         HS10 HiSeq 1000 (100bp)                HS20 HiSeq 2000 (100bp)\n"
"                         HS25 HiSeq 2500 (125bp, 150bp)         HSXn HiSeqX PCR free (150bp)\n"
"                         HSXt HiSeqX TruSeq (150bp)             MinS MiniSeq TruSeq (50bp, single-end)\n"
"                         MSv1 MiSeq v1 (250bp)                  MSv3 MiSeq v3 (250bp)\n"
"                         NS50 NextSeq500 v2 (75bp)\n"
"                       Measured on Genome in a Bottle HG002 with seqProf (not from ART),\n"
"                       with their own default indel rates (see -ir):\n"
"                         NOV6 NovaSeq 6000 (151bp)              NOVX NovaSeq X (150bp)\n"
"                         AVTI Element AVITI (150bp)             BGI5 BGISEQ-500 (100bp)\n"
"                         G400 DNBSEQ-G400 (150bp)\n"
"    -1 [file]          First-read quality profile, in ART's format (overrides -ss)\n"
"    -2 [file]          Second-read quality profile (required with -1 and -p)\n"
"    -qs [n]            Shift every first-read quality score by n (art_illumina -qs)\n"
"    -qs2 [n]           Shift every second-read quality score by n (art_illumina -qs2)\n"
"    -qL [n] / -qU [n]  Minimum / maximum quality score (default: 0 / 93)\n"
"    -ir [rate]         First-read insertion rate  (default: 0.00009)\n"
"    -dr [rate]         First-read deletion rate   (default: 0.00011)\n"
"    -ir2 [rate]        Second-read insertion rate (default: 0.00015)\n"
"    -dr2 [rate]        Second-read deletion rate  (default: 0.00023)\n"
"                       These four defaults are art_illumina's.  With -ss NOV6, NOVX, AVTI, BGI5\n"
"                       or G400 the defaults are instead the rates measured for that system\n"
"                       (NOV6: 6.25e-6 7.88e-6 8.04e-6 9.87e-6; NOVX: 8.16e-6 8.82e-6 9.25e-6 1.03e-5;\n"
"                       AVTI: 2.39e-6 2.02e-6 2.31e-6 1.77e-6; BGI5: 6.37e-6 3.71e-6 4.32e-6 4.76e-6;\n"
"                       G400: 1.73e-5 2.61e-5 2.48e-5 3.3e-5, in the order -ir -dr -ir2 -dr2)\n"
"    --noindel          No insertions or deletions (same as -ir 0 -dr 0 -ir2 0 -dr2 0)\n"
"    -k [n]             Maximum number of insertions, and of deletions, per read\n"
"    -nf [n]            Drop reads whose template has >= n Ns, 0 to keep them (default: 1)\n"
"    -d [tag]           Tag put in front of the read number in the read names\n"
"\n"
"  Output:\n"
"    -o [prefix]        Write [prefix].fq (single-end) or [prefix]1.fq and [prefix]2.fq\n"
"                       (paired-end), with .gz appended when compressing; -o - is stdout\n"
"                       (single-end). A prefix that is a device or a FIFO is written to\n"
"                       as it is: -o /dev/null discards the reads, single- or paired-end\n"
"    --fq1 [file]       Write the (first) reads to [file] instead; - is stdout\n"
"    --fq2 [file]       Write the second reads to [file] instead\n"
"    -gz                Compress the output with gzip\n"
"    -gzl [1-9]         gzip compression level (default: 6; implies -gz)\n"
"                       A destination ending in .gz is always compressed.\n"
"    -t [n]             Threads compressing each output file (default: 1); the\n"
"                       output is the same whatever the number of threads\n"
"    -q                 Quiet, no summary on stderr (warnings are still given)\n"
"\n"
"  Random numbers:\n"
"    --seed [int]       Seed for the reads (default: the clock); same stream as\n"
"                       art_illumina -rs [int] (-rs is accepted as well)\n"
"    --adptseed [int]   Seed for the random bases padding short fragments; same as\n"
"                       adptSim --seed [int] (default: derived from --seed)\n"
"\n"
"  Other:\n"
"    --profiles         List the built-in quality profiles\n"
"    --dumpprofile [name]  Print an embedded profile (as named by --profiles)\n"
"    -h, --help         This message\n"
"\n"
"  Given the same amplicons and the same seed, seqSim writes the same reads as\n"
"  the art_illumina built by gargammel (art_illumina -amp -na -c [n] -rs [seed]);\n"
"  without -amp it also does what adptSim does, and with --adptseed set to the\n"
"  seed given to adptSim the reads are those of adptSim followed by art_illumina.\n"
"\n"
"  seqSim is derived from ART (art_illumina, MountRainier 2016-06-05), Copyright\n"
"  (c) 2008-2016 Weichun Huang, and uses ART's built-in quality profiles. Like\n"
"  ART it is distributed under the GNU GPL version 3 or later. If you use it,\n"
"  please cite ART as well as gargammel:\n"
"    Huang W, Li L, Myers JR, Marth GT. \"ART: a next-generation sequencing read\n"
"    simulator.\" Bioinformatics 28.4 (2012): 593-594.\n"
"\n";
}

static bool parse_int(const char* s, long& v){
    char* e;
    errno = 0;
    v = strtol(s, &e, 10);
    return e != s && *e == '\0' && errno == 0;
}
static bool parse_double(const char* s, double& v){
    char* e;
    errno = 0;
    v = strtod(s, &e);
    return e != s && *e == '\0' && errno == 0;
}

static int seqsim_main(int argc, char* argv[]){
    string adapterF = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACCGATTCGATCTCGTATGCCGTCTTCTGCTTG";
    string adapterR = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTT";
    bool amplicon = false;
    bool adapterGiven = false;
    int read_len = 0;
    bool paired = false;
    long read_count = 1;
    string seqsys = "";
    string qprof1 = "", qprof2 = "";
    int qs = 0, qs2 = 0;
    int minq = 0, maxq = MAX_QUAL;
    double insRate = 0.00009, delRate = 0.00011, insRate2 = 0.00015, delRate2 = 0.00023;
    bool insGiven = false, delGiven = false, insGiven2 = false, delGiven2 = false;
    bool noindel = false;
    int maxNumIndel = -1;
    int max_num_n = 1;
    string idtag = "";
    string outprefix = "", fq1 = "", fq2 = "";
    bool gzout = false;
    int gzlevel = 6;
    int threads = 1;
    bool quiet = false;
    bool seedGiven = false, adptSeedGiven = false;
    unsigned int seed = 0, adptSeed = 0;
    string input = "";

    if(argc == 1){ usage(cout); return 1; }

    for(int i=1; i<argc; i++){
        string a = argv[i];
        bool hasNext = (i + 1 < argc);
        long lv; double dv;
#define NEXTARG() do{ if(!hasNext) fatal("option "+a+" needs an argument"); i++; }while(0)
        if(a == "-h" || a == "--help" || a == "-help"){ usage(cout); return 0; }
        else if(a == "--profiles"){
            for(int k=0; k<NBUILTINS; k++){
                printf("%s\t%s\t%d\t%s\t%s\n", BUILTINS[k].sys, BUILTINS[k].longname, BUILTINS[k].len,
                       BUILTINS[k].r1, BUILTINS[k].r2 ? BUILTINS[k].r2 : "-");
            }
            return 0;
        }
        else if(a == "--dumpprofile"){ NEXTARG(); string t = embedded_profile_text(argv[i]); fwrite(t.data(), 1, t.size(), stdout); return 0; }
        else if(a == "-amp" || a == "--amplicon"){ amplicon = true; }
        else if(a == "-f"){ NEXTARG(); adapterF = argv[i]; adapterGiven = true; }
        else if(a == "-s"){ NEXTARG(); adapterR = argv[i]; adapterGiven = true; }
        else if(a == "-l" || a == "--len"){ NEXTARG(); if(!parse_int(argv[i], lv) || lv <= 0 || lv > 100000) fatal("-l needs a positive read length"); read_len = (int)lv; }
        else if(a == "-p" || a == "--paired"){ paired = true; }
        else if(a == "-c" || a == "--rcount"){ NEXTARG(); if(!parse_int(argv[i], lv) || lv < 0) fatal("-c needs a non-negative integer"); if(lv > LONG_MAX/2) fatal("-c is too large"); read_count = lv; }
        else if(a == "-ss" || a == "--seqSys"){ NEXTARG(); seqsys = argv[i]; }
        else if(a == "-1" || a == "--qprof1"){ NEXTARG(); qprof1 = argv[i]; }
        else if(a == "-2" || a == "--qprof2"){ NEXTARG(); qprof2 = argv[i]; }
        else if(a == "-qs" || a == "--qShift"){ NEXTARG(); if(!parse_int(argv[i], lv)) fatal("-qs needs an integer"); qs = (int)lv; }
        else if(a == "-qs2" || a == "--qShift2"){ NEXTARG(); if(!parse_int(argv[i], lv)) fatal("-qs2 needs an integer"); qs2 = (int)lv; }
        else if(a == "-qL" || a == "--minQ"){ NEXTARG(); if(!parse_int(argv[i], lv) || lv < 0 || lv > MAX_QUAL) fatal("-qL must be in [0,93]"); minq = (int)lv; }
        else if(a == "-qU" || a == "--maxQ"){ NEXTARG(); if(!parse_int(argv[i], lv) || lv <= 0 || lv > MAX_QUAL) fatal("-qU must be in [1,93]"); maxq = (int)lv; }
        else if(a == "-ir" || a == "--insRate"){ NEXTARG(); if(!parse_double(argv[i], dv) || dv < 0 || dv > 1) fatal("-ir needs a rate in [0,1]"); insRate = dv; insGiven = true; }
        else if(a == "-dr" || a == "--delRate"){ NEXTARG(); if(!parse_double(argv[i], dv) || dv < 0 || dv > 1) fatal("-dr needs a rate in [0,1]"); delRate = dv; delGiven = true; }
        else if(a == "-ir2" || a == "--insRate2"){ NEXTARG(); if(!parse_double(argv[i], dv) || dv < 0 || dv > 1) fatal("-ir2 needs a rate in [0,1]"); insRate2 = dv; insGiven2 = true; }
        else if(a == "-dr2" || a == "--delRate2"){ NEXTARG(); if(!parse_double(argv[i], dv) || dv < 0 || dv > 1) fatal("-dr2 needs a rate in [0,1]"); delRate2 = dv; delGiven2 = true; }
        else if(a == "--noindel"){ noindel = true; }
        else if(a == "-k" || a == "--maxIndel"){ NEXTARG(); if(!parse_int(argv[i], lv)) fatal("-k needs an integer"); maxNumIndel = (int)lv; }
        else if(a == "-nf" || a == "--maskN"){ NEXTARG(); if(!parse_int(argv[i], lv)) fatal("-nf needs an integer"); max_num_n = (int)lv; }
        else if(a == "-d" || a == "--id"){ NEXTARG(); idtag = argv[i]; }
        else if(a == "-o" || a == "--out"){ NEXTARG(); outprefix = argv[i]; }
        else if(a == "--fq1"){ NEXTARG(); fq1 = argv[i]; }
        else if(a == "--fq2"){ NEXTARG(); fq2 = argv[i]; }
        else if(a == "-gz" || a == "--gzip"){ gzout = true; }
        else if(a == "-gzl" || a == "--gzipLevel"){ NEXTARG(); if(!parse_int(argv[i], lv) || lv < 1 || lv > 9) fatal("-gzl must be in [1,9]"); gzlevel = (int)lv; gzout = true; }
        else if(a == "-t" || a == "--threads"){ NEXTARG(); if(!parse_int(argv[i], lv) || lv < 1 || lv > 256) fatal("-t needs a number of threads"); threads = (int)lv; }
        else if(a == "-q" || a == "--quiet"){ quiet = true; }
        else if(a == "--seed" || a == "-rs" || a == "--rndSeed"){
            // art_illumina takes abs(atoi()): the value is cut to an int
            // first, which matters for seeds above 2^31-1
            NEXTARG(); if(!parse_int(argv[i], lv)) fatal(a+" needs an integer");
            int iv = (int)(uint32_t)(unsigned long)lv;
            seed = iv < 0 ? (unsigned int)(-(long long)iv) : (unsigned int)iv;
            seedGiven = true;
        }
        else if(a == "--adptseed"){ NEXTARG(); if(!parse_int(argv[i], lv)) fatal("--adptseed needs an integer"); adptSeed = (unsigned int)lv; adptSeedGiven = true; }
        else if(a == "-i" || a == "--in"){ NEXTARG(); input = argv[i]; }
        else if(a.size() > 1 && a[0] == '-'){ fatal("unknown option "+a+" (see seqSim --help)"); }
        else if(i == argc - 1 && input.empty()){ input = a; }
        else { fatal("unexpected argument "+a+" (see seqSim --help)"); }
#undef NEXTARG
    }

    if(input.empty()) fatal("no input fasta given (use - for stdin)");
    if(read_len <= 0) fatal("the read length must be given with -l");
    if(outprefix.empty() && fq1.empty()) fatal("no output given, use -o [prefix] or --fq1/--fq2");
    if(amplicon && adapterGiven) cerr << "seqSim: warning: -f/-s are ignored with -amp, the amplicons already carry their adapters" << endl;
    if(adptSeedGiven && amplicon) cerr << "seqSim: warning: --adptseed is ignored with -amp" << endl;
    if(noindel){ insRate = delRate = insRate2 = delRate2 = 0; }
    if(max_num_n > read_len) fatal("the -nf cutoff is greater than the read length");
    if(minq > maxq) fatal("-qL is greater than -qU");

    // art_illumina -rs takes abs(atoi()); without a seed it uses the clock
    if(!seedGiven) seed = (unsigned int)time(NULL);
    if(!adptSeedGiven) adptSeed = seed ^ 0x9E3779B9u;
    GlibcRand rng(seed);
    GlibcRand padrng(adptSeed);

    for(int q=0; q<=MAX_QUAL; q++){
        PROB_ERR[q] = pow(10, -q/(double)10);
        double p = PROB_ERR[q];
        ERR_THR[q] = last_true([p](int32_t r){ return r2prob(r) < p; }) + 1;
    }

    // ---- profiles ----
    Profile prof1, prof2;
    bool sysIndels = false;   // the indel rates of a seqProf-profiled system are in use
    if(!qprof1.empty()){
        if(!seqsys.empty()) cerr << "seqSim: warning: -ss is ignored as a custom quality profile was given" << endl;
        if(paired && qprof2.empty()) fatal("please provide the second-read quality profile with -2");
        parse_profile(read_whole_file(qprof1), qprof1, prof1);
        prof1.desc = qprof1;
        if(paired){
            parse_profile(read_whole_file(qprof2), qprof2, prof2);
            prof2.desc = qprof2;
        }
    }else{
        if(!qprof2.empty()) fatal("please provide the first-read quality profile with -1");
        if(seqsys.empty()) seqsys = "HS25";
        const BuiltIn* b = pick_builtin(seqsys, read_len);
        // The systems profiled by seqProf come with the indel rates measured in the
        // same data; a rate given on the command line, or --noindel, wins.
        const SystemIndels* si = system_indels(b->sys);
        if(si != NULL && !noindel){
            if(!insGiven)  insRate  = si->ir;
            if(!delGiven)  delRate  = si->dr;
            if(!insGiven2) insRate2 = si->ir2;
            if(!delGiven2) delRate2 = si->dr2;
            sysIndels = true;
        }
        parse_profile(embedded_profile_text(b->r1), b->r1, prof1);
        prof1.desc = string(b->sys)+" ("+b->longname+") built-in profile "+b->r1;
        if(paired){
            if(b->r2 == NULL) fatal("the built-in "+seqsys+" profile is single-end only");
            parse_profile(embedded_profile_text(b->r2), b->r2, prof2);
            prof2.desc = string(b->sys)+" ("+b->longname+") built-in profile "+b->r2;
        }
    }
    if(prof1.maps.empty()) fatal(prof1.desc+" is not a valid quality profile");
    if(read_len > (int)prof1.maps.size()){
        char t[200];
        snprintf(t, sizeof(t), "the read length, %d, exceeds the maximum first read profile length, %d", read_len, (int)prof1.maps.size());
        fatal(t);
    }
    if(paired){
        if(prof2.maps.empty()) fatal(prof2.desc+" is not a valid quality profile");
        if(read_len > (int)prof2.maps.size()){
            char t[200];
            snprintf(t, sizeof(t), "the read length, %d, exceeds the maximum second read profile length, %d", read_len, (int)prof2.maps.size());
            fatal(t);
        }
        if(prof1.maps.size() != prof2.maps.size()) fatal("the first and second read profiles have different lengths");
    }
    shift_profile(prof1, qs, minq, maxq, true);
    finalize_profile(prof1);
    if(paired){
        shift_profile(prof2, qs2, minq, maxq, false);
        finalize_profile(prof2);
    }

    // ---- indel tables ----
    IndelRates rates1, rates2;
    set_rate(read_len, insRate, rates1.ins, maxNumIndel);
    set_rate(read_len, delRate, rates1.del, maxNumIndel);
    set_rate(read_len, insRate2, rates2.ins, maxNumIndel);
    set_rate(read_len, delRate2, rates2.del, maxNumIndel);
    rates1.thresholds();
    rates2.thresholds();

    // ---- output ----
    string gzsfx = gzout ? ".gz" : "";
    string out1 = fq1, out2 = fq2;
    if(out1.empty()){
        if(parse_fd_spec(outprefix, true) == 1){
            if(paired) fatal("-o - cannot carry both reads of a pair on stdout; use --fq1/--fq2");
            out1 = "-";
        }else if(special_target(outprefix)){
            // -o /dev/null, a FIFO, a terminal...: written to as it is, no
            // suffix; only /dev/null-like devices can take both reads
            if(paired && !char_device(outprefix))
                fatal("-o "+outprefix+" is not a regular file: paired-end reads need --fq1 and --fq2");
            out1 = outprefix;
        }else{
            out1 = paired ? outprefix+"1.fq"+gzsfx : outprefix+".fq"+gzsfx;
        }
    }
    if(paired && out2.empty()){
        if(outprefix.empty() || parse_fd_spec(outprefix, true) == 1) fatal("paired-end reads need --fq2 (or -o [prefix])");
        out2 = special_target(outprefix) ? outprefix : outprefix+"2.fq"+gzsfx;
    }
    OutSink sink1, sink2;
    sink1.open(out1, gzout, gzlevel, threads);
    if(paired) sink2.open(out2, gzout, gzlevel, threads);

    // ---- simulation ----
    FastaReader reader(input);
    string header, seq, id, amp, seqf, seqr, tmp, rec;
    Read r1, r2;
    r1.init(read_len);
    r2.init(read_len);
    long long nrec = 0, nreads = 0, nmasked = 0, nshort = 0, nredraw = 0;
    const string pad = "ACGT";

    while(reader.next(header, seq)){
        nrec++;
        // the first word of the defline, at most 250 characters
        size_t b = header.find_first_not_of(" \t\n\v\f\r");
        if(b == string::npos) id.clear();
        else {
            size_t e = header.find_first_of(" \t\n\v\f\r", b);
            id = header.substr(b, e == string::npos ? string::npos : e - b);
        }
        if(id.size() > 250) id.resize(250);

        if(amplicon){
            amp.swap(seq);
        }else{
            // adptSim: adapter after each end, cut to the read length,
            // random bases if still too short
            for(size_t k=0; k<seq.size(); k++) if(seq[k] >= 'a' && seq[k] <= 'z') seq[k] = (char)(seq[k] - 'a' + 'A');
            revcomp_strict(seq, seqr);
            seqf = seq;
            if((int)seqf.size() < read_len){ seqf += adapterF; seqf.resize(min(seqf.size(), (size_t)read_len)); }
            else seqf.resize(read_len);
            while((int)seqf.size() < read_len) seqf.push_back(pad[padrng.rand() % 4]);
            if((int)seqr.size() < read_len){ seqr += adapterR; seqr.resize(min(seqr.size(), (size_t)read_len)); }
            else seqr.resize(read_len);
            while((int)seqr.size() < read_len) seqr.push_back(pad[padrng.rand() % 4]);
            if(paired){
                revcomp_strict(seqr, tmp);
                amp.assign(seqf);
                amp.append(tmp);
            }else{
                amp.swap(seqf);
            }
        }

        const int L = (int)amp.size();
        if(read_len > L){
            nshort++;
            cerr << "seqSim: warning: the sequence " << id << " (length " << L
                 << "bp) is skipped as it is shorter than the read length (" << read_len << "bp)" << endl;
            continue;
        }

        // 'N' masking (art::mask_n_region): a read is dropped when the
        // read_len window of the template it starts from holds >= -nf Ns
        bool mask1 = false, mask2 = false;
        if(max_num_n > 0){
            int nn = 0;
            const unsigned char* a = (const unsigned char*)amp.data();
            for(int k=0; k<read_len; k++) if(BT.fwd[a[k]] == 'N') nn++;
            mask1 = nn >= max_num_n;
            if(paired){
                nn = 0;
                for(int k=L-read_len; k<L; k++) if(BT.fwd[a[k]] == 'N') nn++;
                mask2 = nn >= max_num_n;
            }
        }

        if(paired){
            for(long t=2*read_count; t>0; t-=2){
                // art::next_pair_ampread_indel_cmp()
                int s1 = get_indel(r1, rates1, read_len, rng);
                int s2 = get_indel(r2, rates2, read_len, rng);
                if(read_len - s1 > L) s1 = get_indel_2(r1, rates1, read_len, rng);
                if(read_len - s2 > L) s2 = get_indel_2(r2, rates2, read_len, rng);
                // a pair dropped for Ns is dropped here, before anything else
                // is drawn, as art_illumina does
                if(mask1 || mask2){ nmasked++; continue; }
                // get_indel_2 can still give more deletions than insertions
                // and a template too short for them.  art_illumina then
                // builds the read from what there is, and stops with "the
                // number of bases is not equal to the number of quality
                // scores" unless that happens to be read_len bases; seqSim
                // draws the indels again instead of stopping
                ref2read(r1, amp, false, min(read_len - s1, L));
                while((int)r1.seq.size() != read_len){
                    s1 = get_indel_2(r1, rates1, read_len, rng); nredraw++;
                    ref2read(r1, amp, false, min(read_len - s1, L));
                }
                ref2read(r2, amp, true, min(read_len - s2, L));
                while((int)r2.seq.size() != read_len){
                    s2 = get_indel_2(r2, rates2, read_len, rng); nredraw++;
                    ref2read(r2, amp, true, min(read_len - s2, L));
                }

                draw_quals(r1, prof1, read_len, rng);
                draw_quals(r2, prof2, read_len, rng);
                add_errors(r1, rng);
                add_errors(r2, rng);

                char num[32];
                int nl = snprintf(num, sizeof(num), "%ld", t);
                rec.clear();
                rec += '@'; rec += id; rec += '-'; rec += idtag; rec.append(num, nl); rec += "/1\n";
                rec += r1.seq; rec += "\n+\n"; rec += r1.qual; rec += '\n';
                sink1.write(rec.data(), rec.size());
                rec.clear();
                rec += '@'; rec += id; rec += '-'; rec += idtag; rec.append(num, nl); rec += "/2\n";
                rec += r2.seq; rec += "\n+\n"; rec += r2.qual; rec += '\n';
                sink2.write(rec.data(), rec.size());
                nreads++;
            }
        }else{
            for(long t=read_count; t>0; t--){
                // art::next_ampread_indel()
                int s1 = (read_len == L) ? get_indel_2(r1, rates1, read_len, rng)
                                         : get_indel(r1, rates1, read_len, rng);
                if(s1 < 0 && read_len - s1 > L) s1 = get_indel_2(r1, rates1, read_len, rng);
                if(mask1){ nmasked++; continue; }
                // (see the paired-end case: art_illumina would stop here)
                ref2read(r1, amp, false, min(read_len - s1, L));
                while((int)r1.seq.size() != read_len){
                    s1 = get_indel_2(r1, rates1, read_len, rng); nredraw++;
                    ref2read(r1, amp, false, min(read_len - s1, L));
                }

                draw_quals(r1, prof1, read_len, rng);
                add_errors(r1, rng);

                char num[32];
                int nl = snprintf(num, sizeof(num), "%ld", t);
                rec.clear();
                rec += '@'; rec += id; rec += '-'; rec += idtag; rec.append(num, nl); rec += '\n';
                rec += r1.seq; rec += "\n+\n"; rec += r1.qual; rec += '\n';
                sink1.write(rec.data(), rec.size());
                nreads++;
            }
        }
    }

    sink1.close();
    if(paired) sink2.close();

    // not a summary but a warning that the reads are not art_illumina's, so
    // it is given even with -q
    if(nredraw)
        cerr << "seqSim: " << nredraw << " indel draw(s) left a template too short for the read and were redrawn;"
             << " art_illumina stops with an error on these, so from the first one on the reads differ from what it would give" << endl;
    if(!quiet){
        cerr << "seqSim: " << nrec << (amplicon ? " amplicons" : " fragments") << " read, "
             << nreads << (paired ? " read pairs" : " reads") << " written";
        if(nmasked) cerr << ", " << nmasked << " dropped for Ns";
        if(nshort)  cerr << ", " << nshort << " sequences too short";
        cerr << endl;
        cerr << "seqSim: quality profile: " << prof1.desc;
        if(paired) cerr << " / " << prof2.desc;
        cerr << endl;
        cerr << "seqSim: seed " << seed;
        if(!amplicon) cerr << ", adapter padding seed " << adptSeed;
        cerr << endl;
        if(sysIndels)
            cerr << "seqSim: indel rates of " << seqsys << ": -ir " << insRate << " -dr " << delRate
                 << " -ir2 " << insRate2 << " -dr2 " << delRate2 << endl;
        cerr << "seqSim: output " << out1;
        if(paired) cerr << " " << out2;
        cerr << endl;
    }
    return 0;
}

int main(int argc, char* argv[]){
    // errors thrown rather than reported through fatal(): out of memory, no
    // thread for -t, zlib failing in a compression thread
    try{
        return seqsim_main(argc, argv);
    }catch(const bad_alloc&){
        fatal("out of memory");
    }catch(const system_error& e){
        fatal(string("system error: ")+e.what());
    }catch(const exception& e){
        fatal(e.what());
    }
    return 1;
}
