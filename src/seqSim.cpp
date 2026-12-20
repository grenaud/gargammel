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
 * Not from ART: the measured error model (--errmodel, and the built-in models
 * of the systems profiled with seqProf), which draws substitution types and
 * indel events of measured rates and lengths in place of art_illumina's
 * uniform substitutions and 1bp indels.  It has its own code path and draws;
 * whenever it is not in use, the reads are art_illumina's as above.
 *
 * This program is free software: you can redistribute it and/or modify it
 * under the terms of the GNU General Public License as published by the Free
 * Software Foundation, either version 3 of the License, or (at your option)
 * any later version.  This program is distributed in the hope that it will
 * be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General
 * Public License for more details: <http://www.gnu.org/licenses/>.
 */

#include <algorithm>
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

// keeps a rarely taken path out of the loop that calls it
#if defined(__GNUC__)
#define SEQSIM_NOINLINE __attribute__((noinline))
#else
#define SEQSIM_NOINLINE
#endif

class GlibcRand {
public:
    explicit GlibcRand(unsigned int seed=1){ srand(seed); }

    // glibc srand(): a Lehmer generator fills the state, then 310 values
    // are discarded.  A seed of 0 behaves like 1.
    void srand(unsigned int seed){
        uint32_t r[31];
        r[0] = (seed == 0) ? 1u : seed;
        for(int i=1; i<31; i++){
            int32_t prev = (int32_t)r[i-1];
            int32_t hi = prev / 127773;
            int32_t lo = prev % 127773;
            int32_t word = 16807 * lo - 2836 * hi;
            if(word < 0) word += 2147483647;
            r[i] = (uint32_t)word;
        }
        // glibc's ring buffer: x[n] = r[f] + r[rear] is stored in r[f]
        size_t f = 3, rear = 0;
        for(int i=0; i<310; i++){
            r[f] += r[rear];
            if(++f >= 31) f = 0;
            if(++rear >= 31) rear = 0;
        }
        // the same state laid out linearly, oldest first: x[0] = x[n-31]
        // is r[f], x[28] = x[n-3] is r[rear]
        for(size_t k=0; k<HIST; k++) x[k] = r[(f + k) % 31];
        pos = end = HIST;
    }

    // x[n] = x[n-3] + x[n-31] (mod 2^32), returning x[n] >> 1
    inline int32_t rand(){
        if(pos == end) refill();
        return (int32_t)(x[pos++] >> 1);
    }

    // ART's r_prob(): uniform on [0,1], both ends included
    inline double prob(){ return rand() / (double)ART_RAND_MAX; }

    // Draws one value at a time, j = 0, 1, ..., n-1, and stops after the
    // first one with rand() <= thr[j]; returns that j, or n when none passed
    // (all n draws are then used up).  The same draws, in the same order, as
    // calling rand() in a loop.
    inline size_t first_le(const int32_t* thr, size_t n){
        size_t j = 0;
        while(j < n){
            if(pos == end) refill();
            size_t m = end - pos;
            if(m > n - j) m = n - j;
            const uint32_t* p = x + pos;
            const int32_t* t = thr + j;
            size_t k = 0;
            // eight at a time, without a branch per draw, until a group
            // holds a draw that passes; then one at a time from there
            for(; k + 8 <= m; k += 8){
                unsigned hit = 0;
                for(size_t u=0; u<8; u++) hit |= (unsigned)((int32_t)(p[k+u] >> 1) <= t[k+u]);
                if(hit) break;
            }
            for(; k<m; k++){
                if((int32_t)(p[k] >> 1) <= t[k]){ pos += k + 1; return j + k; }
            }
            pos += m;
            j += m;
        }
        return n;
    }

    // For hot loops: the read position copied into a local, so that it
    // stays in a register however the loop stores to memory; written back
    // when the cursor goes out of scope.  Same values, same order as rand().
    class Cursor {
    public:
        explicit Cursor(GlibcRand& gen) : g(gen), p(gen.pos), e(gen.end), x(gen.x) {}
        ~Cursor(){ g.pos = p; }
        inline int32_t rand(){
            if(p == e){ g.pos = p; g.refill(); p = g.pos; e = g.end; }
            return (int32_t)(x[p++] >> 1);
        }
        inline double prob(){ return rand() / (double)ART_RAND_MAX; }
    private:
        Cursor(const Cursor&);
        Cursor& operator=(const Cursor&);
        GlibcRand& g;
        size_t p, e;
        const uint32_t* x;
    };

private:
    // The generator runs ahead in blocks: x[pos..end) are values computed
    // but not handed out yet, each block followed on from the 31 values
    // before it.  Values are handed out in the order they are computed, so
    // the stream is exactly glibc's.
    static const size_t HIST  = 31;
    static const size_t BLOCK = 3 * 682;   // a multiple of 3
    uint32_t x[HIST + BLOCK];
    size_t pos, end;

    // x[i] = x[i-3] + x[i-31], with the three running lags kept in
    // registers rather than read back from the values just stored
    SEQSIM_NOINLINE void refill(){
        memmove(x, x + end - HIST, HIST * sizeof(uint32_t));
        uint32_t a = x[HIST-3], b = x[HIST-2], c = x[HIST-1];
        for(size_t i=HIST; i<HIST+BLOCK; i+=3){
            a += x[i-HIST];   x[i]   = a;
            b += x[i+1-HIST]; x[i+1] = b;
            c += x[i+2-HIST]; x[i+2] = c;
        }
        pos = HIST;
        end = HIST + BLOCK;
    }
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
            while(peek() >= 0 && peek() != '>'){
                // the line goes straight onto seq, less a trailing '\r'
                size_t start = seq.size();
                if(!append_line(seq)) break;
                if(seq.size() > start && seq[seq.size()-1] == '\r') seq.resize(seq.size()-1);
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
        // zlib ends a gzip stream cut short like a complete one, but leaves
        // Z_BUF_ERROR ("unexpected end of file") behind. Look after every read:
        // zlib 1.3.2 sets it on the read that returns the last bytes and clears
        // it again before the next call, so a check made only when gzread
        // returns 0 misses it.
        {
            int errnum = Z_OK;
            const char* m = gzerror(gz, &errnum);
            if(errnum != Z_OK)
                fatal("the input "+name+" is truncated or corrupt ("+(m ? m : "gzip error")+
                      "): it ends in the middle of a gzip stream");
        }
        if(n == 0){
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
        return append_line(line);
    }
    // appends the rest of the line, without its '\n', to out
    bool append_line(string& out){
        bool got = false;
        for(;;){
            if(bpos >= blen && !fill()) return got;
            got = true;
            const void* nl = memchr(&buf[bpos], '\n', blen - bpos);
            if(nl != NULL){
                size_t idx = (size_t)((const char*)nl - &buf[0]);
                out.append(&buf[bpos], idx - bpos);
                bpos = idx + 1;
                return true;
            }
            out.append(&buf[bpos], blen - bpos);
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
    OutSink() : fd(-1), gz(false), level(6), threads(1), name(""), buf(NULL), len(0), cap(0), limit(PLAINBUF) {}
    // A destructor must not throw: while an error unwinds the stack, close()
    // would flush again, and a failed compression block rethrows its error
    // from the future, which ends in std::terminate.  So during an error the
    // file is just closed, without flushing and without leaving
    // g_open_outputs: it holds only part of the reads, and fatal() says so.
    ~OutSink(){
        if(std::uncaught_exception()){
            if(fd >= 0){ ::close(fd); fd = -1; }
            free(buf);
            return;
        }
        try{ close(); }catch(...){}
        free(buf);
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
        limit = gz ? GZBLOCK : PLAINBUF;
        grow(limit);
        g_open_outputs.push_back(spec);
    }

    bool is_open() const { return fd >= 0; }

    // A record is written straight into the buffer: room(n) gives space for
    // n bytes at its end, commit(p) ends the record at p.  The buffer goes
    // out once it holds `limit` bytes or more, after the record that reached
    // that, so the blocks are the same as with write().
    inline char* room(size_t n){
        if(cap - len < n) grow(len + n);
        return buf + len;
    }
    inline void commit(const char* p){
        len = (size_t)(p - buf);
        if(len >= limit) flush_block();
    }

    inline void write(const char* s, size_t n){
        char* p = room(n);
        memcpy(p, s, n);
        commit(p + n);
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
    char* buf;          // malloc()ed, len bytes used of cap
    size_t len, cap;
    size_t limit;
    deque< future<string> > pending;

    void grow(size_t need){
        size_t ncap = cap ? cap : limit;
        while(ncap < need) ncap *= 2;
        if(ncap == cap) return;
        char* nb = (char*)realloc(buf, ncap);
        if(nb == NULL) throw bad_alloc();
        buf = nb;
        cap = ncap;
    }

    static string deflate_block(const char* in, size_t n, int lvl){
        z_stream zs;
        memset(&zs, 0, sizeof(zs));
        // windowBits 15+16: a gzip header and trailer around raw deflate
        if(deflateInit2(&zs, lvl, Z_DEFLATED, 15+16, 8, Z_DEFAULT_STRATEGY) != Z_OK)
            throw runtime_error("zlib could not start compressing (deflateInit2 failed)");
        string out;
        out.resize(deflateBound(&zs, (uLong)n));
        zs.next_in   = (Bytef*)in;
        zs.avail_in  = (uInt)n;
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
        if(len == 0) return;
        if(!gz){
            raw_write(buf, len);
            len = 0;
            return;
        }
        if(threads <= 1){
            string z = deflate_block(buf, len, level);
            raw_write(z.data(), z.size());
            len = 0;
            return;
        }
        while((int)pending.size() >= threads) write_pending_front();
        // the block goes to the compressing thread, which frees it (and
        // should the shared_ptr fail to be made, it frees it at once)
        char* b = buf;
        size_t n = len;
        buf = NULL; len = 0; cap = 0;
        shared_ptr<char> block(b, free);
        grow(limit);
        int lvl = level;
        try{
            pending.push_back(async(launch::async, [block, n, lvl](){ return deflate_block(block.get(), n, lvl); }));
        }catch(const system_error&){
            // no thread to be had: compress this block here, in order
            while(!pending.empty()) write_pending_front();
            string z = deflate_block(block.get(), n, lvl);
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
};
static const int LUT_SHIFT = 20;
static const uint32_t LUT_NBUCKET = ((uint32_t)ART_RAND_MAX >> LUT_SHIFT) + 1;
static const unsigned char LUT_NONE = 255;

static inline size_t dist_index(const PosDist& d, int32_t r){
    size_t idx = 0, n = d.rmax.size();
    for(size_t k=0; k<n; k++) idx += (d.rmax[k] < r);
    if(idx >= n) idx = n - 1;
    return idx;
}

struct Profile {
    string desc;
    vector< map<unsigned int, unsigned short> > maps;
    vector<PosDist> pos;
    // the bucket tables of all positions in one array, LUT_NBUCKET entries
    // per position: the quality of every r in the bucket, or LUT_NONE
    vector<unsigned char> lut;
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
    const uint32_t nbucket = LUT_NBUCKET;
    prof.pos.assign(prof.maps.size(), PosDist());
    prof.lut.assign(prof.maps.size() * (size_t)nbucket, LUT_NONE);
    for(size_t i=0; i<prof.maps.size(); i++){
        PosDist& d = prof.pos[i];
        for(map<unsigned int, unsigned short>::const_iterator it=prof.maps[i].begin(); it!=prof.maps[i].end(); ++it){
            unsigned int key = it->first;
            // cc is non-decreasing in r, so {r : cc <= key} is a prefix
            d.rmax.push_back(last_true([key](int32_t r){ return draw_cc(r) <= key; }));
            d.qual.push_back((unsigned char)it->second);
        }
        unsigned char* lut = &prof.lut[i * (size_t)nbucket];
        for(uint32_t b=0; b<nbucket; b++){
            int32_t lo = (int32_t)(b << LUT_SHIFT);
            int32_t hi = (int32_t)min((uint32_t)ART_RAND_MAX, lo + (1u << LUT_SHIFT) - 1);
            size_t a = dist_index(d, lo), z = dist_index(d, hi);
            if(a == z && d.qual[a] < LUT_NONE) lut[b] = d.qual[a];
        }
    }
}

// The built-in profiles of art_illumina -ss, by system and profile length
// (empdist::setdist()).  MinS has a first-read profile only.  `model` names
// the embedded error model of the systems measured with seqProf (used unless
// --art-errors is given), NULL for art_illumina's systems.
struct BuiltIn { const char* sys; const char* longname; int len; const char* r1; const char* r2; const char* model; };
static const BuiltIn BUILTINS[] = {
    { "GA1",  "Genome Analyzer I",     36,  "EmpR36R1",              "EmpR36R2",              NULL },
    { "GA1",  "Genome Analyzer I",     44,  "EmpR44R1",              "EmpR44R2",              NULL },
    { "GA2",  "Genome Analyzer II",    50,  "EmpR50R1",              "EmpR50R2",              NULL },
    { "GA2",  "Genome Analyzer II",    75,  "EmpR75R1",              "EmpR75R2",              NULL },
    { "HS10", "HiSeq 1000",            100, "Emp100R1",              "Emp100R2",              NULL },
    { "HS20", "HiSeq 2000",            100, "HiSeq2kL100R1",         "HiSeq2kL100R2",         NULL },
    { "HS25", "HiSeq 2500",            125, "HiSeq2500L125R1",       "HiSeq2500L125R2",       NULL },
    { "HS25", "HiSeq 2500",            150, "HiSeq2500L150R1filter", "HiSeq2500L150R2filter", NULL },
    { "HSXn", "HiSeqX v2.5 PCR free",  150, "HiSeqXPCRfreeL150R1",   "HiSeqXPCRfreeL150R2",   NULL },
    { "HSXt", "HiSeqX v2.5 TruSeq",    150, "HiSeqXtruSeqL150R1",    "HiSeqXtruSeqL150R2",    NULL },
    { "MinS", "MiniSeq TruSeq",        50,  "MiniSeqTruSeqL50",      NULL,                    NULL },
    { "MSv1", "MiSeq v1",              250, "EmpMiSeq250R1",         "EmpMiSeq250R2",         NULL },
    { "MSv3", "MiSeq v3",              250, "MiSeqv3L250R1",         "MiSeqv3L250R2",         NULL },
    { "NS50", "NextSeq 500 v2",        75,  "NextSeq500v2L75R1",     "NextSeq500v2L75R2",     NULL },
    // Not from ART: measured by seqProf on Genome in a Bottle HG002 data, see
    // src/seqsim_profiles/README.md.
    { "NOV6", "NovaSeq 6000",          151, "NovaSeq6000L151R1",     "NovaSeq6000L151R2",     "NovaSeq6000L151errmodel" },
    { "NOVX", "NovaSeq X",             150, "NovaSeqXL150R1",        "NovaSeqXL150R2",        "NovaSeqXL150errmodel" },
    { "AVTI", "Element AVITI",         150, "AVITIL150R1",           "AVITIL150R2",           "AVITIL150errmodel" },
    { "BGI5", "BGISEQ-500",            100, "BGISEQ500L100R1",       "BGISEQ500L100R2",       "BGISEQ500L100errmodel" },
    { "G400", "DNBSEQ-G400",           150, "DNBSEQG400L150R1",      "DNBSEQG400L150R2",      "DNBSEQG400L150errmodel" },
};
static const int NBUILTINS = sizeof(BUILTINS)/sizeof(BUILTINS[0]);

// Default insertion and deletion rates (per base; first read, then second
// read) of the systems whose profiles were measured by seqProf rather than
// taken from ART, for art_illumina's indel model (--art-errors): the rates of
// inserted and deleted bases seqProf observed in the same data.  They are used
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

static string read_whole_file(const string& spec, const string& what="the quality profile"){
    gzFile f;
    int fd = parse_fd_spec(spec, false);
    if(fd >= 0){
        int d = dup(fd);
        if(d < 0) fatal("cannot use descriptor "+spec);
        f = gzdopen(d, "rb");
    }else{
        f = gzopen(spec.c_str(), "rb");
    }
    if(f == NULL) fatal("cannot open "+what+" "+spec);
    string out;
    vector<char> b(1<<16);
    int n;
    for(;;){
        n = gzread(f, &b[0], (unsigned)b.size());
        if(n < 0) fatal("cannot read "+what+" "+spec);
        int errnum = Z_OK;  // checked after every read, as in the input reader (zlib 1.3.2 clears it)
        gzerror(f, &errnum);
        if(errnum != Z_OK) fatal(what+" "+spec+" is truncated or corrupt");
        if(n == 0) break;
        out.append(&b[0], n);
    }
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

// rate[i] >= r_prob()  <=>  r <= thr[i].  The thresholds are kept in reverse
// order, insR[j] = thr[n-1-j], since art_illumina tries the largest number of
// indels first.
struct IndelRates {
    vector<double> ins, del;
    vector<int32_t> insR, delR;
    void thresholds(){
        insR.resize(ins.size());
        delR.resize(del.size());
        for(size_t i=0; i<ins.size(); i++){ double x = ins[i]; insR[ins.size()-1-i] = last_true([x](int32_t r){ return x >= r2prob(r); }); }
        for(size_t i=0; i<del.size(); i++){ double x = del[i]; delR[del.size()-1-i] = last_true([x](int32_t r){ return x >= r2prob(r); }); }
    }
};

// art_illumina's "for(i=n-1; i>=0; i--) if(r_prob() <= rate[i]) ...", drawing
// for the i < lim only (i = n-1 down to 0 when lim >= n): the first i whose
// draw passes, or -1 when none does.  One draw per i tried, as there.
static inline int scan_rates(const vector<int32_t>& rev, int lim, GlibcRand& rng){
    const int n = (int)rev.size();
    const int top = (lim < n) ? lim : n;
    if(top <= 0) return -1;
    const size_t j0 = (size_t)(n - top);
    const size_t j = j0 + rng.first_le(&rev[j0], (size_t)top);
    return (j >= (size_t)n) ? -1 : n - 1 - (int)j;
}

// An indel of the measured error model (--errmodel), in read coordinates:
// an insertion of `len` bases that become read bases pos..pos+len-1, or a
// deletion of `len` template bases just before read base pos.  [lo, hi] is
// what it takes up on a doubled axis (read base i at 2i+1, the boundary
// before it at 2i), so that two events overlap, or touch, exactly when their
// ranges meet.
struct ModelEvent { int pos, len, lo, hi; bool ins; };

// One read: its indels, keyed by alignment column as in art_illumina's
// std::map<int,char> indel ('-' a deletion, a base an insertion).
struct Read {
    vector<signed char> col;   // per column: 0 none, '-' or the inserted base
    vector<int> used;          // columns set, to reset col cheaply
    vector<ModelEvent> ev;     // the indels of the error model path instead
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
    for(int top=(int)rt.delR.size();;){
        int i = scan_rates(rt.delR, top, rng);
        if(i < 0) break;
        // positions 1..read_len-2 only; art_illumina would loop forever
        // if asked for more deletions than that (the draw is used up and
        // the next smaller number tried)
        if(i + 1 > read_len - 2){ top = i; continue; }
        del_len = i + 1;
        for(int j=i; j>=0;){
            int pos = (int)floor_nonneg((read_len - 1) * rng.prob());
            if(pos == 0) continue;
            if(!rd.has(pos)){ rd.set(pos, '-'); j--; }
        }
        break;
    }
    // no draw for the i with (read_len - del_len - ins_len) < (i + 1)
    int i = scan_rates(rt.insR, read_len - del_len, rng);
    if(i >= 0){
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
    }
    return ins_len - del_len;
}

// get_indel_2(): insertions first, then deletions only if there was an
// insertion; returns #ins - #del
static int get_indel_2(Read& rd, const IndelRates& rt, int read_len, GlibcRand& rng){
    rd.clear_indels();
    int ins_len = 0, del_len = 0;
    int i = scan_rates(rt.insR, INT_MAX, rng);
    if(i >= 0){
        ins_len = i + 1;
        for(int j=i; j>=0;){
            int pos = (int)floor_nonneg(rng.prob() * read_len);
            if(!rd.has(pos)){
                signed char b = ins_base((short)ceil_nonneg(rng.prob() * 4));
                rd.set(pos, b ? b : 'A');
                j--;
            }
        }
    }
    // art_illumina stops before any draw while del_len == ins_len, so only
    // after an insertion; no draw for the i with
    // (read_len - del_len - ins_len) < (i + 1)
    if(ins_len == 0) return 0;
    int freepos = -1;
    for(int top=read_len - ins_len;;){
        int k = scan_rates(rt.delR, top, rng);
        if(k < 0) break;
        if(freepos < 0){
            freepos = 0;
            for(int c=1; c<=read_len-2; c++) if(!rd.has(c)) freepos++;
        }
        // would never terminate in art_illumina (the draw is used up and the
        // next smaller number tried)
        if(k + 1 > freepos){ top = k; continue; }
        del_len = k + 1;
        for(int j=k; j>=0;){
            int pos = (int)floor_nonneg((read_len - 1) * rng.prob());
            if(pos == 0) continue;
            if(!rd.has(pos)){ rd.set(pos, '-'); j--; }
        }
        break;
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

// one draw per read position, in order
static inline void draw_quals(Read& rd, const Profile& prof, int read_len, GlibcRand& rng){
    GlibcRand::Cursor c(rng);
    const unsigned char* lut = prof.lut.data();
    int* q = rd.q.data();
    for(int i=0; i<read_len; i++, lut += LUT_NBUCKET){
        int32_t r = c.rand();
        unsigned char v = lut[(uint32_t)r >> LUT_SHIFT];
        if(v == LUT_NONE){
            const PosDist& d = prof.pos[i];
            v = d.qual[dist_index(d, r)];
        }
        q[i] = v;
    }
}

template <class Rng> static inline char rand_base(Rng& rng){
    switch((short)ceil_nonneg(rng.prob() * 4)){
    case 1: return 'A';
    case 2: return 'C';
    case 3: return 'G';
    case 4: return 'T';
    default: return 'N';
    }
}

// One draw per base that is not an N (an N gets quality 1 and no draw), and
// for an error further draws until the base changes; then the phred+33
// quality string.
static inline void add_errors(Read& rd, GlibcRand& rng){
    GlibcRand::Cursor c(rng);
    const size_t n = rd.seq.size();
    char* s = &rd.seq[0];
    int* q = rd.q.data();
    char* qs = &rd.qual[0];
    for(size_t i=0; i<n; i++){
        if(s[i] == 'N'){ q[i] = 1; qs[i] = (char)(1 + 33); continue; }
        if(c.rand() < ERR_THR[q[i]]){
            char achar = s[i];
            while(s[i] == achar) achar = rand_base(c);
            s[i] = achar;
        }
        qs[i] = (char)(q[i] + 33);
    }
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

/////////////////////////////////////////////////////////////////////////////
// The measured error model (--errmodel; built in for the systems measured
// with seqProf).  Not art_illumina's: the qualities still come from the
// profile, but which base a substitution gives, and how the error rate of a
// quality is shared between the template bases, follow the substitutions
// seqProf counted, and the indels are events of measured rates and lengths.
// art_illumina's model (above) is left as it is for every other run.
/////////////////////////////////////////////////////////////////////////////

// one read's part of the model file, as read
struct ErrModelRead {
    bool any, has_length, has_bases, has_subst, has_ins, has_del;
    uint64_t length;
    uint64_t bases[4];                // reference bases compared: A C G T
    uint64_t subst[4][4];             // [reference base][read base]
    map<uint64_t,uint64_t> ins, del;  // events by length
    ErrModelRead() : any(false), has_length(false), has_bases(false), has_subst(false),
                     has_ins(false), has_del(false), length(0) {
        memset(bases, 0, sizeof(bases));
        memset(subst, 0, sizeof(subst));
    }
};
struct ErrModel { ErrModelRead rd[2]; };

static const char* const MODEL_BASES = "ACGT";

static bool parse_u64(const string& s, uint64_t& v){
    if(s.empty() || s.size() > 20) return false;
    for(size_t i=0; i<s.size(); i++) if(s[i] < '0' || s[i] > '9') return false;
    errno = 0;
    char* e;
    unsigned long long x = strtoull(s.c_str(), &e, 10);
    if(errno != 0 || *e != '\0') return false;
    v = (uint64_t)x;
    return true;
}

// The model file (written by seqProf as [prefix]errmodel.txt): a first line
// "#seqSim error model 1", then tab-separated lines in any order, '#'
// comments and blank lines ignored:
//   length <read> <L>
//   bases  <read> <A> <C> <G> <T>
//   subst  <read> <A>C> <A>G> <A>T> <C>A> <C>G> <C>T> <G>A> <G>C> <G>T> <T>A> <T>C> <T>G>
//   ins    <read> [<length> <events>]...
//   del    <read> [<length> <events>]...
// <read> being R1 or R2.  Unknown keys are skipped (later versions may add
// some); a malformed known line is an error.
static void parse_errmodel(const string& text, const string& what, ErrModel& m){
    size_t p = 0, n = text.size();
    int linenum = 0;
    bool first = true;
    string line;
    vector<string> f;
    while(p < n){
        size_t e = text.find('\n', p);
        if(e == string::npos) e = n;
        line.assign(text, p, e - p);
        p = e + 1;
        linenum++;
        size_t z = line.find_last_not_of(" \t\r");
        if(z == string::npos) continue;          // blank
        line.resize(z + 1);
        if(first){
            first = false;
            const string magic = "#seqSim error model ";
            if(line.compare(0, magic.size(), magic) != 0)
                fatal(what+" is not a seqSim error model (its first line is not \"#seqSim error model 1\")");
            string ver = line.substr(magic.size());
            long v;
            if(!parse_int(ver.c_str(), v) || v != 1)
                fatal(what+": version \""+ver+"\" of the error model format is not supported (this seqSim reads version 1)");
            continue;
        }
        if(line[0] == '#') continue;
        f.clear();
        for(size_t a=0;;){
            size_t t = line.find('\t', a);
            f.push_back(line.substr(a, t == string::npos ? string::npos : t - a));
            if(t == string::npos) break;
            a = t + 1;
        }
        const string& key = f[0];
        if(key != "length" && key != "bases" && key != "subst" && key != "ins" && key != "del") continue;
        char ln[32];
        snprintf(ln, sizeof(ln), "%d", linenum);
        const string bad = what+", line "+ln+" (\""+line.substr(0, 60)+(line.size() > 60 ? "..." : "")+"\"): ";
        int r = (f.size() < 2) ? -1 : (f[1] == "R1") ? 0 : (f[1] == "R2") ? 1 : -1;
        if(r < 0) fatal(bad+"the second field must be the read, R1 or R2");
        ErrModelRead& d = m.rd[r];
        if(key == "length"){
            if(d.has_length) fatal(bad+"a second length line for "+f[1]);
            if(f.size() != 3 || !parse_u64(f[2], d.length) || d.length == 0)
                fatal(bad+"expected \"length\", the read and a positive length");
            d.has_length = true;
        }else if(key == "bases"){
            if(d.has_bases) fatal(bad+"a second bases line for "+f[1]);
            if(f.size() != 6) fatal(bad+"expected \"bases\", the read and 4 counts (A C G T)");
            for(int k=0; k<4; k++)
                if(!parse_u64(f[2+k], d.bases[k])) fatal(bad+"the counts must be non-negative integers");
            d.has_bases = true;
        }else if(key == "subst"){
            if(d.has_subst) fatal(bad+"a second subst line for "+f[1]);
            if(f.size() != 14)
                fatal(bad+"expected \"subst\", the read and 12 counts (A>C A>G A>T C>A C>G C>T G>A G>C G>T T>A T>C T>G)");
            int k = 2;
            for(int a=0; a<4; a++) for(int b=0; b<4; b++){
                if(a == b) continue;
                if(!parse_u64(f[k++], d.subst[a][b])) fatal(bad+"the counts must be non-negative integers");
            }
            d.has_subst = true;
        }else{
            const bool ins = (key == "ins");
            bool& has = ins ? d.has_ins : d.has_del;
            map<uint64_t,uint64_t>& h = ins ? d.ins : d.del;
            if(has) fatal(bad+"a second "+key+" line for "+f[1]);
            if(f.size() % 2 != 0)
                fatal(bad+"expected \""+key+"\", the read, then pairs of an indel length and its number of events");
            for(size_t k=2; k<f.size(); k+=2){
                uint64_t len, ev;
                if(!parse_u64(f[k], len) || !parse_u64(f[k+1], ev) || len == 0)
                    fatal(bad+"the lengths must be positive integers, the numbers of events non-negative integers");
                if(len > 1000000) fatal(bad+"an indel length above 1000000");
                if(h.count(len)) fatal(bad+"the length "+f[k]+" is given twice");
                h[len] = ev;
            }
            has = true;
        }
        d.any = true;
    }
    if(first) fatal(what+" is empty");
}

// the lines a read needs
static void check_errmodel_read(const ErrModel& m, int r, const string& what){
    const ErrModelRead& d = m.rd[r];
    const string rn = r ? "R2" : "R1";
    if(!d.any) fatal(what+" has no "+rn+" lines"+(r ? ", which paired-end reads (-p) need" : ""));
    if(!d.has_bases) fatal(what+" has no bases line for "+rn);
    if(!d.has_subst) fatal(what+" has no subst line for "+rn);
    if(d.bases[0] + d.bases[1] + d.bases[2] + d.bases[3] == 0) fatal(what+": no bases were compared for "+rn);
}

// u = r / 2^31 is uniform on [0,1), and u < c  <=>  r <= cdf_lim(c)
static int32_t cdf_lim(double c){
    if(!(c > 0)) return -1;
    if(c >= 1) return ART_RAND_MAX;
    double t = ceil(c * 2147483648.0) - 1;
    if(t > (double)ART_RAND_MAX) t = (double)ART_RAND_MAX;
    return (int32_t)t;
}

// The inverse CDF of the weights w: a draw r picks the first k with
// r <= lim[k].  The last k of non-zero weight, and any after it, take every
// r left, so that rounding never picks a weight of 0.
static void inverse_cdf(const vector<double>& w, vector<int32_t>& lim){
    double tot = 0;
    int last = -1;
    for(size_t k=0; k<w.size(); k++){ tot += w[k]; if(w[k] > 0) last = (int)k; }
    lim.assign(w.size(), ART_RAND_MAX);
    double c = 0;
    for(int k=0; k<last; k++){ c += w[k]; lim[k] = cdf_lim(c / tot); }
}

static inline size_t pick_lim(const vector<int32_t>& lim, int32_t r){
    return (size_t)(lower_bound(lim.begin(), lim.end(), r) - lim.begin());
}

// The number of events in a read, Binomial(n, rate) cut at cap (-k, when
// >= 0), as the thresholds of its inverse CDF.  A table of one entry means
// none, and costs no draw.
static void count_table(int n, double rate, int cap, vector<int32_t>& lim){
    lim.clear();
    int kmax = n;
    if(cap >= 0 && cap < kmax) kmax = cap;
    if(!(rate > 0) || kmax <= 0){ lim.push_back(ART_RAND_MAX); return; }
    if(rate >= 1){ lim.assign(kmax + 1, -1); lim[kmax] = ART_RAND_MAX; return; }
    const double lgn = lgamma(n + 1.0), lp = log(rate), lq = log1p(-rate);
    double c = 0;
    for(int k=0; k<=kmax; k++){
        c += exp(lgn - lgamma(k + 1.0) - lgamma(n - k + 1.0) + k*lp + (n - k)*lq);
        if(k == kmax || c >= 1 - 1e-12){ lim.push_back(ART_RAND_MAX); break; }
        lim.push_back(cdf_lim(c));
    }
}

// The tables a read of the model path is drawn from.
struct ModelTables {
    // template base A, C, G, T, or another letter (as -amp may give): a base
    // of quality q is wrong when the draw r <= errlim[base][q]
    int32_t errlim[5][MAX_QUAL+1];
    // and is then subbase[base][k], k = #{sublim[base][x] < r} for a second
    // draw r
    int32_t sublim[5][3];
    char subbase[5][4];
    vector<int32_t> nins, ndel;           // events per read
    vector<int32_t> insl_lim, dell_lim;   // their lengths
    vector<int> insl, dell;
    double f[4];                          // per-base factor on 10^(-q/10)
    double ins_rate, del_rate, ins_mean, del_mean;
    bool subst_counted;
};

static void length_table(const map<uint64_t,uint64_t>& h, vector<int32_t>& lim, vector<int>& len, double& mean){
    vector<double> w;
    len.clear();
    double ev = 0, b = 0;
    for(map<uint64_t,uint64_t>::const_iterator it=h.begin(); it!=h.end(); ++it){
        if(it->second == 0) continue;
        len.push_back((int)it->first);
        w.push_back((double)it->second);
        ev += (double)it->second;
        b += (double)it->second * (double)it->first;
    }
    if(len.empty()){
        // no event of this kind was counted: a rate given with -ir/-dr
        // makes 1bp events
        len.push_back(1);
        w.push_back(1);
        ev = b = 1;
    }
    inverse_cdf(w, lim);
    mean = b / ev;
}

static void build_model_tables(const ErrModelRead& d, double ins_rate, double del_rate, int read_len, int cap, ModelTables& t){
    double sumb = 0, sums = 0, rate[4];
    for(int a=0; a<4; a++){
        double s = 0;
        for(int b=0; b<4; b++) if(a != b) s += (double)d.subst[a][b];
        rate[a] = d.bases[a] ? s / (double)d.bases[a] : 0;
        sumb += (double)d.bases[a];
        sums += s;
    }
    // f_a = rate_a / mean: the composition-weighted mean of f is 1, so on
    // the measured composition a quality keeps its meaning on average
    const double mean = (sumb > 0) ? sums / sumb : 0;
    t.subst_counted = (sums > 0);
    for(int a=0; a<4; a++) t.f[a] = (d.bases[a] == 0 || mean == 0) ? 1.0 : rate[a] / mean;
    for(int a=0; a<5; a++){
        const double fa = (a < 4) ? t.f[a] : 1.0;
        for(int q=0; q<=MAX_QUAL; q++){
            const double p = fa * PROB_ERR[q];
            t.errlim[a][q] = (p >= 1) ? ART_RAND_MAX : last_true([p](int32_t r){ return r2prob(r) < p; });
        }
    }
    vector<double> w;
    vector<int32_t> lim;
    for(int a=0; a<4; a++){
        w.clear();
        int k = 0;
        double tot = 0;
        for(int b=0; b<4; b++){
            if(a == b) continue;
            w.push_back((double)d.subst[a][b]);
            tot += (double)d.subst[a][b];
            t.subbase[a][k++] = MODEL_BASES[b];
        }
        t.subbase[a][3] = t.subbase[a][2];
        if(tot == 0) w.assign(3, 1.0);   // nothing counted: uniform
        inverse_cdf(w, lim);
        for(int x=0; x<3; x++) t.sublim[a][x] = lim[x];
    }
    // another letter: any of A, C, G, T
    w.assign(4, 1.0);
    inverse_cdf(w, lim);
    for(int x=0; x<3; x++) t.sublim[4][x] = lim[x];
    for(int b=0; b<4; b++) t.subbase[4][b] = MODEL_BASES[b];

    // a deletion sits before a read position 1 and up: a read of one base
    // has no room for any (the summary then says so)
    if(read_len < 2) del_rate = 0;
    t.ins_rate = ins_rate;
    t.del_rate = del_rate;
    count_table(read_len, ins_rate, cap, t.nins);
    count_table(read_len, del_rate, cap, t.ndel);
    length_table(d.ins, t.insl_lim, t.insl, t.ins_mean);
    length_table(d.del, t.dell_lim, t.dell, t.del_mean);
}

// the measured event rate per base
static double model_event_rate(const ErrModelRead& d, bool ins){
    const map<uint64_t,uint64_t>& h = ins ? d.ins : d.del;
    double ev = 0;
    for(map<uint64_t,uint64_t>::const_iterator it=h.begin(); it!=h.end(); ++it) ev += (double)it->second;
    double b = (double)d.bases[0] + (double)d.bases[1] + (double)d.bases[2] + (double)d.bases[3];
    double r = (b > 0) ? ev / b : 0;
    return r > 1 ? 1 : r;
}

// A, C, G, T -> 0..3, N -> 5, anything else -> 4
struct ModelBaseIndex {
    unsigned char t[256];
    ModelBaseIndex(){
        memset(t, 4, sizeof(t));
        t[(int)'A'] = 0; t[(int)'C'] = 1; t[(int)'G'] = 2; t[(int)'T'] = 3; t[(int)'N'] = 5;
    }
};
static const ModelBaseIndex MBI;

// Where a read of the model path takes its template bases from, in read
// orientation: first the amplicon, as the art path does (forward for the
// first read, reverse complement for the second), for its `own` bases.  Past
// these, as a deletion may need, what the molecule holds there: without -amp
// the rest of the fragment, then the adapter; after that (and with -amp,
// after the amplicon) random bases, as adptSim pads.  So the template never
// runs out, and no indel has to be drawn again.
struct ModelTemplate {
    const string* amp;
    bool rev;
    int own;
    const string* frag;      // without -amp: the (upper-cased) fragment
    const string* adapter;   // and the adapter read after it
};

static SEQSIM_NOINLINE char model_template_tail(const ModelTemplate& t, int j, GlibcRand::Cursor& c){
    if(t.frag != NULL){
        const int n = (int)t.frag->size();
        if(j < n) return t.rev ? BT.rev[(unsigned char)(*t.frag)[n-1-j]] : BT.fwd[(unsigned char)(*t.frag)[j]];
        if(j - n < (int)t.adapter->size()) return BT.fwd[(unsigned char)(*t.adapter)[j-n]];
    }
    return MODEL_BASES[(uint32_t)c.rand() >> 29];
}

static inline char model_template_base(const ModelTemplate& t, int j, GlibcRand::Cursor& c){
    if(j < t.own){
        const int L = (int)t.amp->size();
        const unsigned char* a = (const unsigned char*)t.amp->data();
        return t.rev ? BT.rev[a[L-1-j]] : BT.fwd[a[j]];
    }
    return model_template_tail(t, j, c);
}

// uniform on [0, n)
static inline int draw_below(int n, GlibcRand::Cursor& c){
    return (int)(((uint64_t)(uint32_t)c.rand() * (uint64_t)n) >> 31);
}
static inline int draw_count(const vector<int32_t>& lim, GlibcRand::Cursor& c){
    if(lim.size() == 1) return 0;
    return (int)pick_lim(lim, c.rand());
}
static inline int draw_length(const vector<int32_t>& lim, const vector<int>& len, GlibcRand::Cursor& c){
    if(len.size() == 1) return len[0];
    return len[pick_lim(lim, c.rand())];
}

static const int MODEL_MAX_TRIES = 100;

static inline bool model_overlaps(const vector<ModelEvent>& ev, int lo, int hi){
    for(size_t i=0; i<ev.size(); i++) if(lo <= ev[i].hi && ev[i].lo <= hi) return true;
    return false;
}

// The indels of one read: the numbers of insertion and of deletion events,
// then for each insertion its length and its first read position (uniform on
// [0, read_len-1]; cut at the read end), then for each deletion its length
// and the read position it comes before (uniform on [1, read_len-1]).  An
// event may not overlap or touch an earlier one: its position is drawn again,
// up to MODEL_MAX_TRIES times, then the event is given up.  Returns the
// number given up.
static int draw_indels_model(Read& rd, const ModelTables& m, int read_len, GlibcRand& rng){
    GlibcRand::Cursor c(rng);
    rd.ev.clear();
    const int nins = draw_count(m.nins, c);
    const int ndel = (read_len >= 2) ? draw_count(m.ndel, c) : 0;
    int lost = 0;
    for(int k=0; k<nins; k++){
        const int len = draw_length(m.insl_lim, m.insl, c);
        int tries = 0;
        for(; tries<MODEL_MAX_TRIES; tries++){
            const int s = draw_below(read_len, c);
            const int l = min(len, read_len - s);
            ModelEvent e = { s, l, 2*s, 2*(s + l), true };
            if(!model_overlaps(rd.ev, e.lo, e.hi)){ rd.ev.push_back(e); break; }
        }
        if(tries == MODEL_MAX_TRIES) lost++;
    }
    for(int k=0; k<ndel; k++){
        const int len = draw_length(m.dell_lim, m.dell, c);
        int tries = 0;
        for(; tries<MODEL_MAX_TRIES; tries++){
            const int p = 1 + draw_below(read_len - 1, c);
            ModelEvent e = { p, len, 2*p, 2*p, false };
            if(!model_overlaps(rd.ev, e.lo, e.hi)){ rd.ev.push_back(e); break; }
        }
        if(tries == MODEL_MAX_TRIES) lost++;
    }
    // by position (a handful at most)
    for(size_t i=1; i<rd.ev.size(); i++){
        ModelEvent e = rd.ev[i];
        size_t j = i;
        for(; j>0 && rd.ev[j-1].pos > e.pos; j--) rd.ev[j] = rd.ev[j-1];
        rd.ev[j] = e;
    }
    return lost;
}

// The read's bases: read positions 0..read_len-1 in turn, each the next
// template base, except that an insertion puts random bases (one draw each)
// in the read instead and a deletion skips template bases.
static void build_read_model(Read& rd, const ModelTemplate& t, int read_len, GlibcRand& rng){
    string& out = rd.seq;
    out.resize(read_len);
    char* o = &out[0];
    if(rd.ev.empty() && t.own >= read_len){
        const int L = (int)t.amp->size();
        const unsigned char* a = (const unsigned char*)t.amp->data();
        if(!t.rev) for(int i=0; i<read_len; i++) o[i] = BT.fwd[a[i]];
        else       for(int i=0; i<read_len; i++) o[i] = BT.rev[a[L-1-i]];
        return;
    }
    GlibcRand::Cursor c(rng);
    size_t e = 0;
    for(int i=0, j=0; i<read_len;){
        if(e < rd.ev.size() && rd.ev[e].pos == i){
            const ModelEvent& v = rd.ev[e++];
            if(v.ins){
                for(int k=0; k<v.len && i<read_len; k++) o[i++] = MODEL_BASES[(uint32_t)c.rand() >> 29];
            }else{
                j += v.len;
            }
            continue;
        }
        o[i++] = model_template_base(t, j++, c);
    }
}

// One draw per base that is not an N (an N gets quality 1 and no draw), and
// for an error one more for the base it becomes; then the phred+33 qualities.
static inline void add_errors_model(Read& rd, const ModelTables& m, GlibcRand& rng){
    GlibcRand::Cursor c(rng);
    const size_t n = rd.seq.size();
    char* s = &rd.seq[0];
    int* q = rd.q.data();
    char* qs = &rd.qual[0];
    for(size_t i=0; i<n; i++){
        const unsigned a = MBI.t[(unsigned char)s[i]];
        if(a == 5){ q[i] = 1; qs[i] = (char)(1 + 33); continue; }
        if(c.rand() <= m.errlim[a][q[i]]){
            const int32_t r = c.rand();
            const int32_t* L = m.sublim[a];
            s[i] = m.subbase[a][(r > L[0]) + (r > L[1]) + (r > L[2])];
        }
        qs[i] = (char)(q[i] + 33);
    }
}

// "insertions 3.1e-06/base, mean 2.01 bp; deletions ..." for the summary
static string model_indel_text(const ModelTables& m, bool insGiven, bool delGiven, const char* iopt, const char* dopt){
    string out;
    for(int k=0; k<2; k++){
        const bool ins = (k == 0);
        const double rate = ins ? m.ins_rate : m.del_rate;
        const double mean = ins ? m.ins_mean : m.del_mean;
        const bool given = ins ? insGiven : delGiven;
        char t[160];
        if(k) out += "; ";
        if(!(rate > 0)) snprintf(t, sizeof(t), "no %s", ins ? "insertions" : "deletions");
        else snprintf(t, sizeof(t), "%s %.2g/base%s%s, mean %.2f bp", ins ? "insertions" : "deletions", rate,
                      given ? " " : "", given ? (ins ? iopt : dopt) : "", mean);
        out += t;
    }
    return out;
}

/////////////////////////////////////////////////////////////////////////////
// FASTQ records
/////////////////////////////////////////////////////////////////////////////

// v > 0 in decimal, as printf("%ld") writes it; returns the length
static inline size_t format_count(long v, char* out){
    char tmp[24];
    size_t k = 0;
    unsigned long u = (unsigned long)v;
    do{ tmp[k++] = (char)('0' + u % 10); u /= 10; }while(u);
    for(size_t i=0; i<k; i++) out[i] = tmp[k-1-i];
    return k;
}

// "@<id>-<tag><num><mate>" (mate "/1\n", "/2\n" or "\n"), then the bases,
// "+" and the qualities, written straight into the output buffer
static inline void put_record(OutSink& sink, const string& id, const string& tag,
                              const char* num, size_t nl, const char* mate, size_t ml, const Read& rd){
    const size_t ns = rd.seq.size(), nq = rd.qual.size();
    char* p = sink.room(1 + id.size() + 1 + tag.size() + nl + ml + ns + 3 + nq + 1);
    *p++ = '@';
    memcpy(p, id.data(), id.size());     p += id.size();
    *p++ = '-';
    memcpy(p, tag.data(), tag.size());   p += tag.size();
    memcpy(p, num, nl);                  p += nl;
    memcpy(p, mate, ml);                 p += ml;
    memcpy(p, rd.seq.data(), ns);        p += ns;
    *p++ = '\n'; *p++ = '+'; *p++ = '\n';
    memcpy(p, rd.qual.data(), nq);       p += nq;
    *p++ = '\n';
    sink.commit(p);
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

static void invalid_base(const string& in){
    const unsigned char* s = (const unsigned char*)in.data();
    for(size_t i=0; i<in.size(); i++)
        if(SC.t[s[i]] == 0) fatal(string("invalid base '")+(char)s[i]+"' (adptSim accepts A, C, G, T and N only)");
}

// out += the reverse complement of in; an invalid base is an error
static void revcomp_strict_append(const string& in, string& out){
    const size_t n = in.size();
    const size_t o0 = out.size();
    out.resize(o0 + n);
    const unsigned char* s = (const unsigned char*)in.data();
    char* o = &out[0] + o0;
    unsigned char bad = 0;
    for(size_t i=0; i<n; i++){
        char c = SC.t[s[n-1-i]];
        o[i] = c;
        bad |= (c == 0);
    }
    if(bad) invalid_base(in);
}

// Upper-case a fragment (a-z only) and check that every base is one that
// revcomp_strict() takes, with its error for the first one that is not.
struct UpcaseTable {
    unsigned char up[256];
    unsigned char ok[256];
    UpcaseTable(){
        for(int i=0; i<256; i++){
            up[i] = (unsigned char)((i >= 'a' && i <= 'z') ? i - 'a' + 'A' : i);
        }
        for(int i=0; i<256; i++) ok[i] = (SC.t[up[i]] != 0);
    }
};
static const UpcaseTable UT;

static void upcase_check(string& seq){
    const size_t n = seq.size();
    if(n == 0) return;
    unsigned char* s = (unsigned char*)&seq[0];
    unsigned char good = 1;
    for(size_t i=0; i<n; i++){
        unsigned char c = s[i];
        good &= UT.ok[c];
        s[i] = UT.up[c];
    }
    if(!good) invalid_base(seq);
}

// the white space of isspace() in the C locale, which ends the read name
struct WhiteSpace {
    unsigned char t[256];
    WhiteSpace(){
        memset(t, 0, sizeof(t));
        t[(int)' '] = t[(int)'\t'] = t[(int)'\n'] = t[(int)'\v'] = t[(int)'\f'] = t[(int)'\r'] = 1;
    }
};
static const WhiteSpace WS;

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
"                       each with its measured error model (see --errmodel):\n"
"                         NOV6 NovaSeq 6000 (151bp)              NOVX NovaSeq X (150bp)\n"
"                         AVTI Element AVITI (150bp)             BGI5 BGISEQ-500 (100bp)\n"
"                         G400 DNBSEQ-G400 (150bp)\n"
"    -1 [file]          First-read quality profile, in ART's format (overrides -ss)\n"
"    -2 [file]          Second-read quality profile (required with -1 and -p)\n"
"    --errmodel [file]  Use the measured error model in [file] ([prefix]errmodel.txt\n"
"                       of seqProf; plain or gzipped; R2 lines needed with -p).\n"
"                       The -ss systems measured with seqProf have one built in.\n"
"    --art-errors       Use art_illumina's error model even where a measured one\n"
"                       is built in or given: the same reads as earlier versions\n"
"    -qs [n]            Shift every first-read quality score by n (art_illumina -qs)\n"
"    -qs2 [n]           Shift every second-read quality score by n (art_illumina -qs2)\n"
"    -qL [n] / -qU [n]  Minimum / maximum quality score (default: 0 / 93)\n"
"    -ir [rate]         First-read insertion rate  (default: 0.00009)\n"
"    -dr [rate]         First-read deletion rate   (default: 0.00011)\n"
"    -ir2 [rate]        Second-read insertion rate (default: 0.00015)\n"
"    -dr2 [rate]        Second-read deletion rate  (default: 0.00023)\n"
"                       These four defaults are art_illumina's, per base.  With an error\n"
"                       model the defaults are its measured event rates, and a rate given\n"
"                       is a rate of events per base.  With -ss NOV6, NOVX, AVTI, BGI5 or\n"
"                       G400 and --art-errors the defaults are the measured rates of\n"
"                       inserted and deleted bases of that system (NOV6: 6.25e-6 7.88e-6\n"
"                       8.04e-6 9.87e-6; NOVX: 8.16e-6 8.82e-6 9.25e-6 1.03e-5; AVTI: 2.39e-6\n"
"                       2.02e-6 2.31e-6 1.77e-6; BGI5: 6.37e-6 3.71e-6 4.32e-6 4.76e-6; G400:\n"
"                       1.73e-5 2.61e-5 2.48e-5 3.3e-5, in the order -ir -dr -ir2 -dr2)\n"
"    --noindel          No insertions or deletions (same as -ir 0 -dr 0 -ir2 0 -dr2 0)\n"
"    -k [n]             Maximum number of insertions, and of deletions, per read (with an\n"
"                       error model: of insertion events, and of deletion events)\n"
"    -nf [n]            Drop reads whose template has >= n Ns, 0 to keep them (default: 1)\n"
"    -d [tag]           Tag put in front of the read number in the read names\n"
"\n"
"  Error models:\n"
"    art_illumina's (every ART system, and -1/-2 without --errmodel): a base of\n"
"    quality Q is wrong with probability 10^(-Q/10) and becomes any of the three\n"
"    other bases alike; an indel is 1bp, at the per-base rates -ir/-dr/-ir2/-dr2.\n"
"    The measured model (--errmodel, or NOV6/NOVX/AVTI/BGI5/G400): a base of\n"
"    quality Q with template base a is wrong with probability f_a*10^(-Q/10),\n"
"    f_a being a's measured error rate over the mean one (so Q keeps its meaning\n"
"    over the measured base composition), and becomes b in the measured\n"
"    proportions of a>b; insertion and deletion events come at the measured\n"
"    rates per base, with the measured length distributions, and -ir/-dr/-ir2/\n"
"    -dr2 set event rates instead (lengths still from the model), -k caps the\n"
"    number of insertion and of deletion events per read.  A read with deletions\n"
"    reads on past its template into the rest of the fragment and the adapter\n"
"    (with -amp: past the amplicon), then into random bases.\n"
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
"    --profiles         List the built-in quality profiles (system, name, length,\n"
"                       first read, second read, error model)\n"
"    --dumpprofile [name]  Print an embedded profile or error model (as named by\n"
"                       --profiles)\n"
"    -h, --help         This message\n"
"\n"
"  Given the same amplicons and the same seed, seqSim writes the same reads as\n"
"  the art_illumina built by gargammel (art_illumina -amp -na -c [n] -rs [seed])\n"
"  whenever it uses art_illumina's error model (--art-errors for NOV6, NOVX,\n"
"  AVTI, BGI5 and G400, which art_illumina gets as -1/-2 files and rates);\n"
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
    string errmodelFile = "";
    bool artErrors = false;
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
                printf("%s\t%s\t%d\t%s\t%s\t%s\n", BUILTINS[k].sys, BUILTINS[k].longname, BUILTINS[k].len,
                       BUILTINS[k].r1, BUILTINS[k].r2 ? BUILTINS[k].r2 : "-", BUILTINS[k].model ? BUILTINS[k].model : "-");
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
        else if(a == "--errmodel"){ NEXTARG(); errmodelFile = argv[i]; }
        else if(a == "--art-errors"){ artErrors = true; }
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
    const BuiltIn* builtin = NULL;
    if(artErrors && !errmodelFile.empty()){
        cerr << "seqSim: warning: --errmodel is ignored with --art-errors" << endl;
        errmodelFile = "";
    }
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
        builtin = b;
        // The systems profiled by seqProf come with the indel rates measured in the
        // same data; a rate given on the command line, or --noindel, wins.  These
        // are for art_illumina's model: an error model has rates of its own.
        const SystemIndels* si = system_indels(b->sys);
        const bool withModel = !artErrors && (!errmodelFile.empty() || b->model != NULL);
        if(si != NULL && !noindel && !withModel){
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

    // ---- the measured error model ----
    ErrModel em;
    string emName;            // for the summary
    bool useModel = false;
    if(!errmodelFile.empty()){
        const string what = "the error model "+errmodelFile;
        parse_errmodel(read_whole_file(errmodelFile, "the error model"), what, em);
        check_errmodel_read(em, 0, what);
        if(paired) check_errmodel_read(em, 1, what);
        emName = errmodelFile;
        useModel = true;
    }else if(!artErrors && builtin != NULL && builtin->model != NULL){
        const string what = string("the built-in error model ")+builtin->model;
        parse_errmodel(embedded_profile_text(builtin->model), what, em);
        check_errmodel_read(em, 0, what);
        if(paired) check_errmodel_read(em, 1, what);
        emName = string("of ")+builtin->sys+" (built-in)";
        useModel = true;
    }
    ModelTables mt1, mt2;
    if(useModel){
        // event rates per base: the model's, unless given (or --noindel)
        const double i1 = noindel ? 0 : insGiven  ? insRate  : model_event_rate(em.rd[0], true);
        const double d1 = noindel ? 0 : delGiven  ? delRate  : model_event_rate(em.rd[0], false);
        build_model_tables(em.rd[0], i1, d1, read_len, maxNumIndel, mt1);
        if(paired){
            const double i2 = noindel ? 0 : insGiven2 ? insRate2 : model_event_rate(em.rd[1], true);
            const double d2 = noindel ? 0 : delGiven2 ? delRate2 : model_event_rate(em.rd[1], false);
            build_model_tables(em.rd[1], i2, d2, read_len, maxNumIndel, mt2);
        }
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
    string header, seq, id, amp, seqr;
    Read r1, r2;
    r1.init(read_len);
    r2.init(read_len);
    long long nrec = 0, nreads = 0, nmasked = 0, nshort = 0, nredraw = 0;
    long long nlost = 0;      // model indels given up for want of room
    const string pad = "ACGT";

    while(reader.next(header, seq)){
        nrec++;
        // the first word of the defline (up to the first of " \t\n\v\f\r"),
        // at most 250 characters
        {
            const char* h = header.data();
            const size_t hn = header.size();
            size_t b = 0;
            while(b < hn && WS.t[(unsigned char)h[b]]) b++;
            size_t e = b;
            while(e < hn && !WS.t[(unsigned char)h[e]]) e++;
            id.assign(h + b, min(e - b, (size_t)250));
        }

        if(amplicon){
            amp.swap(seq);
        }else{
            // adptSim: adapter after each end, cut to the read length,
            // random bases if still too short
            const size_t n = seq.size();
            const size_t rl = (size_t)read_len;
            const size_t m = min(n, rl);
            // upper-case the fragment and check it, as adptSim's
            // reverseComplement() does on the whole fragment
            upcase_check(seq);
            // the forward read: the fragment, then adapterF, then padding
            amp.assign(seq, 0, m);
            if(n < rl) amp.append(adapterF, 0, rl - n);
            while(amp.size() < rl) amp.push_back(pad[padrng.rand() % 4]);
            if(paired){
                // the reverse read: the first read_len bases of the reverse
                // complement, then adapterR, then padding; the amplicon
                // ends with its reverse complement
                seqr.resize(m);
                {
                    const unsigned char* sq = (const unsigned char*)seq.data();
                    char* o = m ? &seqr[0] : NULL;
                    for(size_t k=0; k<m; k++) o[k] = SC.t[sq[n-1-k]];
                }
                if(n < rl) seqr.append(adapterR, 0, rl - n);
                while(seqr.size() < rl) seqr.push_back(pad[padrng.rand() % 4]);
                revcomp_strict_append(seqr, amp);
            }else{
                // the reverse read is not used, but its padding is drawn
                size_t have = (n < rl) ? min(n + adapterR.size(), rl) : rl;
                for(size_t k=have; k<rl; k++) padrng.rand();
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

        if(useModel){
            // the measured error model: its own draws, in the order indels,
            // bases, qualities, errors (first read, then second read); a read
            // dropped for Ns draws nothing
            const ModelTemplate tp1 = { &amp, false, amplicon ? L : read_len, amplicon ? NULL : &seq, &adapterF };
            const ModelTemplate tp2 = { &amp, true,  amplicon ? L : read_len, amplicon ? NULL : &seq, &adapterR };
            for(long t=(paired ? 2*read_count : read_count); t>0; t-=(paired ? 2 : 1)){
                if(mask1 || (paired && mask2)){ nmasked++; continue; }
                nlost += draw_indels_model(r1, mt1, read_len, rng);
                build_read_model(r1, tp1, read_len, rng);
                if(paired){
                    nlost += draw_indels_model(r2, mt2, read_len, rng);
                    build_read_model(r2, tp2, read_len, rng);
                }
                draw_quals(r1, prof1, read_len, rng);
                if(paired) draw_quals(r2, prof2, read_len, rng);
                add_errors_model(r1, mt1, rng);
                if(paired) add_errors_model(r2, mt2, rng);

                char num[24];
                size_t nl = format_count(t, num);
                if(paired){
                    put_record(sink1, id, idtag, num, nl, "/1\n", 3, r1);
                    put_record(sink2, id, idtag, num, nl, "/2\n", 3, r2);
                }else{
                    put_record(sink1, id, idtag, num, nl, "\n", 1, r1);
                }
                nreads++;
            }
        }else if(paired){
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

                char num[24];
                size_t nl = format_count(t, num);
                put_record(sink1, id, idtag, num, nl, "/1\n", 3, r1);
                put_record(sink2, id, idtag, num, nl, "/2\n", 3, r2);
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

                char num[24];
                size_t nl = format_count(t, num);
                put_record(sink1, id, idtag, num, nl, "\n", 1, r1);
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
        if(useModel){
            cerr << "seqSim: error model " << emName << ": "
                 << (mt1.subst_counted ? "measured substitution types" : "no substitution counted, uniform substitution types")
                 << "; " << model_indel_text(mt1, insGiven && !noindel, delGiven && !noindel, "(-ir)", "(-dr)");
            if(paired)
                cerr << " (first read) / "
                     << (mt2.subst_counted ? "measured substitution types" : "no substitution counted, uniform substitution types")
                     << "; " << model_indel_text(mt2, insGiven2 && !noindel, delGiven2 && !noindel, "(-ir2)", "(-dr2)")
                     << " (second read)";
            cerr << endl;
            if(nlost)
                cerr << "seqSim: " << nlost << " indel event(s) found no room in their read (overlapping others) and were left out" << endl;
        }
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
