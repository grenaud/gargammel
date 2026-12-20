/*
 * seqProf
 *
 * Builds an Illumina read-quality profile in the format of ART
 * (art_illumina -1/-2, MountRainier 2016-06-05; Huang et al. 2012) from reads
 * aligned to a reference, counting differences from the reference as
 * sequencing errors only inside user-supplied "trusted" regions (monomorphic,
 * highly mappable).  It writes one profile per read of the pair (R1, R2), a
 * table of per-cycle, per-quality and indel-length statistics, the error
 * model of seqSim --errmodel (substitution types and indel length histograms,
 * [prefix]errmodel.txt), and a summary on stderr.
 *
 * What ends up in the profile is what art_profiler_illumina derives from
 * FASTQ: for every cycle, the distribution of the quality scores, over all
 * bases (".") and separately for each called base (A, T, G, C, N).  ART turns
 * a quality q into a substitution with probability 10^(-q/10) and draws its
 * insertions and deletions from per-base rates given on its command line
 * (-ir/-dr/-ir2/-dr2), which seqProf estimates and prints.  Knowing the
 * reference lets seqProf check how well the qualities predict the errors and,
 * with --recal, replace them by the error rates actually observed.
 *
 * No randomness is involved: the same input gives the same output.
 *
 */

#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <string>
#include <vector>
#include <deque>
#include <map>
#include <set>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <climits>
#include <cerrno>
#include <stdint.h>

#include <api/BamReader.h>
#include <api/BamAlignment.h>
#include <api/BamAux.h>

#include "libgab.h"

using namespace std;
using namespace BamTools;

// FASTQ qualities run from 0 to 93 ('!' to '~').
static const int MAXQ = 93;
static const int NQ   = MAXQ+1;
// art_illumina keeps its error probabilities in an array of 80
// (HIGHEST_QUAL in empdist.h): a quality of 80 or more in a profile would be
// read past its end, so the profiles never hold more than 79.
static const int ART_MAXQ = 79;

// Bases are coded 0..3 for A,C,G,T and 4 for anything else (N, IUPAC).
static const char CODE2BASE[5] = {'A','C','G','T','N'};

static inline int base2code(char c){
    switch(c){
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    default:            return 4;
    }
}

static inline int compCode(int b){ return (b<4) ? 3-b : 4; }

// Order of the rows in an ART profile, and the base code of each row
// (the "." row is the sum of the other five).
static const char ARTSYM[6]   = {'.','A','T','G','C','N'};
static const int  ARTCODE[6]  = {-1,  0,  3,  2,  1,  4 };

enum QualFrom { QF_OVERLAP, QF_ALL, QF_REGION };

/////////////////////////////////////////////////////////////////////////////
// Options
/////////////////////////////////////////////////////////////////////////////

struct Options {
    string outPrefix;
    string refFile;
    string bedFile;
    vector<string> bamFiles;
    QualFrom qualFrom;
    int    forcedLen;
    int    minMapq;
    double maxMismatchFrac;
    bool   keepDups;
    bool   keepQCfail;
    bool   mask;
    int    maskDepth;
    double maskFrac;
    int    maskAlt;
    int    maxDepth;
    bool   noDamage;
    bool   recal;
    bool   noNcalls;
    int    maxReadLen;
    Options():
        qualFrom(QF_OVERLAP), forcedLen(0), minMapq(30), maxMismatchFrac(0.10),
        keepDups(false), keepQCfail(false), mask(true), maskDepth(10),
        maskFrac(0.20), maskAlt(3), maxDepth(0), noDamage(false), recal(false), noNcalls(false),
        maxReadLen(10000){}
};

/////////////////////////////////////////////////////////////////////////////
// Statistics, kept separately for each read of the pair and each read length
/////////////////////////////////////////////////////////////////////////////

// The histograms of indel lengths count events of either type longer than
// this as this long, which bounds their size.  Such events are rare in
// short-read alignments; insertions are never longer than the read, but
// reads can be longer than this (--len, --max-readlen).
static const int INDEL_LEN_CAP = 1000;

struct LenStats {
    int len;
    uint64_t reads;
    vector<uint64_t> qcount;    // [cycle][base code 0..4][q]: the profile
    vector<uint64_t> bases;     // [cycle]: trusted bases compared to the reference
    vector<uint64_t> sub;       // [cycle][ref 0..3][read 0..3], sequencer orientation
    vector<uint64_t> ncalls;    // [cycle]: N calls at trusted positions
    vector<uint64_t> insEv, insB, delEv, delB; // [cycle]
    vector<uint64_t> qBases, qMism;            // [cycle][q]
    map<int,uint64_t> insLen, delLen;          // event length -> events (capped at INDEL_LEN_CAP)
    uint64_t indelLenCapped;                   // events longer than INDEL_LEN_CAP
    uint64_t damageExcluded;
    explicit LenStats(int l): len(l), reads(0),
        qcount((size_t)l*5*NQ,0), bases(l,0), sub((size_t)l*16,0), ncalls(l,0),
        insEv(l,0), insB(l,0), delEv(l,0), delB(l,0),
        qBases((size_t)l*NQ,0), qMism((size_t)l*NQ,0), indelLenCapped(0), damageExcluded(0){}
    inline uint64_t & qc(int c,int b,int q){ return qcount[((size_t)c*5+b)*NQ+q]; }
    inline uint64_t & sb(int c,int r,int b){ return sub[(size_t)c*16+r*4+b]; }
};

// The statistics of a read length take about 5.4 kB per cycle.  Every length
// is counted, but full statistics are kept only for --len, or, without it,
// for the lengths seen first until they add up to this many cycles (about
// 260 MB per read of the pair; every length from 1 to 300bp fits).  The
// profile is written for the most common length, which is nearly always
// among them; if it is not, seqProf says so and asks for --len.
static const uint64_t LENSTATS_MAX_CYCLES = 48000;

struct MateStats {
    map<int, uint64_t> nByLen;  // read length -> reads that passed the filters
    map<int, LenStats*> byLen;  // read length -> statistics, for the lengths kept
    uint64_t cycles;            // sum of the lengths in byLen
    int forcedLen;              // --len, or 0
    MateStats(): cycles(0), forcedLen(0){}
    // Counts a read of this length; its statistics, or 0 if they are not kept.
    LenStats * get(int len){
        nByLen[len]++;
        map<int,LenStats*>::iterator it=byLen.find(len);
        if(it!=byLen.end()) return it->second;
        if(forcedLen>0 ? len!=forcedLen : cycles+(uint64_t)len>LENSTATS_MAX_CYCLES) return 0;
        LenStats * s=new LenStats(len);
        byLen[len]=s;
        cycles+=(uint64_t)len;
        return s;
    }
    uint64_t totalReads() const {
        uint64_t n=0;
        for(map<int,uint64_t>::const_iterator it=nByLen.begin();it!=nByLen.end();++it) n+=it->second;
        return n;
    }
    // reads of the lengths whose statistics are not kept (other than --len)
    uint64_t untrackedReads(int * nlen) const {
        uint64_t n=0; *nlen=0;
        for(map<int,uint64_t>::const_iterator it=nByLen.begin();it!=nByLen.end();++it)
            if(!byLen.count(it->first) && (forcedLen==0 || it->first==forcedLen)){ n+=it->second; (*nlen)++; }
        return n;
    }
    ~MateStats(){
        for(map<int,LenStats*>::iterator it=byLen.begin();it!=byLen.end();++it) delete it->second;
    }
};

// Why reads were not used, in the order the filters are applied.
enum SkipReason {
    SK_SECONDARY=0, SK_SUPPLEMENTARY, SK_QCFAIL, SK_DUPLICATE, SK_NOQUAL, SK_TOOLONG, SK_UNMAPPED,
    SK_MAPQ, SK_NOREF, SK_BADCIGAR, SK_NOALIGNED, SK_MISMATCH, SK_OUTSIDE, SK_NREASONS
};
static const char * SKIPNAME[SK_NREASONS] = {
    "secondary alignment",
    "supplementary alignment",
    "failed QC (flag 0x200)",
    "duplicate (flag 0x400)",
    "no sequence, no qualities, or a quality > 93",
    "longer than --max-readlen (hard clips included)",
    "unmapped",
    "mapping quality below --mapq",
    "contig absent from the reference FASTA",
    "CIGAR and sequence lengths disagree",
    "no aligned base",
    "too many mismatches/indels (--max-mm)",
    "no aligned base in a trusted region"
};

struct Counters {
    uint64_t records;
    uint64_t skipped[SK_NREASONS];
    uint64_t accepted;
    uint64_t hardClippedReads;
    uint64_t softClippedReads, softClippedBases;
    uint64_t mapq255;
    uint64_t trustedAligned;     // aligned read bases at trusted positions, before the mask
    uint64_t maskedBases;        // ... of which at masked sites
    uint64_t depthCappedBases;   // ... of which at sites above --max-depth
    uint64_t refNBases;          // ... of which on an N (or IUPAC) in the reference
    uint64_t sitesSeen;          // trusted sites covered by at least one read
    uint64_t sitesMasked;
    uint64_t sitesDepthCapped;
    uint64_t maxBuffered;
    Counters(){ memset(this,0,sizeof(Counters)); }
};

/////////////////////////////////////////////////////////////////////////////
// Reference FASTA: one contig in memory at a time
/////////////////////////////////////////////////////////////////////////////

class Fasta {
public:
    bool open(const string & fn){
        file=fn;
        ifstream in(fn.c_str(), ios::in|ios::binary);
        if(!in.good()){ cerr<<"Error: cannot open the reference "<<fn<<endl; return false; }
        unsigned char m[2]={0,0};
        in.read((char*)m,2);
        if(in.gcount()==2 && m[0]==0x1f && m[1]==0x8b){
            cerr<<"Error: the reference "<<fn<<" is compressed, please give seqProf the uncompressed FASTA"<<endl;
            return false;
        }
        in.close();
        // Use the .fai if there is one and it matches the FASTA, only for the
        // offsets; otherwise scan.
        ifstream fai((fn+".fai").c_str());
        if(fai.good()){
            string line, why;
            vector<FaiEntry> ents;
            while(getline(fai,line)){
                if(line.empty()) continue;
                vector<string> f=allTokens(line,'\t');
                FaiEntry e;
                char *e1=0,*e2=0,*e3=0,*e4=0;
                if(f.size()>=5){
                    e.name=f[0];
                    e.len=strtoull(f[1].c_str(),&e1,10);
                    e.off=strtoull(f[2].c_str(),&e2,10);
                    e.lineBases=strtoull(f[3].c_str(),&e3,10);
                    e.lineWidth=strtoull(f[4].c_str(),&e4,10);
                }
                if(f.size()<5 || *e1 || *e2 || *e3 || *e4 || f[1].empty() || f[2].empty() || f[3].empty() || f[4].empty()){
                    why="malformed line \""+line.substr(0,60)+"\""; ents.clear(); break;
                }
                ents.push_back(e);
            }
            fai.close();
            EmptyList empties;
            if(!ents.empty() && faiMatches(ents,why,empties)){
                for(size_t k=0;k<ents.size();k++) offsets[ents[k].name]=ents[k].off;
                // the empty contigs samtools does not index, as a scan finds them
                for(size_t k=0;k<empties.size();k++)
                    if(offsets.find(empties[k].first)==offsets.end()) offsets[empties[k].first]=empties[k].second;
                return true;
            }
            cerr<<"Warning: the index "<<fn<<".fai does not match "<<fn<<" ("<<(why.empty() ? string("no entry") : why)
                <<"); it is ignored and the FASTA is scanned instead. Re-create it with \"samtools faidx\"."<<endl;
            offsets.clear();
        }
        ifstream in2(fn.c_str(), ios::in|ios::binary);
        string line;
        while(getline(in2,line)){
            if(!line.empty() && line[0]=='>'){
                string name=line.substr(1);
                size_t sp=name.find_first_of(" \t\r");
                if(sp!=string::npos) name=name.substr(0,sp);
                offsets[name]=(uint64_t)in2.tellg();
            }
        }
        if(offsets.empty()){ cerr<<"Error: no sequence found in the reference "<<fn<<endl; return false; }
        return true;
    }
    bool has(const string & name) const { return offsets.find(name)!=offsets.end(); }
    // Loads a contig as upper-case ACGT, everything else turned into N.
    bool load(const string & name, string & seq) const {
        seq.clear();
        map<string,uint64_t>::const_iterator it=offsets.find(name);
        if(it==offsets.end()) return false;
        ifstream in(file.c_str(), ios::in|ios::binary);
        in.seekg((streamoff)it->second);
        string line;
        while(getline(in,line)){
            if(!line.empty() && line[0]=='>') break;
            for(size_t i=0;i<line.size();i++){
                char c=line[i];
                if(c=='\r' || c==' ' || c=='\t') continue;
                seq.push_back(CODE2BASE[base2code(c)]);
            }
        }
        return true;
    }
private:
    struct FaiEntry { string name; uint64_t len, off, lineBases, lineWidth; };

    // From pos, skips blank space and the headers of empty contigs, which
    // samtools faidx leaves out of the index; returns where the next header
    // that has a sequence starts (ch '>'), or where something else is (ch
    // that character, EOF at the end of the file).  The empty contigs are
    // added to *empties, with the offset after their header.
    typedef vector< pair<string,uint64_t> > EmptyList;
    static uint64_t skipToNextContig(ifstream & in, uint64_t pos, int & ch, EmptyList * empties=0){
        for(;;){
            in.clear(); in.seekg((streamoff)pos);
            while((ch=in.get())!=EOF && (ch=='\n' || ch=='\r' || ch==' ' || ch=='\t')) pos++;
            if(ch!='>') return pos;
            uint64_t after=pos+1;          // past the header line
            int c;
            string name;
            bool inName=true;
            while((c=in.get())!=EOF && c!='\n'){
                after++;
                if(c==' ' || c=='\t' || c=='\r') inName=false;
                if(inName) name.push_back((char)c);
            }
            if(c=='\n') after++;
            uint64_t seqStart=after;
            // what follows the header, after blank space
            while((c=in.get())!=EOF && (c=='\n' || c=='\r' || c==' ' || c=='\t')) after++;
            if(c!='>' && c!=EOF) return pos;  // a header with a sequence
            if(empties) empties->push_back(make_pair(name,seqStart));
            pos=after;                       // an empty contig: go on
        }
    }

    // A cheap check that a .fai describes this FASTA: taken in file order,
    // the line before each contig's offset is its header, its last base is
    // where the line lengths put it and ends a line, and what follows (after
    // blank lines and the headers of empty contigs, which samtools does not
    // index) is the header of the next contig, or the end of the file after
    // the last one.  A few small reads per contig, whatever the genome.
    bool faiMatches(vector<FaiEntry> ents, string & why, EmptyList & empties) const {
        ifstream in(file.c_str(), ios::in|ios::binary);
        in.seekg(0, ios::end);
        uint64_t fsize=(uint64_t)in.tellg();
        sort(ents.begin(), ents.end(), byOffset);
        vector<uint64_t> hdrStart(ents.size()), endPos(ents.size());
        for(size_t k=0;k<ents.size();k++){
            const FaiEntry & e=ents[k];
            if(e.off==0 || e.off>fsize){ why="the offset of "+e.name+" is outside the file"; return false; }
            if(e.lineBases==0 || e.lineWidth<e.lineBases){ why="bad line lengths for "+e.name; return false; }
            // the header line just before the sequence
            uint64_t back=min<uint64_t>(e.off, 65536);
            string pre(back,'\0');
            in.clear(); in.seekg((streamoff)(e.off-back)); in.read(&pre[0],(streamsize)back);
            if((uint64_t)in.gcount()!=back || pre[back-1]!='\n'){ why="the sequence of "+e.name+" does not start a line"; return false; }
            size_t nl=(back>=2) ? pre.rfind('\n', back-2) : string::npos;
            size_t hs=(nl==string::npos) ? 0 : nl+1;
            string hdr=pre.substr(hs, back-1-hs);
            if(!hdr.empty() && hdr[hdr.size()-1]=='\r') hdr.resize(hdr.size()-1);
            if(hdr.size()<e.name.size()+1 || hdr[0]!='>' || hdr.compare(1,e.name.size(),e.name)!=0 ||
               (hdr.size()>e.name.size()+1 && !isspace((unsigned char)hdr[e.name.size()+1]))){
                why="the line before the sequence of "+e.name+" is not its header"; return false;
            }
            hdrStart[k]=e.off-back+hs;
            // the last base
            uint64_t end=e.off;
            if(e.len>0){
                uint64_t lastBase=e.off+((e.len-1)/e.lineBases)*e.lineWidth+(e.len-1)%e.lineBases;
                char c[2]={0,0};
                in.clear(); in.seekg((streamoff)lastBase); in.read(c,2);
                if(in.gcount()<1 || c[0]=='\n' || c[0]=='\r' || c[0]=='>'){ why="the length of "+e.name+" does not match"; return false; }
                if(in.gcount()==2 && c[1]!='\n' && c[1]!='\r'){ why="the sequence of "+e.name+" goes on past its length"; return false; }
                end=lastBase+1;
            }
            endPos[k]=end;
        }
        // Empty contigs are left out of the rest of the check: one the index
        // lists has been checked above (its header is where the index says)
        // and is followed by another header or the end of the file; one it
        // does not list (samtools leaves them out) is skipped over.
        vector<size_t> full;
        for(size_t k=0;k<ents.size();k++){
            if(ents[k].len>0){ full.push_back(k); continue; }
            in.clear(); in.seekg((streamoff)ents[k].off);
            int ch;
            while((ch=in.get())!=EOF && (ch=='\n' || ch=='\r' || ch==' ' || ch=='\t')) ;
            if(ch!='>' && ch!=EOF){ why="the index has "+ents[k].name+" empty, but it has a sequence"; return false; }
        }
        int ch;
        uint64_t pos=skipToNextContig(in, 0, ch, &empties);
        if(full.empty()){
            if(ch!=EOF){ why="the FASTA has a contig with a sequence, the index none"; return false; }
            return true;
        }
        if(pos!=hdrStart[full[0]]){ why="the FASTA has a contig before "+ents[full[0]].name+", the first of the index"; return false; }
        for(size_t i=0;i<full.size();i++){
            size_t k=full[i];
            pos=skipToNextContig(in, endPos[k], ch, &empties);
            if(i+1<full.size()){
                size_t n=full[i+1];
                if(ch!='>' || pos!=hdrStart[n]){ why="something other than the header of "+ents[n].name+" follows "+ents[k].name; return false; }
            }else if(ch!=EOF){
                why="the FASTA goes on after "+ents[k].name+", the last contig of the index"; return false;
            }
        }
        return true;
    }
    static bool byOffset(const FaiEntry & a, const FaiEntry & b){ return a.off<b.off; }

    string file;
    map<string,uint64_t> offsets;
};

/////////////////////////////////////////////////////////////////////////////
// Trusted regions
/////////////////////////////////////////////////////////////////////////////

typedef vector< pair<int64_t,int64_t> > IntervalList; // half-open, sorted, merged

static bool readBed(const string & fn, map<string,IntervalList> & bed, uint64_t & nlines){
    igzstream in(fn.c_str()); // reads plain or gzipped files
    if(!in.good()){ cerr<<"Error: cannot open the BED file "<<fn<<endl; return false; }
    map<string,IntervalList> raw;
    string line;
    nlines=0;
    uint64_t lineno=0;
    while(getline(in,line)){
        lineno++;
        if(!line.empty() && line[line.size()-1]=='\r') line.erase(line.size()-1);
        if(line.empty() || line[0]=='#' || strBeginsWith(line,"track") || strBeginsWith(line,"browser")) continue;
        vector<string> f=allTokensWhiteSpaces(line);
        if(f.size()<3){ cerr<<"Error: line "<<lineno<<" of "<<fn<<" has fewer than 3 fields"<<endl; return false; }
        char * e1; char * e2;
        long long s=strtoll(f[1].c_str(),&e1,10);
        long long e=strtoll(f[2].c_str(),&e2,10);
        if(*e1!='\0' || *e2!='\0' || s<0 || e<s){ cerr<<"Error: line "<<lineno<<" of "<<fn<<" does not have valid start/end coordinates"<<endl; return false; }
        if(e==s) continue;
        raw[f[0]].push_back(make_pair((int64_t)s,(int64_t)e));
        nlines++;
    }
    for(map<string,IntervalList>::iterator it=raw.begin();it!=raw.end();++it){
        IntervalList & v=it->second;
        sort(v.begin(),v.end());
        IntervalList m;
        for(size_t i=0;i<v.size();i++){
            if(!m.empty() && v[i].first<=m.back().second) m.back().second=max(m.back().second,v[i].second);
            else m.push_back(v[i]);
        }
        bed[it->first]=m;
    }
    return true;
}

/////////////////////////////////////////////////////////////////////////////
// Per-site tallies used to mask what looks like real variation
/////////////////////////////////////////////////////////////////////////////

struct Site {
    uint32_t depth;   // reads with a base or a deletion here
    uint32_t cnt[6];  // A C G T, deletion, insertion right after this base
    Site(): depth(0){ memset(cnt,0,sizeof(cnt)); }
};

struct PendingRead {
    int32_t gid;      // contig id
    int64_t start;    // 0-based first aligned reference base
    int64_t end;      // one past the last
    uint32_t flag;
    vector<CigarOp> cigar;
    string seq;
    string qual;
    bool overlaps;    // has an aligned base in a trusted region
};

/////////////////////////////////////////////////////////////////////////////
// The profiler
/////////////////////////////////////////////////////////////////////////////

class Profiler {
public:
    Options opt;
    Counters cnt;
    MateStats mates[2];
    Fasta fasta;
    map<string,IntervalList> bed;
    vector<string> contigNames; // global contig id -> name
    map<string,int> contigId;

    // current contig
    int curGid;
    string curRef;
    bool curRefLoaded;
    const IntervalList * curBed;
    // window of tallies [winStart, winStart+sites.size())
    int64_t winStart;
    deque<Site> sites;
    deque<PendingRead> buffer;
    // Unsorted input (--no-mask) comes back to contigs it has left.  A contig
    // read from the FASTA a second time is kept in memory when left again,
    // up to REF_CACHE_BYTES, so sorted input never uses the cache.
    static const uint64_t REF_CACHE_BYTES = (uint64_t)1 << 30;
    set<string> loadedOnce;          // contigs read from the FASTA at least once
    set<string> reloaded;            // ... and at least twice
    map<string,string> refCache;     // name -> sequence
    deque<string> refCacheOrder;     // least recently stored first
    uint64_t refCacheBytes;
    uint64_t refLoads, refCacheHits;

    Profiler(): curGid(-1), curRefLoaded(false), curBed(0), winStart(0),
        refCacheBytes(0), refLoads(0), refCacheHits(0){}

    // Keeps the sequence of the contig being left, if it was read twice.
    void stashCurrent(){
        if(curGid<0 || !curRefLoaded) return;
        const string & name=contigNames[curGid];
        if(!reloaded.count(name) || refCache.count(name)) return;
        uint64_t sz=curRef.size();
        if(sz>REF_CACHE_BYTES) return;
        while(refCacheBytes+sz>REF_CACHE_BYTES && !refCacheOrder.empty()){
            map<string,string>::iterator it=refCache.find(refCacheOrder.front());
            if(it!=refCache.end()){ refCacheBytes-=it->second.size(); refCache.erase(it); }
            refCacheOrder.pop_front();
        }
        refCache[name].swap(curRef);
        refCacheOrder.push_back(name);
        refCacheBytes+=sz;
    }

    bool loadRef(const string & name){
        map<string,string>::iterator it=refCache.find(name);
        if(it!=refCache.end()){
            curRef.swap(it->second);
            refCacheBytes-=curRef.size();
            refCache.erase(it);
            for(size_t k=0;k<refCacheOrder.size();k++)
                if(refCacheOrder[k]==name){ refCacheOrder.erase(refCacheOrder.begin()+k); break; }
            refCacheHits++;
            return true;
        }
        refLoads++;
        if(loadedOnce.count(name)) reloaded.insert(name); else loadedOnce.insert(name);
        return fasta.load(name,curRef);
    }

    int globalId(const string & name){
        map<string,int>::iterator it=contigId.find(name);
        if(it!=contigId.end()) return it->second;
        int id=(int)contigNames.size();
        contigNames.push_back(name);
        contigId[name]=id;
        return id;
    }

    inline bool inBed(int64_t pos) const {
        if(curBed==0) return false;
        // last interval with start <= pos
        IntervalList::const_iterator it=upper_bound(curBed->begin(),curBed->end(),make_pair(pos,(int64_t)INT64_MAX));
        if(it==curBed->begin()) return false;
        --it;
        return pos<it->second;
    }

    inline Site * site(int64_t pos){
        if(pos<winStart) return 0;
        int64_t off=pos-winStart;
        if(off>=(int64_t)sites.size()) sites.resize(off+1);
        return &sites[off];
    }

    inline int refCode(int64_t pos) const {
        if(!curRefLoaded || pos<0 || pos>=(int64_t)curRef.size()) return 4;
        return base2code(curRef[pos]);
    }

    // What this site's tallies say: 0 usable, 1 masked as variable, 2 above --max-depth
    int siteState(int64_t pos){
        if(!opt.mask && opt.maxDepth<=0) return 0;
        if(pos<winStart || pos-winStart>=(int64_t)sites.size()) return 0;
        const Site & s=sites[pos-winStart];
        if(opt.maxDepth>0 && (int64_t)s.depth>opt.maxDepth) return 2;
        if(opt.mask && (int)s.depth>=opt.maskDepth){
            int rb=refCode(pos);
            uint32_t maxAlt=0;
            for(int b=0;b<4;b++) if(b!=rb) maxAlt=max(maxAlt,s.cnt[b]);
            maxAlt=max(maxAlt,s.cnt[4]);
            maxAlt=max(maxAlt,s.cnt[5]);
            if((int)maxAlt>=opt.maskAlt && (double)maxAlt>=opt.maskFrac*(double)s.depth) return 1;
        }
        return 0;
    }

    // Drops the tallies of the sites before pos, counting those that were masked.
    void pruneBefore(int64_t pos){
        while(!sites.empty() && winStart<pos){
            if(sites.front().depth>0 && inBed(winStart)){
                cnt.sitesSeen++;
                int st=siteState(winStart);
                if(st==1) cnt.sitesMasked++;
                if(st==2) cnt.sitesDepthCapped++;
            }
            sites.pop_front();
            winStart++;
        }
        if(sites.empty()) winStart=max(winStart,pos);
    }

    void flushAll(){
        while(!buffer.empty()){ finalize(buffer.front()); buffer.pop_front(); }
        pruneBefore(INT64_MAX);
        sites.clear();
        winStart=0;
    }

    void switchContig(int gid){
        flushAll();
        stashCurrent();
        curGid=gid;
        const string & name=contigNames[gid];
        map<string,IntervalList>::const_iterator it=bed.find(name);
        curBed=(it==bed.end()) ? 0 : &it->second;
        curRef.clear();
        curRefLoaded=false;
        // The sequence is needed for the error counts (trusted contigs) and,
        // with --qual-from all, for the mismatch filter of every mapped read.
        if((curBed!=0 || opt.qualFrom==QF_ALL) && fasta.has(name)){
            curRefLoaded=loadRef(name);
        }
        winStart=0;
    }

    // Adds the qualities of a whole read (in sequencing order) to the profile.
    void addWholeReadQual(LenStats * ls, const string & seq, const string & qual, bool rev, int hardL, int origLen){
        for(size_t i=0;i<seq.size();i++){
            int j=hardL+(int)i;
            int cyc=rev ? origLen-1-j : j;
            int b=base2code(seq[i]);
            if(rev) b=compCode(b);
            int q=(unsigned char)qual[i]-33;
            ls->qc(cyc,b,q)++;
        }
    }

    static int mateOf(uint32_t flag){
        if((flag & 0x1) && (flag & 0x80) && !(flag & 0x40)) return 1;
        return 0;
    }

    static bool qualitiesOk(const BamAlignment & al){
        if(al.QueryBases.empty() || al.Qualities.size()!=al.QueryBases.size()) return false;
        if(al.Qualities=="*") return false;
        for(size_t i=0;i<al.Qualities.size();i++){
            int q=(unsigned char)al.Qualities[i];
            if(q<33 || q>33+MAXQ) return false;
        }
        return true;
    }

    // One record of the input, in coordinate order when the mask is on.
    void process(const BamAlignment & al, int gid){
        cnt.records++;
        uint32_t flag=al.AlignmentFlag;
        if(flag & 0x100){ cnt.skipped[SK_SECONDARY]++; return; }
        if(flag & 0x800){ cnt.skipped[SK_SUPPLEMENTARY]++; return; }
        if((flag & 0x200) && !opt.keepQCfail){ cnt.skipped[SK_QCFAIL]++; return; }
        if((flag & 0x400) && !opt.keepDups){ cnt.skipped[SK_DUPLICATE]++; return; }
        if(!qualitiesOk(al)){ cnt.skipped[SK_NOQUAL]++; return; }
        {
            // the read as sequenced, hard clips included: a corrupt or absurd
            // CIGAR (200000000H10M) must not size the statistics
            int64_t full=(int64_t)al.QueryBases.size();
            const vector<CigarOp> & cg=al.CigarData;
            if(!cg.empty() && cg.front().Type=='H') full+=cg.front().Length;
            if(cg.size()>1 && cg.back().Type=='H') full+=cg.back().Length;
            if(full>(int64_t)opt.maxReadLen){
                if(cnt.skipped[SK_TOOLONG]<5)
                    cerr<<"Warning: read "<<al.Name<<" is "<<full<<" bases long with its hard clips, more than --max-readlen ("<<opt.maxReadLen<<"), skipped"<<(cnt.skipped[SK_TOOLONG]==4 ? " (further ones not reported)" : "")<<endl;
                cnt.skipped[SK_TOOLONG]++;
                return;
            }
        }

        bool mapped=(flag & 0x4)==0 && gid>=0 && !al.CigarData.empty();
        if(!mapped){
            if(opt.qualFrom!=QF_ALL){ cnt.skipped[SK_UNMAPPED]++; return; }
            // Qualities only.  An unmapped record holds the read as sequenced
            // unless 0x10 says otherwise.
            int origLen=(int)al.QueryBases.size();
            LenStats * ls=mates[mateOf(flag)].get(origLen);
            cnt.accepted++;
            if(ls==0) return;
            ls->reads++;
            addWholeReadQual(ls,al.QueryBases,al.Qualities,(flag & 0x10)!=0,0,origLen);
            return;
        }
        if(al.MapQuality==255) cnt.mapq255++;
        else if(al.MapQuality<opt.minMapq){ cnt.skipped[SK_MAPQ]++; return; }

        if(gid!=curGid) switchContig(gid);
        if(!curRefLoaded){
            if(!fasta.has(contigNames[gid])){ cnt.skipped[SK_NOREF]++; return; }
            if(opt.qualFrom!=QF_ALL){ cnt.skipped[SK_OUTSIDE]++; return; } // contig without trusted regions
        }

        int64_t start=al.Position;
        // Everything aligned before this read's start is complete.
        while(!buffer.empty() && buffer.front().end<=start){ finalize(buffer.front()); buffer.pop_front(); }
        pruneBefore(buffer.empty() ? start : min(start,buffer.front().start));

        PendingRead pr;
        pr.gid=gid; pr.start=start; pr.flag=flag;
        pr.cigar=al.CigarData; pr.seq=al.QueryBases; pr.qual=al.Qualities;
        pr.overlaps=false;
        // Walks the alignment once to find its end and to add the tallies.
        int64_t r=start; size_t i=0;
        bool tally=(opt.mask || opt.maxDepth>0);
        bool cigarTooLong=false;
        for(size_t k=0;k<pr.cigar.size();k++){
            const CigarOp & op=pr.cigar[k];
            switch(op.Type){
            case 'M': case '=': case 'X':
                for(uint32_t l=0;l<op.Length;l++,r++,i++){
                    if(i>=pr.seq.size()){ cigarTooLong=true; break; }
                    if(inBed(r)){
                        pr.overlaps=true;
                        if(tally){ Site * s=site(r); if(s){ s->depth++; int b=base2code(pr.seq[i]); if(b<4) s->cnt[b]++; } }
                    }
                }
                break;
            case 'I':
                if(tally && r>0 && inBed(r-1)){ Site * s=site(r-1); if(s) s->cnt[5]++; }
                i+=op.Length;
                break;
            case 'D':
                for(uint32_t l=0;l<op.Length;l++,r++){
                    if(tally && inBed(r)){ Site * s=site(r); if(s){ s->depth++; s->cnt[4]++; } }
                }
                break;
            case 'N':
                r+=op.Length;
                break;
            case 'S':
                i+=op.Length;
                break;
            default: // H, P
                break;
            }
        }
        pr.end=r;
        if(cigarTooLong || i!=pr.seq.size()){
            if(cnt.skipped[SK_BADCIGAR]<5)
                cerr<<"Warning: CIGAR and sequence lengths disagree for read "<<al.Name<<", skipped"<<(cnt.skipped[SK_BADCIGAR]==4 ? " (further ones not reported)" : "")<<endl;
            cnt.skipped[SK_BADCIGAR]++;
            return;
        }
        if(pr.end<=pr.start){ cnt.skipped[SK_NOALIGNED]++; return; }
        if(!pr.overlaps && opt.qualFrom!=QF_ALL){ cnt.skipped[SK_OUTSIDE]++; return; }
        if(!pr.overlaps || !tally){
            finalize(pr);
        }else{
            buffer.push_back(pr);
            if(buffer.size()>cnt.maxBuffered) cnt.maxBuffered=buffer.size();
        }
    }

    struct Obs { int cyc; int q; int rb; int b; }; // sequencer orientation
    struct IndelObs { int cyc; int len; bool ins; };

    // All reads covering this read's positions have been seen: decide on it and count it.
    void finalize(const PendingRead & pr){
        bool rev=(pr.flag & 0x10)!=0;
        int hardL=0, hardR=0;
        if(!pr.cigar.empty() && pr.cigar.front().Type=='H') hardL=pr.cigar.front().Length;
        if(pr.cigar.size()>1 && pr.cigar.back().Type=='H') hardR=pr.cigar.back().Length;
        int origLen=hardL+(int)pr.seq.size()+hardR;

        vector<Obs> obs;
        vector<IndelObs> indels;
        vector<int> regionQual; // indices into seq of the bases in trusted regions
        uint64_t aligned=0, events=0;
        uint64_t soft=0;
        uint64_t trusted=0, masked=0, capped=0, refN=0;

        int64_t r=pr.start; int i=0;
        for(size_t k=0;k<pr.cigar.size();k++){
            const CigarOp & op=pr.cigar[k];
            switch(op.Type){
            case 'M': case '=': case 'X':
                for(uint32_t l=0;l<op.Length;l++,r++,i++){
                    int rb=refCode(r);
                    int b=base2code(pr.seq[i]);
                    if(rb<4 && b<4){ aligned++; if(rb!=b) events++; }
                    if(!pr.overlaps || !inBed(r)) continue;
                    trusted++;
                    int st=siteState(r);
                    if(st==1){ masked++; continue; }
                    if(st==2){ capped++; continue; }
                    if(rb==4){ refN++; continue; }
                    int j=hardL+i;
                    Obs o;
                    o.cyc=rev ? origLen-1-j : j;
                    o.q=(unsigned char)pr.qual[i]-33;
                    o.rb=rev ? compCode(rb) : rb;
                    o.b=rev ? compCode(b) : b;
                    obs.push_back(o);
                    regionQual.push_back(i);
                }
                break;
            case 'I':{
                events++;
                bool ok=pr.overlaps && r>0 && inBed(r-1) && siteState(r-1)==0 && refCode(r-1)<4;
                if(ok){
                    // cycle of the first inserted base in sequencing order
                    int j=rev ? hardL+i+(int)op.Length-1 : hardL+i;
                    IndelObs io; io.cyc=rev ? origLen-1-j : j; io.len=op.Length; io.ins=true;
                    indels.push_back(io);
                    for(uint32_t l=0;l<op.Length;l++) regionQual.push_back(i+l);
                }
                i+=op.Length;
                break;
            }
            case 'D':{
                events++;
                bool ok=pr.overlaps;
                for(uint32_t l=0;l<op.Length && ok;l++){
                    if(!inBed(r+l) || siteState(r+l)!=0 || refCode(r+l)==4) ok=false;
                }
                if(ok){
                    // the deletion follows the last base read before it
                    int j=rev ? hardL+i : hardL+i-1;
                    if(j<hardL) j=hardL;
                    if(j>hardL+(int)pr.seq.size()-1) j=hardL+(int)pr.seq.size()-1;
                    IndelObs io; io.cyc=rev ? origLen-1-j : j; io.len=op.Length; io.ins=false;
                    indels.push_back(io);
                }
                r+=op.Length;
                break;
            }
            case 'N':
                r+=op.Length;
                break;
            case 'S':
                soft+=op.Length;
                i+=op.Length;
                break;
            default:
                break;
            }
        }

        if(aligned==0){ cnt.skipped[SK_NOALIGNED]++; return; }
        if((double)events > opt.maxMismatchFrac*(double)aligned){ cnt.skipped[SK_MISMATCH]++; return; }

        cnt.accepted++;
        if(hardL>0 || hardR>0) cnt.hardClippedReads++;
        if(soft>0){ cnt.softClippedReads++; cnt.softClippedBases+=soft; }
        cnt.trustedAligned+=trusted;
        cnt.maskedBases+=masked;
        cnt.depthCappedBases+=capped;
        cnt.refNBases+=refN;

        LenStats * ls=mates[mateOf(pr.flag)].get(origLen);
        if(ls==0) return; // a length whose statistics are not kept: counted only
        ls->reads++;

        if(opt.qualFrom==QF_REGION){
            for(size_t k=0;k<regionQual.size();k++){
                int ii=regionQual[k];
                int j=hardL+ii;
                int cyc=rev ? origLen-1-j : j;
                int b=base2code(pr.seq[ii]);
                if(rev) b=compCode(b);
                ls->qc(cyc,b,(unsigned char)pr.qual[ii]-33)++;
            }
        }else{
            addWholeReadQual(ls,pr.seq,pr.qual,rev,hardL,origLen);
        }

        for(size_t k=0;k<obs.size();k++){
            const Obs & o=obs[k];
            if(o.b==4){ ls->ncalls[o.cyc]++; continue; }
            if(opt.noDamage && ((o.rb==1 && o.b==3) || (o.rb==2 && o.b==0))){ ls->damageExcluded++; continue; }
            ls->bases[o.cyc]++;
            ls->sb(o.cyc,o.rb,o.b)++;
            ls->qBases[(size_t)o.cyc*NQ+o.q]++;
            if(o.rb!=o.b) ls->qMism[(size_t)o.cyc*NQ+o.q]++;
        }
        for(size_t k=0;k<indels.size();k++){
            const IndelObs & io=indels[k];
            if(io.ins){ ls->insEv[io.cyc]++; ls->insB[io.cyc]+=io.len; }
            else      { ls->delEv[io.cyc]++; ls->delB[io.cyc]+=io.len; }
            int hl=io.len;
            if(hl>INDEL_LEN_CAP){ hl=INDEL_LEN_CAP; ls->indelLenCapped++; }
            (io.ins ? ls->insLen : ls->delLen)[hl]++;
        }
    }
};

/////////////////////////////////////////////////////////////////////////////
// Output
/////////////////////////////////////////////////////////////////////////////

static double phred(double p){ return -10.0*log10(p); }

// Quality to write for each (cycle, reported quality) with --recal.  A
// reported quality is kept unless the errors seen contradict it: first over
// all cycles (|z|>3 against the rate it stands for, then the observed rate is
// used), then at each cycle against that (|z|>4, a stricter bar since there
// are many cycles; such a cycle keeps the reported quality if it agrees with
// it, |z|<=3, and gets its own observed rate otherwise).  Calibrated
// qualities are thus left alone, rather than moved to a neighboring integer
// by sampling noise.
// Is m errors surprising when e are expected, at the level of a z-score of
// zlim (one-sided tail 0.5*erfc(zlim/sqrt(2)))?  Exact Poisson tails when few
// errors are expected, where the normal approximation would flag cells with
// 2 errors for 0.1 expected; the normal approximation above that.
static bool surprising(double m, double e, double zlim){
    double alpha=0.5*erfc(zlim/sqrt(2.0));
    if(e<=0) return m>0 && zlim<38;
    if(e>100){
        double z=(m-e)/sqrt(e);
        return fabs(z)>zlim;
    }
    double tail=0;
    if(m>=e){ // P(X>=m)
        for(double k=m;;k++){
            double t=exp(k*log(e)-e-lgamma(k+1));
            tail+=t;
            if(t<tail*1e-12 || k>m+10000) break;
        }
    }else{    // P(X<=m)
        for(double k=0;k<=m;k++) tail+=exp(k*log(e)-e-lgamma(k+1));
    }
    return tail<alpha;
}

static int phredRound(double p){
    int q=(int)floor(phred(p)+0.5);
    return max(0,min(MAXQ,q));
}

static vector<int> recalibrationMap(const LenStats * ls, int L, int & changedQ){
    vector<int> m((size_t)L*NQ);
    changedQ=0;
    for(int q=0;q<NQ;q++){
        double nq=0, mq=0;
        for(int c=0;c<L;c++){ nq+=ls->qBases[(size_t)c*NQ+q]; mq+=ls->qMism[(size_t)c*NQ+q]; }
        double eq=min(0.75,pow(10.0,-q/10.0));
        double pq=eq;
        int qq=q;
        if(nq>0 && surprising(mq,nq*eq,3)){
            pq=(mq+0.5)/(nq+1.0); qq=phredRound(pq); if(qq!=q) changedQ++;
        }
        for(int c=0;c<L;c++){
            double n=ls->qBases[(size_t)c*NQ+q], mm=ls->qMism[(size_t)c*NQ+q];
            int qc=qq;
            if(n>0 && surprising(mm,n*pq,4)){
                // unlike the other cycles: keep the reported quality if
                // this cycle agrees with it, else use what it shows
                qc=surprising(mm,n*eq,3) ? phredRound((mm+0.5)/(n+1.0)) : q;
            }
            m[(size_t)c*NQ+q]=qc;
        }
    }
    return m;
}

// Writes the profile in the format of art_profiler_illumina: for each of
// ".", A, T, G, C, N and each cycle, a line with the qualities seen and a
// line with their cumulative counts.  A row without data is written as just
// "symbol<TAB>cycle", as in ART's own profiles.  ART reads only the "." rows
// (and the A/T/G/C rows with -sp) and stops on an empty one, so those always
// get data: a base never seen at a cycle gets the "." distribution of that
// cycle, and a cycle without any data (only possible with --qual-from region)
// gets the one of the nearest cycle that has some.
static bool writeProfile(const string & fn, const LenStats * ls, int L, const vector<int> * recal, bool skipN, int & fallbacks, int & emptyCycles, uint64_t & merged, uint64_t & capped){
    fallbacks=0;
    emptyCycles=0;
    merged=0;
    capped=0;
    // histograms [cycle][row][q], recalibrated if asked
    vector< vector<uint64_t> > H((size_t)L*6, vector<uint64_t>(NQ,0));
    vector<uint64_t> tot((size_t)L*6,0);
    for(int c=0;c<L;c++){
        for(int b=0;b<5;b++){
            if(skipN && b==4) continue; // --no-ncalls
            int row=0;
            for(int s=1;s<6;s++) if(ARTCODE[s]==b) row=s;
            for(int q=0;q<NQ;q++){
                uint64_t n=ls->qcount[((size_t)c*5+b)*NQ+q];
                if(n==0) continue;
                int qq=recal ? (*recal)[(size_t)c*NQ+q] : q;
                if(qq>ART_MAXQ){ qq=ART_MAXQ; capped+=n; }
                H[(size_t)c*6+row][qq]+=n;
                H[(size_t)c*6+0][qq]+=n;
                tot[(size_t)c*6+row]+=n;
                tot[(size_t)c*6+0]+=n;
            }
        }
    }
    // cycles without data borrow from the nearest cycle with data
    vector<int> src(L,-1);
    for(int c=0;c<L;c++){
        if(tot[(size_t)c*6]>0){ src[c]=c; continue; }
        for(int d=1;d<L && src[c]<0;d++){
            if(c-d>=0 && tot[(size_t)(c-d)*6]>0) src[c]=c-d;
            else if(c+d<L && tot[(size_t)(c+d)*6]>0) src[c]=c+d;
        }
        if(src[c]<0){ cerr<<"Error: no quality data at all for "<<fn<<endl; return false; }
        emptyCycles++;
    }
    ofstream out(fn.c_str());
    if(!out.good()){ cerr<<"Error: cannot write to "<<fn<<endl; return false; }
    for(int s=0;s<6;s++){
        for(int c=0;c<L;c++){
            const vector<uint64_t> * h=&H[(size_t)c*6+s];
            if(s==0 && src[c]!=c) h=&H[(size_t)src[c]*6];
            if(s>0 && s<5 && tot[(size_t)c*6+s]==0){ h=&H[(size_t)src[c]*6]; fallbacks++; }
            // ART rescales the cumulative counts to 10^6 and keys a map with
            // ceil(cum/denom): two entries with the same key collide and the
            // later one, always the rarer, takes the mass of the earlier.  So
            // an entry ART cannot tell from the previous one is merged into it.
            vector<int> qs;
            vector<uint64_t> cums;
            uint64_t total=0;
            for(int q=0;q<NQ;q++) total+=(*h)[q];
            double denom=(double)total/1000000.0;
            uint64_t cum=0;
            for(int q=0;q<NQ;q++){
                if(!(*h)[q]) continue;
                cum+=(*h)[q];
                if(!qs.empty() && ceil((double)cum/denom)==ceil((double)cums.back()/denom)){
                    cums.back()=cum;
                    merged++;
                    continue;
                }
                qs.push_back(q);
                cums.push_back(cum);
            }
            out<<ARTSYM[s]<<'\t'<<c;
            for(size_t k=0;k<qs.size();k++) out<<'\t'<<qs[k];
            out<<'\n';
            out<<ARTSYM[s]<<'\t'<<c;
            for(size_t k=0;k<cums.size();k++) out<<'\t'<<cums[k];
            out<<'\n';
        }
    }
    out.close();
    if(out.fail()){ cerr<<"Error: cannot write to "<<fn<<endl; return false; }
    return true;
}

// Expected number of insertions (or deletions) art_illumina places in a read
// of length L when given the per-base rate p, as gargammel's art_illumina
// draws them (seqRead.h set_rate()/get_indel()): rate[i]=P(X>=i+1) with
// X~Binomial(L,p), the table cut once its running sum reaches 0.999999, then
// read from the top with a fresh uniform draw at each step.  This is more than
// L*p (by about L*p/2 in relative terms), so the rate to give ART is smaller
// than the rate observed.
static double artExpectedIndels(int L, double p){
    if(p<1e-30 || L<=0) return 0;
    if(p>=1) return L;
    vector<double> pmf(L+1);
    for(int x=0;x<=L;x++)
        pmf[x]=exp(lgamma(L+1.0)-lgamma(x+1.0)-lgamma(L-x+1.0)+x*log(p)+(L-x)*log1p(-p));
    vector<double> tail(L+2,0.0); // tail[k]=P(X>=k)
    for(int k=L;k>=0;k--) tail[k]=tail[k+1]+pmf[k];
    vector<double> rate;
    double cdf=0;
    for(int i=0;i<L;i++){
        double tp=tail[i+1];
        rate.push_back(tp);
        cdf+=tp;
        if(cdf>=0.999999) break;
    }
    double e=0, none=1; // none: probability that no larger count was picked
    for(int i=(int)rate.size()-1;i>=0;i--){
        double r=min(1.0,rate[i]);
        e+=(i+1)*none*r;
        none*=(1-r);
    }
    return e;
}

// The per-base rate to give art_illumina so that it produces, on average,
// the observed number of indels per base in reads of length L.
static double artRateFor(double observed, int L){
    if(observed<=0) return 0;
    double target=observed*L;
    double lo=0, hi=observed;
    while(artExpectedIndels(L,hi)<target && hi<1) hi=min(1.0,hi*2);
    for(int it=0;it<100;it++){
        double mid=0.5*(lo+hi);
        if(artExpectedIndels(L,mid)<target) lo=mid; else hi=mid;
    }
    return 0.5*(lo+hi);
}

static string fmtRate(double num, double den){
    if(den<=0) return "NA";
    ostringstream o;
    o<<setprecision(3)<<(num/den);
    return o.str();
}

// mean event length, 2 decimals
static string fmtMean(double num, double den){
    if(den<=0) return "NA";
    ostringstream o;
    o<<fixed<<setprecision(2)<<(num/den)<<" bp";
    return o.str();
}

static string fmtPct(double num, double den){
    if(den<=0) return "NA";
    ostringstream o;
    o<<fixed<<setprecision(2)<<(100.0*num/den)<<"%";
    return o.str();
}

/////////////////////////////////////////////////////////////////////////////
// Input: one or more BAM files, merged by coordinate when their headers agree
/////////////////////////////////////////////////////////////////////////////

struct Input {
    BamReader reader;
    BamAlignment al;
    bool has;
    vector<int> gidOf;     // local reference id -> global contig id
    int32_t lastRef; int32_t lastPos;
    string name;
    Input(): has(false), lastRef(-1), lastPos(-1){}
};

// Whole-string integer, as strtol reads it; false on anything else.
static bool parseInt(const char * s, long & v){
    if(s==0 || *s=='\0') return false;
    char * e=0; errno=0;
    long x=strtol(s,&e,10);
    if(errno!=0 || e==s || *e!='\0') return false;
    v=x; return true;
}

// Whole-string floating point number; false on anything else (or nan/inf).
static bool parseDouble(const char * s, double & v){
    if(s==0 || *s=='\0') return false;
    char * e=0; errno=0;
    double x=strtod(s,&e);
    if(errno!=0 || e==s || *e!='\0' || !(x==x) || x>1e300 || x<-1e300) return false;
    v=x; return true;
}

static bool nextRecord(Input & in, bool checkSorted){
    in.has=in.reader.GetNextAlignment(in.al);
    if(!in.has) return false;
    if(checkSorted && in.al.RefID>=0){
        if(in.al.RefID<in.lastRef || (in.al.RefID==in.lastRef && in.al.Position<in.lastPos)){
            cerr<<"Error: "<<in.name<<" is not sorted by coordinate (record "<<in.al.Name<<"). Sort it with \"samtools sort\", or use --no-mask (and no --max-depth) to process it unsorted."<<endl;
            exit(1);
        }
        in.lastRef=in.al.RefID; in.lastPos=in.al.Position;
    }else if(checkSorted && in.al.RefID<0){
        in.lastRef=INT_MAX;
    }
    return true;
}

static inline int64_t sortKey(const Input & in){
    int64_t ref=(in.al.RefID<0) ? (int64_t)INT_MAX : (int64_t)in.al.RefID;
    return (ref<<32) | (int64_t)(uint32_t)max(in.al.Position,0);
}

/////////////////////////////////////////////////////////////////////////////

int main(int argc, char *argv[]){
    Options opt;
    string cmdLine; // for the comments of the error model
    for(int i=0;i<argc;i++){
        string a(argv[i]);
        for(size_t k=0;k<a.size();k++) if(a[k]=='\n' || a[k]=='\r') a[k]=' ';
        cmdLine+=(i ? " " : "")+a;
    }
    const string usage=string(""+
        string(argv[0])+" [options] -r [ref.fa] -b [trusted.bed] -o [out prefix] [in1.bam] ([in2.bam] ...)\n\n"+
        "Builds an Illumina read-quality profile in the format of ART (art_illumina -1/-2)\n"+
        "from reads aligned to a reference.  Differences from the reference are counted as\n"+
        "sequencing errors only inside the trusted regions of the BED file: regions that\n"+
        "are very likely monomorphic in the sample and highly mappable.  The BAM files must\n"+
        "be sorted by coordinate (no index needed) and are read once.\n\n"+
        "Writes [prefix]R1.txt, and [prefix]R2.txt if there are second reads (ART profiles),\n"+
        "[prefix].stats.tsv (per-cycle, per-quality and indel-length statistics),\n"+
        "[prefix]errmodel.txt (the error model of seqSim --errmodel: substitution types and\n"+
        "indel lengths of the reads the profiles come from), and a summary on stderr.\n\n"+
        "Required:\n"+
        "\t"+"-r,--ref    [FASTA]"+"\t\t"+"Reference the reads were aligned to (uncompressed; a matching .fai is used)\n"+
        "\t"+"-b,--bed    [BED]"+"\t\t"+"Trusted regions (0-based, half-open; may be gzipped)\n"+
        "\t"+"-o,--out    [prefix]"+"\t\t"+"Prefix of the output files\n"+
        "\n"+
        "Which bases and reads are used:\n"+
        "\t"+"--qual-from [mode]"+"\t\t"+"Where the quality distributions come from (default: overlap):\n"+
        "\t\t\t\t\t"+"  overlap: every cycle of the reads that pass the filters and have an\n"+
        "\t\t\t\t\t"+"           aligned base in a trusted region\n"+
        "\t\t\t\t\t"+"  all:     every cycle of every read that passes the filters, anywhere,\n"+
        "\t\t\t\t\t"+"           unmapped reads included\n"+
        "\t\t\t\t\t"+"  region:  only the bases aligned in trusted regions (and not masked)\n"+
        "\t"+"--len [N]"+"\t\t\t"+"Profile length: use only the reads of this length (default: the most\n"+
        "\t\t\t\t\t"+"common length, chosen separately for R1 and R2)\n"+
        "\t"+"--mapq [N]"+"\t\t\t"+"Minimum mapping quality (default: "+stringify(opt.minMapq)+"; 255, \"unavailable\", passes)\n"+
        "\t"+"--max-mm [F]"+"\t\t\t"+"Drop reads whose mismatches plus indels exceed this fraction of their\n"+
        "\t\t\t\t\t"+"aligned bases, they are probably misplaced (default: "+stringify(opt.maxMismatchFrac)+")\n"+
        "\t"+"--max-readlen [N]"+"\t\t"+"Skip reads longer than N bases, hard clips included (default: "+stringify(opt.maxReadLen)+")\n"+
        "\t"+"--keep-dups"+"\t\t\t"+"Use reads flagged as duplicates (0x400)\n"+
        "\t"+"--keep-qcfail"+"\t\t\t"+"Use reads flagged as failing QC (0x200)\n"+
        "\t\t\t\t\t"+"Secondary (0x100) and supplementary (0x800) alignments are never used.\n"+
        "\n"+
        "Masking sites that look like real variation:\n"+
        "\t"+"--no-mask"+"\t\t\t"+"Count every difference in the trusted regions as an error.  The input\n"+
        "\t\t\t\t\t"+"need not be sorted then; contigs come back into memory from a cache of\n"+
        "\t\t\t\t\t"+"1 GB, beyond which each switch rereads the contig from the FASTA (slow)\n"+
        "\t"+"--mask-depth [N]"+"\t\t"+"Only sites covered by at least N reads can be masked (default: "+stringify(opt.maskDepth)+")\n"+
        "\t"+"--mask-frac [F]"+"\t\t\t"+"Mask a site if its most common non-reference allele (base, deletion or\n"+
        "\t\t\t\t\t"+"insertion) is carried by at least this fraction of the reads (default: "+stringify(opt.maskFrac)+")\n"+
        "\t"+"--mask-alt [N]"+"\t\t\t"+"... and by at least N reads (default: "+stringify(opt.maskAlt)+")\n"+
        "\t"+"--max-depth [N]"+"\t\t\t"+"Ignore sites covered by more than N reads, a sign of collapsed repeats\n"+
        "\t\t\t\t\t"+"(default: no limit)\n"+
        "\n"+
        "Error model:\n"+
        "\t"+"--no-damage"+"\t\t\t"+"Leave C>T and G>A out of the error counts (ancient DNA)\n"+
        "\t"+"--recal"+"\t\t\t\t"+"Replace each quality by the error rate observed for it at that cycle,\n"+
        "\t\t\t\t\t"+"so that ART's substitutions follow the data rather than the qualities\n"+
        "\t\t\t\t\t"+"the sequencer reported (default: keep the reported qualities)\n"+
        "\t--no-ncalls\t\t\tLeave the N calls out of the quality distributions of the profiles.\n"+
        "\t\t\t\t\t"+"seqSim and art_illumina never write an N: the low quality of an N call\n"+
        "\t\t\t\t\t"+"would become a substitution, which the real N call is not\n"+
        "\n");

    if(argc==1 || (argc==2 && (string(argv[1])=="-h" || string(argv[1])=="-help" || string(argv[1])=="--help"))){
        cout<<"Usage:\t"<<usage<<endl;
        return (argc==1) ? 1 : 0;
    }

    for(int i=1;i<argc;i++){
        string a(argv[i]);
        bool hasNext=(i+1<argc);
        if(a=="-h" || a=="--help"){ cout<<"Usage:\t"<<usage<<endl; return 0; }
        if((a=="-r" || a=="--ref") && hasNext){ opt.refFile=argv[++i]; continue; }
        if((a=="-b" || a=="--bed") && hasNext){ opt.bedFile=argv[++i]; continue; }
        if((a=="-o" || a=="--out") && hasNext){ opt.outPrefix=argv[++i]; continue; }
        if(a=="--qual-from" && hasNext){
            string m(argv[++i]);
            if(m=="overlap") opt.qualFrom=QF_OVERLAP;
            else if(m=="all") opt.qualFrom=QF_ALL;
            else if(m=="region") opt.qualFrom=QF_REGION;
            else { cerr<<"Error: --qual-from must be overlap, all or region"<<endl; return 1; }
            continue;
        }
        // numeric options: the whole argument must be a number
        long lv=0; double dv=0;
        if(a=="--len" && hasNext){
            if(!parseInt(argv[++i],lv) || lv<=0 || lv>INT_MAX){ cerr<<"Error: --len must be a positive integer, not "<<argv[i]<<endl; return 1; }
            opt.forcedLen=(int)lv; continue;
        }
        if(a=="--mapq" && hasNext){
            if(!parseInt(argv[++i],lv) || lv<0 || lv>255){ cerr<<"Error: --mapq must be an integer from 0 to 255, not "<<argv[i]<<endl; return 1; }
            opt.minMapq=(int)lv; continue;
        }
        if(a=="--max-mm" && hasNext){
            if(!parseDouble(argv[++i],dv) || dv<0){ cerr<<"Error: --max-mm must be a number >= 0, not "<<argv[i]<<endl; return 1; }
            opt.maxMismatchFrac=dv; continue;
        }
        if(a=="--keep-dups"){ opt.keepDups=true; continue; }
        if(a=="--keep-qcfail"){ opt.keepQCfail=true; continue; }
        if(a=="--no-mask"){ opt.mask=false; continue; }
        if(a=="--mask-depth" && hasNext){
            if(!parseInt(argv[++i],lv) || lv>INT_MAX || lv<INT_MIN){ cerr<<"Error: --mask-depth must be an integer, not "<<argv[i]<<endl; return 1; }
            if(lv<1){ cerr<<"Warning: --mask-depth "<<lv<<" is taken as 1"<<endl; lv=1; }
            opt.maskDepth=(int)lv; continue;
        }
        if(a=="--mask-frac" && hasNext){
            if(!parseDouble(argv[++i],dv) || dv<=0 || dv>1){ cerr<<"Error: --mask-frac must be a number in (0,1], not "<<argv[i]<<endl; return 1; }
            opt.maskFrac=dv; continue;
        }
        if(a=="--mask-alt" && hasNext){
            if(!parseInt(argv[++i],lv) || lv>INT_MAX || lv<INT_MIN){ cerr<<"Error: --mask-alt must be an integer, not "<<argv[i]<<endl; return 1; }
            if(lv<1){ cerr<<"Warning: --mask-alt "<<lv<<" is taken as 1"<<endl; lv=1; }
            opt.maskAlt=(int)lv; continue;
        }
        if(a=="--max-depth" && hasNext){
            if(!parseInt(argv[++i],lv) || lv<0 || lv>INT_MAX){ cerr<<"Error: --max-depth must be an integer >= 0 (0: no limit), not "<<argv[i]<<endl; return 1; }
            opt.maxDepth=(int)lv; continue;
        }
        if(a=="--no-damage"){ opt.noDamage=true; continue; }
        if(a=="--recal"){ opt.recal=true; continue; }
        if(a=="--no-ncalls"){ opt.noNcalls=true; continue; }
        if(a=="--max-readlen" && hasNext){
            long v;
            if(!parseInt(argv[++i],v) || v<1 || v>100000000){ cerr<<"Error: --max-readlen must be a positive integer"<<endl; return 1; }
            opt.maxReadLen=(int)v; continue;
        }
        if(a.size()>1 && a[0]=='-'){ cerr<<"Error: unknown option or missing value: "<<a<<endl; return 1; }
        opt.bamFiles.push_back(a);
    }
    if(opt.refFile.empty() || opt.bedFile.empty() || opt.outPrefix.empty() || opt.bamFiles.empty()){
        cerr<<"Error: -r, -b, -o and at least one BAM file are required (see --help)"<<endl;
        return 1;
    }

    Profiler P;
    P.opt=opt;
    P.mates[0].forcedLen=P.mates[1].forcedLen=opt.forcedLen;
    if(!P.fasta.open(opt.refFile)) return 1;
    uint64_t bedLines=0;
    if(!readBed(opt.bedFile,P.bed,bedLines)) return 1;
    uint64_t bedBp=0;
    for(map<string,IntervalList>::const_iterator it=P.bed.begin();it!=P.bed.end();++it)
        for(size_t k=0;k<it->second.size();k++) bedBp+=it->second[k].second-it->second[k].first;
    if(bedBp==0){
        if(opt.qualFrom!=QF_ALL){
            cerr<<"Error: the BED file "<<opt.bedFile<<" has no region. With --qual-from all, seqProf can still build a profile from the qualities alone."<<endl;
            return 1;
        }
        cerr<<"Warning: the BED file has no region: no error statistics, the profile comes from the qualities alone"<<endl;
    }

    // Opens the inputs and checks whether their contigs agree.
    vector<Input*> inputs;
    bool sameDict=true;
    vector<string> dict0;
    for(size_t f=0;f<opt.bamFiles.size();f++){
        Input * in=new Input();
        in->name=opt.bamFiles[f];
        if(!in->reader.Open(in->name)){
            cerr<<"Error: cannot open the BAM file "<<in->name<<" ("<<in->reader.GetErrorString()<<")"<<endl;
            return 1;
        }
        const RefVector & rv=in->reader.GetReferenceData();
        vector<string> names;
        for(size_t k=0;k<rv.size();k++){
            names.push_back(rv[k].RefName+"\t"+stringify(rv[k].RefLength));
            in->gidOf.push_back(P.globalId(rv[k].RefName));
            if(P.bed.count(rv[k].RefName)){
                // clip the trusted regions to the contig
                IntervalList & v=P.bed[rv[k].RefName];
                while(!v.empty() && v.back().first>=(int64_t)rv[k].RefLength) v.pop_back();
                if(!v.empty() && v.back().second>(int64_t)rv[k].RefLength) v.back().second=rv[k].RefLength;
            }
        }
        if(f==0) dict0=names; else if(names!=dict0) sameDict=false;
        inputs.push_back(in);
    }
    {
        uint64_t missing=0;
        for(map<string,IntervalList>::const_iterator it=P.bed.begin();it!=P.bed.end();++it){
            if(!P.contigId.count(it->first)) missing++;
            else if(!P.fasta.has(it->first)) cerr<<"Warning: trusted contig "<<it->first<<" is not in the reference FASTA, its reads cannot be used"<<endl;
        }
        if(missing) cerr<<"Warning: "<<missing<<" contig(s) of the BED file are absent from the BAM header(s)"<<endl;
        // what is left once clipped to the contigs of the BAM files
        bedBp=0;
        for(map<string,IntervalList>::const_iterator it=P.bed.begin();it!=P.bed.end();++it)
            if(P.contigId.count(it->first))
                for(size_t k=0;k<it->second.size();k++) bedBp+=it->second[k].second-it->second[k].first;
    }
    bool checkSorted=(opt.mask || opt.maxDepth>0);
    if(inputs.size()>1 && !sameDict)
        cerr<<"Warning: the BAM files do not list the same contigs in the same order; they are read one after the other and the variation mask is built for each file separately"<<endl;

    // Main loop
    if(sameDict){
        for(size_t f=0;f<inputs.size();f++) nextRecord(*inputs[f],checkSorted);
        while(true){
            int best=-1;
            for(size_t f=0;f<inputs.size();f++){
                if(!inputs[f]->has) continue;
                if(best<0 || sortKey(*inputs[f])<sortKey(*inputs[best])) best=(int)f;
            }
            if(best<0) break;
            Input & in=*inputs[best];
            int gid=(in.al.RefID>=0 && in.al.RefID<(int)in.gidOf.size()) ? in.gidOf[in.al.RefID] : -1;
            P.process(in.al,gid);
            nextRecord(in,checkSorted);
        }
        P.flushAll();
    }else{
        for(size_t f=0;f<inputs.size();f++){
            Input & in=*inputs[f];
            while(nextRecord(in,checkSorted)){
                int gid=(in.al.RefID>=0 && in.al.RefID<(int)in.gidOf.size()) ? in.gidOf[in.al.RefID] : -1;
                P.process(in.al,gid);
            }
            P.flushAll();
            P.curGid=-1;
        }
    }
    for(size_t f=0;f<inputs.size();f++){ inputs[f]->reader.Close(); delete inputs[f]; }

    /////////////////////////////////////////////////////////////////////////
    // Profiles and summary
    /////////////////////////////////////////////////////////////////////////

    const Counters & C=P.cnt;
    vector<string> warnings;
    cerr<<"seqProf summary"<<endl;
    cerr<<"  input files:                 "<<opt.bamFiles.size()<<endl;
    cerr<<"  trusted regions:             "<<bedLines<<" BED lines, "<<bedBp<<" bp after merging and clipping to the contigs"<<endl;
    cerr<<"  records read:                "<<C.records<<endl;
    cerr<<"  reads passing the filters:   "<<C.accepted<<endl;
    cerr<<"  reads skipped:"<<endl;
    for(int k=0;k<SK_NREASONS;k++)
        if(C.skipped[k]) cerr<<"    "<<left<<setw(48)<<SKIPNAME[k]<<right<<C.skipped[k]<<endl;
    if(C.mapq255) cerr<<"  reads with MAPQ 255 (unavailable), kept: "<<C.mapq255<<endl;
    cerr<<"  reads with hard clips (kept, clipped cycles not counted): "<<C.hardClippedReads<<endl;
    cerr<<"  reads with soft clips: "<<C.softClippedReads<<", soft-clipped bases (never counted as errors): "<<C.softClippedBases<<endl;
    cerr<<"  aligned bases in trusted regions:      "<<C.trustedAligned<<endl;
    if(opt.mask)
        cerr<<"    at masked sites (likely variants):   "<<C.maskedBases<<" ("<<C.sitesMasked<<" of "<<C.sitesSeen<<" covered trusted sites masked)"<<endl;
    if(opt.maxDepth>0)
        cerr<<"    at sites deeper than --max-depth:    "<<C.depthCappedBases<<" ("<<C.sitesDepthCapped<<" sites)"<<endl;
    if(C.refNBases)
        cerr<<"    on N/ambiguous reference bases:      "<<C.refNBases<<endl;
    if(P.refLoads>P.loadedOnce.size() || P.refCacheHits>0){
        cerr<<"  reference contigs read from the FASTA: "<<P.refLoads<<" times for "<<P.loadedOnce.size()<<" contig(s), "
            <<P.refCacheHits<<" more time(s) from memory (unsorted input)"<<endl;
        if(P.refLoads>P.loadedOnce.size()+100)
            warnings.push_back("the input is not sorted by coordinate and the reference had to be read "+stringify(P.refLoads)+
                               " times, as its contigs did not fit in the 1 GB kept in memory; sorting the BAM (samtools sort) makes this much faster");
    }
    if(C.sitesSeen>0 && (double)C.sitesMasked>0.01*(double)C.sitesSeen)
        warnings.push_back("more than 1% of the covered trusted sites were masked as likely variants: are the regions really monomorphic in this sample (heterozygous sites, paralogs, contamination)?");
    if(C.accepted>0 && (double)C.skipped[SK_MISMATCH]>0.01*(double)(C.accepted+C.skipped[SK_MISMATCH]))
        warnings.push_back("more than 1% of the reads were dropped for too many mismatches (--max-mm): misplaced reads, divergent reference, or very noisy data");

    // The profile length of each read of the pair, chosen before anything is
    // written, so that an error here leaves no partial output behind
    int profLen[2]={0,0};
    for(int m=0;m<2;m++){
        const MateStats & ms=P.mates[m];
        string rn=(m==0) ? "R1" : "R2";
        if(ms.totalReads()==0) continue;
        // the most common read length, or --len; among equally common
        // lengths, one whose statistics were kept, then the longest
        int L=opt.forcedLen;
        if(L==0){
            uint64_t best=0;
            bool bestKept=false;
            for(map<int,uint64_t>::const_iterator it=ms.nByLen.begin();it!=ms.nByLen.end();++it){
                bool kept=ms.byLen.count(it->first)>0;
                if(it->second>best || (it->second==best && (kept || !bestKept))){ best=it->second; bestKept=kept; L=it->first; }
            }
        }
        if(!ms.nByLen.count(L)){
            if(m==0){ cerr<<"Error: no "<<rn<<" read of length "<<L<<" (--len); nothing was written"<<endl; return 1; }
        }else if(!ms.byLen.count(L)){
            // only possible without --len, with very many distinct lengths
            cerr<<"Error: "<<rn<<": the most common read length, "<<L<<"bp, first appeared after the statistics of "
                <<ms.byLen.size()<<" other lengths had filled the memory set aside for them; nothing was written, run seqProf again with --len "<<L<<endl;
            return 1;
        }
        profLen[m]=L;
    }

    int written=0;
    ostringstream artFlags;
    string statsFile=opt.outPrefix+".stats.tsv";
    ofstream stats(statsFile.c_str());
    if(!stats.good()){ cerr<<"Error: cannot write to "<<statsFile<<endl; return 1; }
    stats<<"#CYCLE\tread\tcycle\treads\tmean_quality\tbases_compared\tmismatches\terror_rate";
    for(int rb=0;rb<4;rb++) for(int b=0;b<4;b++) if(rb!=b) stats<<'\t'<<CODE2BASE[rb]<<'>'<<CODE2BASE[b];
    stats<<"\tN_calls\tins_events\tins_bases\tdel_events\tdel_bases\n";
    stats<<"#QUAL\tread\treported_quality\tbases_compared\tmismatches\tempirical_quality\n";
    // The INDEL section and the error model are written once both reads are done.
    ostringstream indelRows, model, modelLens;
    bool modelCapped=false;

    for(int m=0;m<2;m++){
        MateStats & ms=P.mates[m];
        string rn=(m==0) ? "R1" : "R2";
        uint64_t total=ms.totalReads();
        if(total==0){
            if(m==1) cerr<<"\nR2: no second reads, so no R2 profile (single-end data)"<<endl;
            else { cerr<<"\nR1: no first or single-end read passed the filters"<<endl; }
            continue;
        }
        int L=(profLen[m]>0) ? profLen[m] : opt.forcedLen;
        map<int,LenStats*>::const_iterator itL=ms.byLen.find(L);
        cerr<<"\n"<<rn<<": "<<total<<" reads passed the filters, "<<ms.nByLen.size()<<" distinct length(s)"<<endl;
        {
            int nlen=0;
            uint64_t un=ms.untrackedReads(&nlen);
            if(un) cerr<<"  "<<un<<" read(s) of "<<nlen<<" length(s) counted only: the statistics of "<<ms.byLen.size()
                       <<" length(s) filled the memory set aside for them"<<endl;
        }
        if(!ms.nByLen.count(L)){ // R2 only, R1 was an error above
            warnings.push_back(rn+": no read of length "+stringify(L)+" (--len), so no R2 profile");
            continue;
        }
        const LenStats * ls=itL->second;
        uint64_t shorter=0, longer=0;
        for(map<int,uint64_t>::const_iterator it=ms.nByLen.begin();it!=ms.nByLen.end();++it){
            if(it->first<L) shorter+=it->second;
            if(it->first>L) longer+=it->second;
        }
        cerr<<"  profile length: "<<L<<(opt.forcedLen ? " (--len)" : " (most common)")<<"; reads used: "<<ls->reads
            <<"; dropped: "<<shorter<<" shorter, "<<longer<<" longer"<<endl;
        if(shorter+longer>ls->reads)
            warnings.push_back(rn+": most reads do not have the profile length (trimmed reads?); the profile describes only the "+stringify(ls->reads)+" reads of length "+stringify(L));
        if(ls->reads<10000)
            warnings.push_back(rn+": only "+stringify(ls->reads)+" reads of the profile length; the per-cycle quality distributions will be noisy (aim for 100,000 or more)");

        vector<int> rmap;
        if(opt.recal){
            int changedQ=0;
            rmap=recalibrationMap(ls,L,changedQ);
            uint64_t changedCells=0;
            for(int c=0;c<L;c++) for(int q=0;q<NQ;q++)
                if(rmap[(size_t)c*NQ+q]!=q && ls->qBases[(size_t)c*NQ+q]>0) changedCells++;
            cerr<<"  --recal: "<<changedQ<<" reported quality value(s) recalibrated over all cycles; "
                <<changedCells<<" (cycle, quality) cell(s) with data written with a different quality"<<endl;
        }
        string pf=opt.outPrefix+rn+".txt";
        int fallbacks=0, emptyCycles=0;
        uint64_t merged=0, cappedQ=0;
        if(!writeProfile(pf,ls,L,opt.recal ? &rmap : 0,opt.noNcalls,fallbacks,emptyCycles,merged,cappedQ)) return 1;
        if(merged)
            cerr<<"  "<<merged<<" profile entr"<<(merged==1 ? "y" : "ies")<<" (counted over all rows) rarer than ART's resolution (1e-6 of a row) merged into the quality below"<<endl;
        if(cappedQ)
            warnings.push_back(rn+": "+stringify(cappedQ)+" base(s) with a quality above "+stringify(ART_MAXQ)+" were written as "+stringify(ART_MAXQ)+", the highest quality art_illumina can handle");
        if(emptyCycles)
            warnings.push_back(rn+": "+stringify(emptyCycles)+" cycle(s) had no quality data and were given the distribution of the nearest cycle with data");
        written++;
        cerr<<"  profile written to "<<pf<<(opt.recal ? (opt.noNcalls ? " (recalibrated qualities, N calls left out)" : " (recalibrated qualities)") : (opt.noNcalls ? " (N calls left out)" : ""))<<endl;
        if(fallbacks)
            warnings.push_back(rn+": "+stringify(fallbacks)+" (cycle, base) rows of the A/T/G/C profiles had no data and were given the all-base distribution of their cycle");

        // Totals
        double bases=0, mism=0, insB=0, delB=0, insE=0, delE=0, ncalls=0;
        double sub[4][4]; double refTot[4];
        for(int a=0;a<4;a++){ refTot[a]=0; for(int b=0;b<4;b++) sub[a][b]=0; }
        double sumQ=0, nQ=0;
        for(int c=0;c<L;c++){
            bases+=ls->bases[c]; insB+=ls->insB[c]; delB+=ls->delB[c];
            insE+=ls->insEv[c]; delE+=ls->delEv[c]; ncalls+=ls->ncalls[c];
            for(int a=0;a<4;a++) for(int b=0;b<4;b++){
                double v=ls->sub[(size_t)c*16+a*4+b];
                sub[a][b]+=v; refTot[a]+=v;
                if(a!=b) mism+=v;
            }
            for(int b=0;b<5;b++) for(int q=0;q<NQ;q++){
                double v=ls->qcount[((size_t)c*5+b)*NQ+q];
                sumQ+=v*q; nQ+=v;
            }
        }
        // The error model: the same counts, summed over cycles
        {
            uint64_t nb[4]={0,0,0,0}, ns[4][4];
            for(int a=0;a<4;a++) for(int b=0;b<4;b++) ns[a][b]=0;
            for(int c=0;c<L;c++) for(int a=0;a<4;a++) for(int b=0;b<4;b++){
                uint64_t v=ls->sub[(size_t)c*16+a*4+b];
                nb[a]+=v; ns[a][b]+=v;
            }
            model<<"length\t"<<rn<<'\t'<<L<<'\n';
            model<<"bases\t"<<rn;
            for(int a=0;a<4;a++) model<<'\t'<<nb[a];
            model<<"\nsubst\t"<<rn;
            for(int a=0;a<4;a++) for(int b=0;b<4;b++) if(a!=b) model<<'\t'<<ns[a][b];
            model<<'\n';
            for(int t=0;t<2;t++){
                const map<int,uint64_t> & h=(t==0) ? ls->insLen : ls->delLen;
                const char * type=(t==0) ? "ins" : "del";
                model<<type<<'\t'<<rn;
                for(map<int,uint64_t>::const_iterator it=h.begin();it!=h.end();++it){
                    if(it->second==0) continue;
                    model<<'\t'<<it->first<<'\t'<<it->second;
                    indelRows<<"INDEL\t"<<rn<<'\t'<<type<<'\t'<<it->first<<'\t'<<it->second<<'\n';
                }
                model<<'\n';
            }
            modelLens<<(modelLens.str().empty() ? "" : ", ")<<rn<<" "<<L<<" bp";
            if(ls->indelLenCapped){
                modelCapped=true;
                warnings.push_back(rn+": "+stringify(ls->indelLenCapped)+" indel(s) longer than "+stringify(INDEL_LEN_CAP)+" bp were counted as "+stringify(INDEL_LEN_CAP)+" bp in the indel length histograms (error model and #INDEL statistics)");
            }
            if(nb[0]+nb[1]+nb[2]+nb[3]==0)
                warnings.push_back(rn+": the error model has no counts (no base compared): seqSim --errmodel would draw uniform substitutions and no indels for these reads");
        }

        cerr<<"  mean quality: "<<fixed<<setprecision(2)<<(nQ>0 ? sumQ/nQ : 0.0)<<resetiosflags(ios::fixed)<<setprecision(6)<<endl;
        cerr<<"  trusted bases compared: "<<(uint64_t)bases<<", N calls: "<<(uint64_t)ncalls;
        if(opt.noDamage) cerr<<", C>T/G>A left out (--no-damage): "<<ls->damageExcluded;
        cerr<<endl;
        double expected=0; // errors the qualities predict
        for(int c=0;c<L;c++) for(int q=0;q<NQ;q++) expected+=ls->qBases[(size_t)c*NQ+q]*pow(10.0,-q/10.0);
        if(bases>0){
            cerr<<"  substitution rate: "<<fmtRate(mism,bases)<<" (the qualities predict "<<fmtRate(expected,bases)<<")"
                <<(opt.noDamage ? ", C>T and G>A not counted" : "")<<endl;
            cerr<<"  by type (per reference base):";
            int k=0;
            for(int a=0;a<4;a++) for(int b=0;b<4;b++){
                if(a==b) continue;
                cerr<<(k%6==0 ? "\n    " : "  ")<<CODE2BASE[a]<<">"<<CODE2BASE[b]<<" "<<fmtRate(sub[a][b],refTot[a]);
                k++;
            }
            cerr<<endl;
            cerr<<"  insertions: "<<fmtRate(insB,bases)<<" per base ("<<(uint64_t)insE<<" events, "<<(uint64_t)insB<<" bases)"
                <<"; deletions: "<<fmtRate(delB,bases)<<" per base ("<<(uint64_t)delE<<" events, "<<(uint64_t)delB<<" bases)"<<endl;
            cerr<<"  insertion events: "<<(uint64_t)insE<<", mean length "<<fmtMean(insB,insE)
                <<"; deletion events: "<<(uint64_t)delE<<", mean length "<<fmtMean(delB,delE)<<endl;
            if(mism/bases>0.05)
                warnings.push_back(rn+": the substitution rate ("+fmtPct(mism,bases)+") is suspiciously high for Illumina data: check the trusted regions, the reference and the mapping");
            if(expected>0 && (mism/expected>1.5 || mism/expected<0.67))
                warnings.push_back(rn+": the qualities predict "+fmtRate(expected,bases)+" substitutions per base but "+fmtRate(mism,bases)+" were observed; ART draws substitutions from the qualities, consider --recal");
            double artIns=artRateFor(insB/bases,L), artDel=artRateFor(delB/bases,L);
            cerr<<"  art_illumina rates that reproduce them for "<<L<<" bp reads: "<<(m==0 ? "-ir " : "-ir2 ")<<fmtRate(artIns,1)
                <<" "<<(m==0 ? "-dr " : "-dr2 ")<<fmtRate(artDel,1)<<endl;
            if(m==0) artFlags<<" -ir "<<fmtRate(artIns,1)<<" -dr "<<fmtRate(artDel,1);
            else     artFlags<<" -ir2 "<<fmtRate(artIns,1)<<" -dr2 "<<fmtRate(artDel,1);

            // Damage-like pattern: C>T at the first cycles, G>A at the last
            // ones, well above both the middle of the read and the reverse
            // transition at the same cycles (T>C, A>G): the first cycles of a
            // read can be noisy, but sequencing errors are not that asymmetric.
            int w=min(3,L/4); if(w<1) w=1;
            double ct5=0, c5=0, tc5=0, t5=0, ctM=0, cM=0;
            double ga3=0, g3=0, ag3=0, a3=0, gaM=0, gM=0;
            for(int c=0;c<L;c++){
                double nA=0, nC=0, nG=0, nT=0;
                for(int b=0;b<4;b++){
                    nA+=ls->sub[(size_t)c*16+0*4+b]; nC+=ls->sub[(size_t)c*16+1*4+b];
                    nG+=ls->sub[(size_t)c*16+2*4+b]; nT+=ls->sub[(size_t)c*16+3*4+b];
                }
                double ct=ls->sub[(size_t)c*16+1*4+3], tc=ls->sub[(size_t)c*16+3*4+1];
                double ga=ls->sub[(size_t)c*16+2*4+0], ag=ls->sub[(size_t)c*16+0*4+2];
                if(c<w){ ct5+=ct; c5+=nC; tc5+=tc; t5+=nT; }
                else if(c>=L-w){ ga3+=ga; g3+=nG; ag3+=ag; a3+=nA; }
                if(c>=L/4 && c<L-L/4){ ctM+=ct; cM+=nC; gaM+=ga; gM+=nG; }
            }
            if(!opt.noDamage && c5>1000 && cM>1000 && t5>1000){
                double r5=ct5/c5, rM=ctM/cM, rT=tc5/t5;
                if(r5>0.005 && r5>3*rM && r5>3*rT)
                    warnings.push_back(rn+": C>T at the first "+stringify(w)+" cycles ("+fmtPct(ct5,c5)+") is well above the middle of the read ("+fmtPct(ctM,cM)+") and above T>C at the same cycles ("+fmtPct(tc5,t5)+"): this looks like ancient DNA damage, which the profile would absorb; consider --no-damage or a modern control (PhiX)");
            }
            if(!opt.noDamage && g3>1000 && gM>1000 && a3>1000){
                double r3=ga3/g3, rM=gaM/gM, rA=ag3/a3;
                if(r3>0.005 && r3>3*rM && r3>3*rA)
                    warnings.push_back(rn+": G>A at the last "+stringify(w)+" cycles ("+fmtPct(ga3,g3)+") is well above the middle of the read ("+fmtPct(gaM,gM)+") and above A>G at the same cycles ("+fmtPct(ag3,a3)+"): this looks like ancient DNA damage; consider --no-damage");
            }
        }else{
            warnings.push_back(rn+": no base in a trusted region could be compared to the reference: no error statistics");
        }

        // Per-cycle summary, in windows for long reads
        int step=(L<=50) ? 1 : (L<=160 ? 10 : 25);
        cerr<<"  per cycle (1-based):   cycles    meanQ   subst.rate"<<endl;
        for(int c0=0;c0<L;c0+=step){
            int c1=min(L,c0+step);
            double sq=0, nq=0, bb=0, mm=0;
            for(int c=c0;c<c1;c++){
                for(int b=0;b<5;b++) for(int q=0;q<NQ;q++){ double v=ls->qcount[((size_t)c*5+b)*NQ+q]; sq+=v*q; nq+=v; }
                for(int a=0;a<4;a++) for(int b=0;b<4;b++){ double v=ls->sub[(size_t)c*16+a*4+b]; bb+=v; if(a!=b) mm+=v; }
            }
            ostringstream range; range<<(c0+1); if(c1-c0>1) range<<"-"<<c1;
            cerr<<"                       "<<setw(7)<<range.str()<<"   "<<fixed<<setprecision(2)<<setw(6)<<(nq>0 ? sq/nq : 0.0)
                <<resetiosflags(ios::fixed)<<setprecision(6)<<"   "<<fmtRate(mm,bb)<<endl;
        }

        // Calibration of the reported qualities
        cerr<<"  reported quality -> empirical quality (bases compared, >= 10,000 bases):"<<endl;
        int shown=0;
        for(int q=0;q<NQ;q++){
            double n=0, mm=0;
            for(int c=0;c<L;c++){ n+=ls->qBases[(size_t)c*NQ+q]; mm+=ls->qMism[(size_t)c*NQ+q]; }
            if(n>0){
                stats<<"QUAL\t"<<rn<<'\t'<<q<<'\t'<<(uint64_t)n<<'\t'<<(uint64_t)mm<<'\t'
                     <<fixed<<setprecision(2)<<phred((mm+0.5)/(n+1.0))<<resetiosflags(ios::fixed)<<setprecision(6)<<'\n';
            }
            if(n<10000) continue;
            cerr<<(shown%4==0 ? "    " : "   ")<<"Q"<<setw(2)<<q<<" -> "<<fixed<<setprecision(1)<<setw(4)<<phred((mm+0.5)/(n+1.0))
                <<resetiosflags(ios::fixed)<<setprecision(6)<<" ("<<(uint64_t)n<<")";
            shown++;
            if(shown%4==0) cerr<<endl;
        }
        if(shown%4!=0) cerr<<endl;
        if(shown==0) cerr<<"    (not enough data)"<<endl;

        for(int c=0;c<L;c++){
            double sq=0, nq=0, mm=0;
            for(int b=0;b<5;b++) for(int q=0;q<NQ;q++){ double v=ls->qcount[((size_t)c*5+b)*NQ+q]; sq+=v*q; nq+=v; }
            for(int a=0;a<4;a++) for(int b=0;b<4;b++) if(a!=b) mm+=ls->sub[(size_t)c*16+a*4+b];
            stats<<"CYCLE\t"<<rn<<'\t'<<(c+1)<<'\t'<<ls->reads<<'\t'<<fixed<<setprecision(4)<<(nq>0 ? sq/nq : 0.0)
                 <<resetiosflags(ios::fixed)<<setprecision(6)<<'\t'<<ls->bases[c]<<'\t'<<(uint64_t)mm<<'\t'<<fmtRate(mm,ls->bases[c]);
            for(int a=0;a<4;a++) for(int b=0;b<4;b++) if(a!=b) stats<<'\t'<<ls->sub[(size_t)c*16+a*4+b];
            stats<<'\t'<<ls->ncalls[c]<<'\t'<<ls->insEv[c]<<'\t'<<ls->insB[c]<<'\t'<<ls->delEv[c]<<'\t'<<ls->delB[c]<<'\n';
        }
    }
    stats<<"#INDEL\tread\ttype\tlength\tevents\n"<<indelRows.str();
    stats.close();
    if(stats.fail()){ cerr<<"Error: cannot write to "<<statsFile<<endl; return 1; }
    cerr<<"\nstatistics written to "<<statsFile<<endl;

    if(written>0){
        string mf=opt.outPrefix+"errmodel.txt";
        ofstream mo(mf.c_str());
        if(!mo.good()){ cerr<<"Error: cannot write to "<<mf<<endl; return 1; }
        mo<<"#seqSim error model 1\n"
          <<"#written by seqProf from the reads of the profile length ("<<modelLens.str()<<")\n"
          <<"#command line: "<<cmdLine<<"\n"
          <<"#counts summed over cycles, in sequencing orientation (reverse-strand reads complemented)\n"
          <<"#bases: trusted reference bases compared (base calls other than N) for reference A C G T\n"
          <<"#subst: mismatches reference>read A>C A>G A>T C>A C>G C>T G>A G>C G>T T>A T>C T>G\n"
          <<"#ins/del: event length, number of events (only lengths seen)\n";
        if(opt.noDamage)
          mo<<"#--no-damage: C>T and G>A left out (not in subst, their bases not in bases)\n";
        if(modelCapped)
          mo<<"#indels longer than "<<INDEL_LEN_CAP<<" bp counted as "<<INDEL_LEN_CAP<<" bp\n";
        mo<<model.str();
        mo.close();
        if(mo.fail()){ cerr<<"Error: cannot write to "<<mf<<endl; return 1; }
        cerr<<"error model written to "<<mf<<endl;
    }

    if(written>0){
        cerr<<"\nTo simulate with this profile (ART's substitutions come from the qualities; its"<<endl
            <<"indels are uniform along the read at the per-base rates below):"<<endl;
        cerr<<"  art_illumina -1 "<<opt.outPrefix<<"R1.txt";
        if(P.mates[1].totalReads()>0) cerr<<" -2 "<<opt.outPrefix<<"R2.txt";
        cerr<<artFlags.str()<<" -l [read length] ..."<<endl;
    }
    if(!warnings.empty()){
        cerr<<"\nWarnings:"<<endl;
        for(size_t k=0;k<warnings.size();k++) cerr<<"  - "<<warnings[k]<<endl;
    }
    if(written==0){
        cerr<<"Error: no profile written, no read passed the filters"<<endl;
        return 1;
    }
    return 0;
}
