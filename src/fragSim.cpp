/*
 * fragSim
 * Date: Jun-02-2016 
 * Author : Gabriel Renaud gabriel.reno [at sign here ] gmail.com
 *
 */

#include <iostream>
#include <fstream>
#include <gzstream.h>
#include <inttypes.h>
#include <stdio.h>
#include <numeric>

#include <random>
#include <cstring>
#include <algorithm>
#include <unordered_map>

#include <sys/mman.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>

#include <api/SamHeader.h>
#include <api/BamMultiReader.h>
#include <api/BamReader.h>
#include <api/BamWriter.h>
#include <api/BamAux.h>
#include "PutProgramInHeader.h"

#include "libgab.h"
#include "FastQParser.h"

//#define DEBUG


using namespace std;
using namespace BamTools;

const uint32_t flagSingleReads =  4; // 00000100


typedef struct{
    double s[4];
} subrates;

typedef struct{
    int    l;    //fragment length
    double cProb;//cumulative probability 
} freqFragLength;


typedef struct{
    string name;
    uint64_t startIndexChr;
    uint64_t endIndexChr;
    uint64_t length;
} chrinfo;


/* it is the structure created by samtools faidx */
typedef struct faidx1_t{
    int32_t line_len, line_blen;
    int64_t len;
    uint64_t offset;
}faidx1_t,*FaidxPtr;

inline double maxSubrates(const subrates & sub){     
    double maxsub = sub.s[0];
    if(sub.s[1]>maxsub) 
	maxsub = sub.s[1];
    if(sub.s[2]>maxsub) 
	maxsub = sub.s[2];
    if(sub.s[3]>maxsub) 
	maxsub = sub.s[3];
    return maxsub;
}


//The srand function should have been called in the main
uint64_t  randGenomicCoord(const uint64_t & genomeLength){     

    while(true){
	uint64_t toReturn = 
	    (((uint64_t) rand() <<  0) & 0x000000000000FFFFull) | 
	    (((uint64_t) rand() << 16) & 0x00000000FFFF0000ull) | 
	    (((uint64_t) rand() << 32) & 0x0000FFFF00000000ull) |
	    (((uint64_t) rand() << 48) & 0xFFFF000000000000ull);
	//cout<<toReturn<<endl;
	//should work if genome size is less than 2^64, 
	//creates a slight but negligeable bias towards the begininning of the genome
	return toReturn%genomeLength;
    }
}


template <typename T>
T pdfNorm(T x, T m, T s){
    static const T inv_sqrt_2pi = 0.3989422804014327;
    T a = (x - m) / s;

    return inv_sqrt_2pi / s * exp(-T(0.5) * a * a);
}

double meanNorm(const vector<double> & v){
    double sumVector  = accumulate(v.begin(), v.end(), 0.0);
    return (sumVector / double(v.size()));
}


double stdevNorm(const vector<double> & v,const double meanV){
    vector<double> dTemp(v.size());
    transform(v.begin(), v.end(), dTemp.begin(),bind2nd(minus<double>(), meanV));
    double sumSq = inner_product(dTemp.begin(), dTemp.end(), dTemp.begin(), 0.0);
    return (sqrt(sumSq / v.size()));

}

inline int selectFragmentLength(const bool fileSizeFragB,
				const bool fileSizeFragBFreq,
				const bool specifiedLength,
				const bool specifiedScale,
				const vector<int> & sizeFragList,
				const vector<freqFragLength> & fragLengthFreq,
				const int & sizeFragments,
				default_random_engine & generator,
				lognormal_distribution<double> & distribution,
				bool seedSpecified,
				bool fragLengthFreqSorted){
    int length=0;
    //From file
    if(fileSizeFragB          ){ 
	int randIndex = randomInt(0,int(sizeFragList.size())-1,!seedSpecified);
	length=sizeFragList[ randIndex ]; 	

    }
    else
	//from frequency
	if(fileSizeFragBFreq      ){ 
		
	    double p          =  randomProb(!seedSpecified);
	    double cProbLower =  0.0;
	    bool foundL        =  false;
	    unsigned int indexFoundL=-1;
	    if(fragLengthFreqSorted){
		//cProbLower stays at 0.0<=p until the loop below stops, so it
		//finds the first i with p<=cProb[i]: with sorted cumulative
		//probabilities (and no NaN), a binary search gives the same i
		size_t lo=0;
		size_t hi=fragLengthFreq.size();
		while(lo<hi){
		    size_t mid = lo + (hi-lo)/2;
		    if(fragLengthFreq[mid].cProb < p)
			lo = mid+1;
		    else
			hi = mid;
		}
		if(lo<fragLengthFreq.size()){
		    indexFoundL = (unsigned int)lo;
		    foundL      = true;
		}
	    }else{
		for(unsigned int i=0;i<fragLengthFreq.size();i++){
		    if(cProbLower <=  p 
		       &&
		       p          <=  fragLengthFreq[i].cProb){						
			indexFoundL = i;
			foundL       = true;
			cProbLower  = fragLengthFreq[i].cProb;
			break;
		    }
		}
	    }

	    if(foundL){
		length=fragLengthFreq[ indexFoundL ].l; 	
	    }else{
		length=fragLengthFreq[ randomInt(0, int(fragLengthFreq.size())-1 , !seedSpecified) ].l; 	
	    }
	}	
	else
	    //fixed length
	    if(specifiedLength    ){ length=sizeFragments;                                      	}
	    else
		//scale and loc
		if(specifiedScale ){ length=int(distribution(generator));                              	}

    return length;
}

/**
 * wrapper for a mmap, a fileid and some faidx indexes
 */
class IndexedGenome{
private:
    /* used to get the size of the file */
    struct stat buf;
    /* genome fasta file file descriptor */
    int fd;
    /* the mmap (memory mapped) pointer */
    char *mapptr;

    bool uppercase;

    /** reads an fill a string */
    bool readline(gzFile in,string& line){
	if(gzeof(in)) return false;
	line.clear();
	int c=-1;
	while((c=gzgetc(in))!=EOF && c!='\n') 
	    line+=(char)c;
	return true;
    }
    
public:
    /* maps a chromosome to the samtools faidx index */
    map<string,faidx1_t> name2index;

    /** constructor 
     * @param fasta: the path to the genomic fasta file indexed with samtools faidx
     */
    IndexedGenome(const char* fasta,const char* fastai,bool _uppercase):fd(-1),mapptr(NULL),uppercase(_uppercase){
	//string faidx(fasta);
	//faidx+=".fai";
	
	string faidx(fastai);
	
	//cout<<fasta<<endl;
	string line;

	/* open *.fai file */
	//cout<<faidx<<endl;
	ifstream in(faidx.c_str(),ios::in);
	if(!in.is_open()){
	    cerr << "Cannot open faidx: " << faidx << endl;
	    exit(EXIT_FAILURE);
	}

	/* read indexes in fai file */
	while(getline(in,line,'\n')){
	    if(line.empty()) 
		continue;
	    const char* p=line.c_str();
	    char* tab=(char*)strchr(p,'\t');
	    if(tab==NULL) 
		continue;
	    string chrom(p,tab-p);
	    ++tab;
	    faidx1_t index;

	    vector<string> tokens=allTokens(line,'\t');
	    if(tokens.size()!=5){
		cerr<<"Parse error in "<<line<<endl;
		exit(EXIT_FAILURE);
	    }

	    // tokens[0] name
	    index.len       = destringify<int64_t>( tokens[1]);
	    index.offset    = destringify<uint64_t>(tokens[2]);
	    index.line_blen = destringify<int32_t>( tokens[3]);
	    index.line_len  = destringify<int32_t>( tokens[4]);

	    // if(sscanf(tab,"%"PRIu64"\t%"PRId64"\t%d\t%d",&index.len, &index.offset, &index.line_blen,&index.line_len)!=4){
	    // 	cerr << "Cannot read index in "<< line << endl;
	    // 	exit(EXIT_FAILURE);
	    // }
	    /* insert in the map(chrom,faidx) */
	    name2index.insert(make_pair(chrom,index));
	}
	/* close index file */
	in.close();
	
	/* get the whole size of the fasta file */
	if(stat(fasta, &buf)!=0){
	    perror("Cannot stat");
	    exit(EXIT_FAILURE);
	}
	
	/* open the fasta file */
	fd = open(fasta, O_RDONLY);
	if (fd == -1){
	    perror("Error opening file for reading");
	    exit(EXIT_FAILURE);
	}
	/* open a memory mapped file associated to this fasta file descriptor */
	mapptr = (char*)mmap(0, buf.st_size, PROT_READ, MAP_SHARED, fd, 0);
	if (mapptr == MAP_FAILED){
	    close(fd);
	    perror("Error mmapping the file");
	    exit(EXIT_FAILURE);
	}
    } //end Constructor

    /* destructor */
    ~IndexedGenome(){
	/* close memory mapped map */
	if(mapptr!=NULL && munmap(mapptr,buf.st_size) == -1){
	    perror("Error un-mmapping the file");
	}

	/* dispose fasta file descriptor */
	if(fd!=-1) 
	    close(fd);
    }

    /* size of the mapped file, in bytes */
    uint64_t fileSize() const { return uint64_t(buf.st_size); }

    /** Appends to out exactly the characters fetchSeq() would return for the
     *  same arguments, but copies whole line chunks at a time instead of
     *  computing the position of every base with a division. When the
     *  layout is unusual (empty or odd line lengths in the index) or when
     *  the read would go past the end of the file, it calls beforeRiskyRead
     *  (if not NULL) and then runs the original per-base loop, so that the
     *  bytes read, and any crash that reading them could cause, are those of
     *  fetchSeq().
     */
    void appendSeq(const faidx1_t * faidx,int64_t index, int lengthFragment,string & out,
		   const char * toupperTable,void (*beforeRiskyRead)()){
	if(lengthFragment<=0)
	    return;
	const int64_t blen = faidx->line_blen;
	const int64_t llen = faidx->line_len;
	if(blen>0 && llen>=blen && index>=0 && faidx->offset < fileSize()){
	    const int64_t last    = index + int64_t(lengthFragment) - 1;
	    const uint64_t lastPos = faidx->offset + uint64_t(last / blen * llen + last % blen);
	    if(lastPos >= faidx->offset && lastPos < fileSize()){
		//every position read lies within the file and increases with the index
		size_t start = out.size();
		out.resize(start+size_t(lengthFragment));
		char * dst          = &out[start];
		const char * base   = mapptr + faidx->offset;
		int64_t q           = index / blen;
		int64_t r           = index % blen;
		int64_t remaining   = lengthFragment;
		while(remaining>0){
		    const char * src = base + q*llen + r;
		    int64_t n = blen - r;
		    if(n>remaining)
			n=remaining;
		    if(uppercase){
			for(int64_t k=0;k<n;k++)
			    dst[k] = toupperTable[ (unsigned char)src[k] ];
		    }else{
			memcpy(dst,src,size_t(n));
		    }
		    dst       += n;
		    remaining -= n;
		    q++;
		    r = 0;
		}
		return;
	    }
	}
	if(beforeRiskyRead != NULL)
	    beforeRiskyRead();
	faidx1_t faidxCopy = *faidx;
	out += fetchSeq(&faidxCopy,index,lengthFragment);
    }
    
    string fetchSeq(const FaidxPtr faidx,int64_t index, int lengthFragment){
	//cerr<<"fetchSeq "<< uppercase<<endl;
	int64_t index2=index;
	string strToPrint="";
	    
	if(uppercase){
	    for(int j=0;j<lengthFragment;j++){ //for each char	    
		long pos= faidx->offset +
		    index2 / faidx->line_blen * faidx->line_len +
		    index2 % faidx->line_blen;
		strToPrint+=char(toupper(mapptr[pos]));
		index2++;
	    }
	}else{
	    for(int j=0;j<lengthFragment;j++){ //for each char	    
		long pos= faidx->offset +
		    index2 / faidx->line_blen * faidx->line_len +
		    index2 % faidx->line_blen;
		strToPrint+=char(        mapptr[pos] );
		index2++;
	    }
	}
	       
	return strToPrint;   	
    }

};

bool isResolvedDNAstring(const string & s){
    for(unsigned int i=0;i<s.size();i++){
	if(!isResolvedDNA(s[i]))
	    return false;
    }
    return true;
}

/* Lookup tables filled by calling the libgab/libc functions on every char
 * value, so that a lookup gives by construction the result of the call. */
static char toupperTable[256];        // char(toupper(c))
static bool resolvedTable[256];       // isResolvedDNA(c)
static char complementTable[256];     // complement(c), for A,C,G,T,a,c,g,t only
static bool complementKnown[256];
static bool resolvedImpliesComplement=false; // every char isResolvedDNA() accepts is known to complement()

static void initTables(){
    for(int c=-128;c<128;c++){
	unsigned char u = (unsigned char)(char)c;
	toupperTable[u]    = char(toupper(char(c)));
	resolvedTable[u]   = isResolvedDNA(char(c));
	complementKnown[u] = false;
	complementTable[u] = 0;
    }
    const char * bases="ACGTacgt";
    for(int k=0;k<8;k++){
	unsigned char u = (unsigned char)bases[k];
	complementTable[u] = complement(bases[k]);
	complementKnown[u] = true;
    }
    resolvedImpliesComplement=true;
    for(int u=0;u<256;u++){
	if(resolvedTable[u] && !complementKnown[u])
	    resolvedImpliesComplement=false;
    }
}

inline bool isResolvedDNAstringFast(const string & s){
    const size_t n = s.size();
    const char * p = s.data();
    for(size_t i=0;i<n;i++){
	if(!resolvedTable[(unsigned char)p[i]])
	    return false;
    }
    return true;
}

/* Same as s = reverseComplement(s) from libgab. The strings passed here have
 * been checked with isResolvedDNAstring() (checkedResolved), so they only
 * contain bases that complement() knows, which initTables() verifies; anything
 * else goes to the libgab function, which prints its error and exits as
 * before. */
inline void reverseComplementInPlace(string & s,bool checkedResolved){
    const size_t n = s.size();
    if(!(checkedResolved && resolvedImpliesComplement)){
	for(size_t i=0;i<n;i++){
	    if(!complementKnown[(unsigned char)s[i]]){
		s = reverseComplement(s);
		return;
	    }
	}
    }
    if(n==0)
	return;
    size_t i=0, j=n-1;
    while(i<j){
	char a = complementTable[(unsigned char)s[i]];
	char b = complementTable[(unsigned char)s[j]];
	s[i] = b;
	s[j] = a;
	i++;
	j--;
    }
    if(i==j) //middle base of an odd length string
	s[i] = complementTable[(unsigned char)s[i]];
}

/* Append the decimal representation of v, as stringify() (an ostringstream
 * in the classic locale) writes it. */
inline void appendUint(string & out,uint64_t v){
    char buf[24];
    int p=24;
    do{
	buf[--p] = char('0' + (v%10));
	v/=10;
    }while(v!=0);
    out.append(buf+p,size_t(24-p));
}

inline void appendInt(string & out,int v){
    if(v<0){
	out += '-';
	appendUint(out,uint64_t(0)-uint64_t(int64_t(v)));
    }else{
	appendUint(out,uint64_t(v));
    }
}

//called only if uniqTags is used; the counts only need lookups, so a hash
//map gives the same names as the ordered map that was used before
void checkUniqueness(string * deflineToPrint,
		     unordered_map<string, unsigned int> * fragmentID2Count,
		     const bool tagb ,
		     const string & tag){

    unordered_map<string, unsigned int>::iterator it = fragmentID2Count->find(*deflineToPrint);
    if (  it == fragmentID2Count->end() ) {
	fragmentID2Count->insert( pair<string,unsigned int>( *deflineToPrint, 1) );
	*deflineToPrint+="_1";
    }else{
	*deflineToPrint+="_";
	appendUint(*deflineToPrint,++(it->second));
    }
    
    if(tagb ){ //the tagb and not uniqTags was taken care of earlier
	*deflineToPrint+="_";
	*deflineToPrint+=tag;
    }
    
}

/* Index of the first i with lo[i] <= coord <= hi[i], or -1 if there is none,
 * i.e. what the original linear scan over the chromosomes found. When both
 * lo and hi are non-decreasing (always the case except with unsigned
 * wrap-around on odd inputs), the i with lo[i]<=coord form a prefix [0,a)
 * and the i with hi[i]>=coord a suffix [b,n), so the first match is b if
 * b<a; otherwise the linear scan is used. */
struct ChrLookup{
    vector<uint64_t> lo;
    vector<uint64_t> hi;
    bool monotone;

    void finalize(){
	monotone=true;
	for(size_t i=1;i<lo.size();i++){
	    if(lo[i]<lo[i-1] || hi[i]<hi[i-1]){
		monotone=false;
		break;
	    }
	}
    }

    inline long find(uint64_t coord) const{
	if(monotone){
	    size_t a = size_t(upper_bound(lo.begin(),lo.end(),coord) - lo.begin());
	    size_t b = size_t(lower_bound(hi.begin(),hi.end(),coord) - hi.begin());
	    if(b<a)
		return long(b);
	    return -1;
	}
	for(size_t i=0;i<lo.size();i++){
	    if(lo[i] <= coord && coord <= hi[i])
		return long(i);
	}
	return -1;
    }
};

/* Buffered output of the FASTA records. The original wrote every record with
 * endl, i.e. flushed after each one; flushPendingOutput() brings the streams
 * back to that state and is called before anything is written to stderr
 * (so that the interleaving with stderr is unchanged) and before any read
 * that could crash. */
static string        g_outBuf;
static bool          g_outToStdout = false;
static ogzstream *   g_outGz       = NULL;
static const size_t  g_outBufMax   = 1<<20;

static void flushPendingOutput(){
    if(g_outGz != NULL){
	if(!g_outBuf.empty())
	    g_outGz->write(g_outBuf.data(),streamsize(g_outBuf.size()));
	g_outGz->flush();
    }else if(g_outToStdout){
	if(!g_outBuf.empty())
	    cout.write(g_outBuf.data(),streamsize(g_outBuf.size()));
	cout.flush();
    }
    g_outBuf.clear();
}

inline void drainOutputIfFull(){
    if(g_outBuf.size() >= g_outBufMax){
	if(g_outGz != NULL)
	    g_outGz->write(g_outBuf.data(),streamsize(g_outBuf.size()));
	else
	    cout.write(g_outBuf.data(),streamsize(g_outBuf.size()));
	g_outBuf.clear();
    }
}

int main (int argc, char *argv[]) {

    initTables();

    
    bool specifiedLoc    = false;
    bool specifiedScale  = false;
    bool specifiedLength = false;

    //log normal
    double location           = -1;
    double scale              = -1;
    default_random_engine generator;
    lognormal_distribution<double> distribution;    

    int   sizeFragments       = 20;
    unsigned int   nFragments = 10;
    string compFile           = "";
    bool  compFileSpecified   = false;
    string line;
    int    distFromEnd        = 1;
    double gcBias             = 0;
    bool   gcBiasB            = false;

    bool seedSpecified=false;
    unsigned int seed;
    
    vector<subrates> sub5pPlus;
    vector<subrates> sub5pMinus;
    vector<subrates> sub3pPlus;
    vector<subrates> sub3pMinus;

    string fileSizeFrag;
    bool   fileSizeFragB=false;
    string fileSizeFragFreq;
    bool   fileSizeFragBFreq=false;

    string tmpDir = "/tmp/";
    
    int minimumFragSize=   0;
    int maximumFragSize=1000;
    bool noRev=false;

    string outFastagz       ;
    bool   outFastagzb=false;
    string outBAM           ;
    bool   outBAMb    =false;
    bool   tagb       =false;
    bool   uppercase  =true;
    bool   circ       =false;
    string circName   ="";
    uint64_t circOffset=0;

    
    string   tag              = "";
    bool uniqTags=false;
    bool fastqMode=false;
    int trim5pfastq = 0;

    bool produceUnCompressedBAM=false;
    unordered_map<string, unsigned int> fragmentID2Count;
    
    const string usage=string("\n This program takes a fasta file representing a chromosome and generates\n")+
	" aDNA fragments according to a certain distribution\n\n"+
	" "+string(argv[0])+" [options]  [chromosome fasta] "+"\n\n"+

	
	"\t\t"+"-n\t"+"[number]" +"\t\t\t"+"Generate [number] fragments (default: "+stringify(nFragments)+")"+"\n"+
	"\n"+
	"\t\t"+"--comp\t"+"[file]"+"\t\t\t\t"+"Base composition for the fragments (default none)"+"\n"+
	"\t\t"+"--dist\t"+"[file]"+"\t\t\t\t"+"Distance from ends to consider for base composition (default: "+stringify(distFromEnd)+")"+"\n"+
	"\t\t"+"\t"+""+"\t\t\t\t"+"if this is not specified, the base composition"+"\n"+
	"\t\t"+"\t"+""+"\t\t\t\t"+"will only reflect the chromosome file used"+"\n"+
	"\t\t"+"--norev\t"+""+"\t\t\t\t"+"Do not reverse complement (default: rev. comp half of seqs.)"+"\n"+
	"\t\t"+"--case\t"+""+"\t\t\t\t"+"Do not set the sequence to upper-case (default: uppercase the seqs.)"+"\n"+
	"\t\t"+"--fq\t"+""+"\t\t\t\t"+"The chromosome file is a fastq file. Suitable if you have pre-selected the fragments and\n"+
	"\t\t"+"    \t"+""+"\t\t\t\t"+"just want to trim them according to certain fragment lengths\n"+
	"\t\t"+"    \t"+""+"\t\t\t\t"+"please use either fastq.gz or fq.gz (Default:  "+booleanAsString(fastqMode)+")"+"\n"+
	"\t\t"+"    \t"+""+"\t\t\t\t"+"Please note that this mode will write fastq to STDOUT\n"+
	"\t\t"+"--trim5p\t"+"[length]"+"\t\t\t\t"+"Trim [length] bases from the fragments in fastq mode"+"\n"+
	"\t\t"+"--circ\t"+"[REF NAME]"+"\t\t\t\t"+"Assume [REF NAME] is circular"+"\n"+
	"\t\t"+"--seed\t"+"[int]"+"\t\t\t\t"+"Use [seed] as seed for the random number generator (default random seed each execution)"+"\n"+

	"\n"+
	"\tOutput options\n"+
	"\t\t"+"-b\t"+"[bam out]"   +"\t\t\t"+"Write output as a BAM file (default: fasta in STDOUT)"+"\n"+
	"\t\t"+"-o\t"+"[fasta out]" +"\t\t\t"+"Write output as a zipped fasta (default: fasta in STDOUT)"+"\n"+
	"\t\t"+"-u"                 +"\t\t\t\t\t"+"Produce uncompressed BAM (good for UNIX pipe)"+"\n"+
	"\t\t"+"-tag\t" +"[tag]\t\t\t\t"+"Append this string to deflines or BAM tags (Default:  "+booleanAsString(tagb)+")"+"\n"+
	"\t\t"+"-tmp\t" +"[tmp dir]\t\t\t"+"Use this directory as the temporary dir for zipped files (default:  "+tmpDir+")"+"\n"+
	"\t\t"+"-uniq\t" +"\t\t\t\t"+"Make sure that the fragment names are unique by appending a suffix (default:  "+booleanAsString(uniqTags)+")"+"\n"+
	"\t\t"+"\t" +"\t\t\t\t"+"note: this might not be practical for large datasets"+"\n"+

	"\n"+
	"\tFragment size: \n"+
	"\t\t"+"-m\t"+"[length]" +"\t\t\t"+"Minimum fragments length < (default: "+stringify(minimumFragSize)+")"+"\n"+
	"\t\t"+"-M\t"+"[length]" +"\t\t\t"+"Maximum fragments length > (default: "+stringify(maximumFragSize)+")"+"\n"+
	"\n"+
	"\tFragment size distribution: specify either one of the 4 possible options\n"+
	"\t\t"+"-l\t"+"[length]" +"\t\t\t"+"Generate fragments of fixed length  (default: "+stringify(sizeFragments)+")"+"\n"+
	"\t\t"+"-s\t"+"[file]"   +"\t\t\t\t"+"Open file with size distribution (one fragment length per line)"+"\n"+
	"\t\t"+"-f\t"+"[file]"   +"\t\t\t\t"+"Open file with size frequency in the following format:"+"\n"+
	"\t\t"+"\t"   +""        +"\t\t\t\t\t"+"length[TAB or space]freq or count\tex:"+"\n"+
	"\t\t"+"\t"   +""        +"\t\t\t\t\t"+"40\t0.0525"+"\n"+
	"\t\t"+"\t"   +""        +"\t\t\t\t\t"+"41\t0.0491"+"\n"+
	"\t\t"+"\t"   +""        +"\t\t\t\t\t"+"..."+"\n"+


	"\n\t\tLength options:\n"+                                
	"\t\t\t"+"--loc\t"+"[file]"   +  "\t\t\t"+"Location for lognormal distribution (default none)"+"\n"+
	"\t\t\t"+"--scale\t"+"[file]"   +"\t\t\t"+"Scale for lognormal distribution      (default none)"+"\n"+
	"\n\t\tGC bias options:\n"+
	"\t\t"+"-gc\t"+"[gc bias]" +"\t\t\t"+"Use GC bias factor  (default: "+stringify(gcBias)+")"+"\n"+	
	
	// "\n\tOutput options:\n"+  
	// "\t\t"+"-seq  [fasta file]" +"\t\t"+"Output fasta file (default: stdout)"+"\n"+
	// "\t\t"+"-log  [log file]" +"\t\t"+"Output log  (default: stderr)"+"\n"+
	// "\t\t"+"-name [name]" +"\t\t\t"  +"Name  (default "+nameMT+") "+"\n"+
	// "\t\t"+"-qual [minimum quality]" +"\t\t"  +"Filter bases with quality less than this  (default "+stringify(minQ
	
	"";



    if( (argc== 1) ||
	(argc== 2 && string(argv[1]) == "-h") ||
	(argc== 2 && string(argv[1]) == "-help") ||
	(argc== 2 && string(argv[1]) == "--help") ){
	cout<<usage<<endl;
	return 1;
    }
    
    for(int i=1;i<(argc-1);i++){ //all but the last 3 args
	
	if(string(argv[i]) == "--comp" ){
	    compFile          = string(argv[i+1]);
	    i++; 
	    compFileSpecified = true;
	    // cout<<"cf "<<compFile<<endl;
	    continue;
	}

	if(string(argv[i]) == "-uniq" ){
	    uniqTags = true;
	    continue;
	}

	if(string(argv[i]) == "--trim5p" ){
	    trim5pfastq=destringify<int>(argv[i+1]);
	    i++; 
	    continue;
	}

	if(string(argv[i]) == "--dist" ){
	    distFromEnd=destringify<int>(argv[i+1]);
	    i++; 
	    continue;
	}

	if(string(argv[i]) == "--loc" ){
	    location=destringify<double>(argv[i+1]);
	    i++;
	    specifiedLoc=true;
	    continue;
	}

	if(string(argv[i]) == "--seed" ){
	    seed=destringify<unsigned int>(argv[i+1]);
	    i++;
	    seedSpecified=true;
	    continue;
	}

	if(string(argv[i]) == "--norev" ){
	    noRev=true;
	    continue;
	}

	if(string(argv[i]) == "--scale" ){
	    scale=destringify<double>(argv[i+1]);
	    i++;
	    specifiedScale=true;
	    continue;
	}

	if(string(argv[i]) == "-o" ){
	    outFastagz  = string(argv[i+1]);
	    i++;
	    outFastagzb = true;
	    continue;
	}

	if(string(argv[i]) == "-b" ){
	    outBAM  = string(argv[i+1]);
	    i++;
	    outBAMb = true;
	    continue;
	}

	if(string(argv[i]) == "-u"  ){
	    produceUnCompressedBAM=true;
	    continue;
	}

	if(string(argv[i]) == "--fq"  ){
	    fastqMode=true;
	    continue;
	}

	if(string(argv[i]) == "--case"  ){
	    uppercase=false;
	    continue;
	}

	if(string(argv[i]) == "--circ"  ){
	    circ=true;
	    circName = string(argv[i+1]);
	    i++;
	    continue;
	}


	if(string(argv[i]) == "-m" ){
	    minimumFragSize = destringify<int>(argv[i+1]);
	    i++;
	    continue;
	}

	if(string(argv[i]) == "-M" ){
	    maximumFragSize = destringify<int>(argv[i+1]);
	    i++;
	    continue;
	}
	
	if(string(argv[i]) == "-s" ){
	    fileSizeFrag=      string(argv[i+1]);
	    i++;
	    fileSizeFragB=true;
	    continue;
	}

	if(string(argv[i]) == "-f" ){
	    fileSizeFragFreq=      string(argv[i+1]);
	    i++;
	    fileSizeFragBFreq=true;
	    continue;
	}



	if(string(argv[i]) == "-gc" ){
	    gcBias  = destringify<double>(argv[i+1]);
	    i++;
	    gcBiasB = true;
	    continue;
	}

	if(string(argv[i]) == "-l" ){
	    sizeFragments=destringify<int>(argv[i+1]);
	    i++;
	    specifiedLength = true;
	    continue;
	}

	if(string(argv[i]) == "-n" ){
	    nFragments=destringify<int>(argv[i+1]);
	    i++;
	    continue;
	}

	if(string(argv[i]) == "-tag" ){
	    tagb=true;
	    tag       = string(argv[i+1]);
	    i++;
	    continue;
	}

	if(string(argv[i]) == "-tmp" ){
	    tmpDir    = string(argv[i+1]);
	    i++;
	    continue;
	}

	cerr<<"Error: unknown option "<<string(argv[i])<<endl;
	return 1;
	
    }
    
    //cerr<<"done"<<endl;
    // if(compFileSpecified){
    // 	distFromEnd=0;
    // }
    //cerr<<distFromEnd<<endl;

    if( (trim5pfastq>0) && !fastqMode){
	cerr<<"Error: cannot specify --trim5p in non-fastq mode"<<endl;
	return 1;
    }

    if(specifiedLength){
	if(sizeFragments>maximumFragSize){
	    cerr<<"Error: specified size "<<sizeFragments<<" is longer than the maximum allowed fragment size "<<maximumFragSize<<", use option -M to change this."<<endl;
	    return 1;
	}
    }

    if(specifiedLoc && !specifiedScale){
	cerr<<"Error: cannot specify --loc without --scale"<<endl;
	return 1;
    }

    if(specifiedScale && !specifiedLoc){
	cerr<<"Error: cannot specify --scale without --loc"<<endl;
	return 1;
    }

    if(specifiedScale && specifiedLoc){
	if(specifiedLength){ 
	    cerr<<"Error: cannot specify --scale and --loc with -l"<<endl;
	    return 1;
	}

	if(fileSizeFragB){ 
	    cerr<<"Error: cannot specify --scale and --loc with -s"<<endl;
	    return 1;
	}

	if(fileSizeFragBFreq){ 
	    cerr<<"Error: cannot specify --scale and --loc with -f"<<endl;
	    return 1;
	}

	distribution = lognormal_distribution<double>(location,scale);

    }

    if(outFastagzb && outBAMb){ 
	cerr<<"Error: cannot specify both -o and -b"<<endl;
	return 1;
    }



    if(fileSizeFragB && fileSizeFragBFreq){ 
	cerr<<"Error: cannot specify -s with -f"<<endl;
	return 1;
    }


    if(specifiedLength && fileSizeFragB){ 
	cerr<<"Error: cannot specify -l and -s"<<endl;
	return 1;
    }

    if(specifiedLength && fileSizeFragBFreq){ 
	cerr<<"Error: cannot specify -l and -f"<<endl;
	return 1;
    }


    if(!specifiedScale && !specifiedLength  && !fileSizeFragB && !fileSizeFragBFreq){
	//cerr<<"Error: must specify -l, -s, -f  or either the log-normal parameters for the fragment size."<<endl;
	//return 1;
	//artificially setting specifiedLength to true
	specifiedLength = true;
    }

    //If the user has specified the seed, use it
    if(seedSpecified){
	srand(   seed );
	srand48( seed );
	generator.seed(seed);
    }else{
	//we will call it for random
	timeval time;
	gettimeofday(&time, NULL);
	srand(  long((time.tv_sec * 1000) + (time.tv_usec / 1000)) );
    }
    
    // Use fragment size list
    vector<int> sizeFragList;
    if(fileSizeFragB){ 

	igzstream sizeFragfd;

	sizeFragfd.open(fileSizeFrag.c_str(), ios::in);

	if (sizeFragfd.good()){

	    while ( getline (sizeFragfd,line)){
		vector<string> fields = allTokens( line , '\t');
		if(fields.size() != 1){
		    cerr << "The following line "<<line<<" in file "<<fileSizeFrag<<" does not have 1 field"<<endl;
		    return 1;		    
		}

		int t = destringify<int>( line );
		if(t>=1)
		    sizeFragList.push_back( t );
	    }
	    sizeFragfd.close();

	}else{
	    cerr << "Unable to open size distribution file "<<fileSizeFrag<<endl;
	    return 1;
	}
    }


    // Use fragment size frequencies
    vector<freqFragLength> fragLengthFreq;
    bool fragLengthFreqSorted = false;

    if(fileSizeFragBFreq){ 

	igzstream sizeFragfd;

	sizeFragfd.open(fileSizeFragFreq.c_str(), ios::in);
	double cumulProb=0.0;
	if (sizeFragfd.good()){
	    while ( getline (sizeFragfd,line)){
		if(line.find_first_not_of(" \t\r")==string::npos)
		    continue;
		vector<string> fields = allTokensWhiteSpaces( line );
		if(fields.size() != 2){
		    cerr << "The following line "<<line<<" in file "<<fileSizeFragFreq<<" does not have 2 fields"<<endl;
		    return 1;		    
		}

		double w = destringify<double>( fields[1] );
		if(w<0){
		    cerr << "The following line "<<line<<" in file "<<fileSizeFragFreq<<" has a negative frequency"<<endl;
		    return 1;
		}
		cumulProb    += w;
		freqFragLength toadd;
		toadd.l       = destringify<int>(    fields[0] ); 
		if(toadd.l<1){
		    cerr << "The following line "<<line<<" in file "<<fileSizeFragFreq<<" has an invalid length, expected length then frequency or count"<<endl;
		    return 1;
		}
		toadd.cProb   = cumulProb;
		fragLengthFreq.push_back(toadd);
	    }
	    sizeFragfd.close();

	}else{
	    cerr << "Unable to open size frequency file "<<fileSizeFragFreq<<endl;
	    return 1;
	}

	if(fragLengthFreq.empty() || cumulProb<=0){
	    cerr<<"Problem in file: "<<fileSizeFragFreq<<", no positive frequencies or counts found"<<endl;
	    return 1;
	}

	//second column can be frequencies or integer counts, normalize to sum to 1
	for(size_t k=0;k<fragLengthFreq.size();k++)
	    fragLengthFreq[k].cProb /= cumulProb;
	fragLengthFreq.back().cProb = 1.0;

	fragLengthFreqSorted = true;
	for(size_t k=0;k<fragLengthFreq.size();k++){
	    if(std::isnan(fragLengthFreq[k].cProb) ||
	       (k>0 && fragLengthFreq[k].cProb < fragLengthFreq[k-1].cProb)){
		fragLengthFreqSorted = false;
		break;
	    }
	}
	    
    }

    






    int sub5pPlusi  = -1000;
    int sub5pMinusi = -1000;
    int sub3pPlusi  = -1000;
    int sub3pMinusi = -1000;

    if(compFileSpecified){

	igzstream compFilefd;

	compFilefd.open(compFile.c_str(), ios::in);
	unsigned int aCtotal=0;
	unsigned int cCtotal=0;
	unsigned int gCtotal=0;
	unsigned int tCtotal=0;
	unsigned int bCtotal=0;
	subrates background;

	if (compFilefd.good()){
#ifdef DEBUG    
	    cerr<<"composition"<<endl<<"end\tstrand\tpos\tf(A)\tf(C)\tf(G)\tf(T)"<<endl;
#endif

	    while ( getline (compFilefd,line)){
		//cerr<<line<<endl;

		if(strBeginsWith(line,"#") ||
		   strBeginsWith(line,"Chr") )
		    continue;
		//unsigned int
		

		vector<string> fields = allTokens( line , '\t');
		if(fields.size()>7){
		    int d  = destringify<int>(fields[3]);
		    unsigned int aC = destringify<unsigned int>(fields[4]);
		    unsigned int cC = destringify<unsigned int>(fields[5]);
		    unsigned int gC = destringify<unsigned int>(fields[6]);
		    unsigned int tC = destringify<unsigned int>(fields[7]);
		    unsigned int bC = destringify<unsigned int>(fields[8]);

		    // cerr<<"d "<<d<<endl;

		    //cout<<line<<endl;
		    
		    if(abs(d)<=distFromEnd){

#ifdef DEBUG
			//cerr<<line<<endl;
#endif

			if(fields[1] == "3p" && fields[2] == "+" ){
			    if(sub3pPlusi  == -1000){ sub3pPlusi  = d; }else{
				if(d<sub3pPlusi){
				    cerr<<"Parse error, wrong order of distance to fragment end  for line "<<line<<endl;
				    return 1;
				}				    
			    }

			    subrates toadd;
			    toadd.s[0] = double(aC)/double(bC);
			    toadd.s[1] = double(cC)/double(bC);
			    toadd.s[2] = double(gC)/double(bC);
			    toadd.s[3] = double(tC)/double(bC);
			    sub3pPlus.push_back(toadd);
#ifdef DEBUG    
			    cerr<<"3p\t+\t"<<d<<"\t"<<toadd.s[0]<<"\t"<<toadd.s[1]<<"\t"<<toadd.s[2]<<"\t"<<toadd.s[3]<<endl;
#endif
			}

			if(fields[1] == "3p" && fields[2] == "-" ){
			    
			    if(sub3pMinusi  == -1000){ sub3pMinusi  = d; }else{
				if(d<sub3pMinusi){
				    cerr<<"Parse error, wrong order of distance to fragment end  for line "<<line<<endl;
				    return 1;
				}				    
			    }
			    
			    subrates toadd;
			    toadd.s[0] = double(aC)/double(bC);
			    toadd.s[1] = double(cC)/double(bC);
			    toadd.s[2] = double(gC)/double(bC);
			    toadd.s[3] = double(tC)/double(bC);
			    sub3pMinus.push_back(toadd);
#ifdef DEBUG    
			    cerr<<"3p\t-\t"<<d<<"\t"<<toadd.s[0]<<"\t"<<toadd.s[1]<<"\t"<<toadd.s[2]<<"\t"<<toadd.s[3]<<endl;
#endif

			}

			if(fields[1] == "5p" && fields[2] == "+" ){
			    if(sub5pPlusi  == -1000){ sub5pPlusi  = d; }else{
				if(d<sub5pPlusi){
				    cerr<<"Parse error, wrong order of distance to fragment end  for line "<<line<<endl;
				    return 1;
				}				    
			    }

			    subrates toadd;
			    toadd.s[0] = double(aC)/double(bC);
			    toadd.s[1] = double(cC)/double(bC);
			    toadd.s[2] = double(gC)/double(bC);
			    toadd.s[3] = double(tC)/double(bC);
			    sub5pPlus.push_back(toadd);
#ifdef DEBUG    
			    cerr<<"5p\t+\t"<<d<<"\t"<<toadd.s[0]<<"\t"<<toadd.s[1]<<"\t"<<toadd.s[2]<<"\t"<<toadd.s[3]<<endl;
#endif
			}

			if(fields[1] == "5p" && fields[2] == "-" ){
			    if(sub5pMinusi  == -1000){ sub5pMinusi  = d; }else{
				if(d<sub5pMinusi){
				    cerr<<"Parse error, wrong order of distance to fragment end  for line "<<line<<endl;
				    return 1;
				}				    
			    }
			    
			    subrates toadd;
			    toadd.s[0] = double(aC)/double(bC);
			    toadd.s[1] = double(cC)/double(bC);
			    toadd.s[2] = double(gC)/double(bC);
			    toadd.s[3] = double(tC)/double(bC);
			    sub5pMinus.push_back(toadd);
#ifdef DEBUG    
			    cerr<<"5p\t-\t"<<d<<"\t"<<toadd.s[0]<<"\t"<<toadd.s[1]<<"\t"<<toadd.s[2]<<"\t"<<toadd.s[3]<<endl;
#endif
			}


		    }else{
			//background
			
			aCtotal+=aC;
			cCtotal+=cC;
			gCtotal+=gC;
			tCtotal+=tC;
			bCtotal+=bC;

		    }
		}//if 7 fields
		//chrall+=line;
		

	    }
	    compFilefd.close();

	    background.s[0] = double(aCtotal)/double(bCtotal);
	    background.s[1] = double(cCtotal)/double(bCtotal);
	    background.s[2] = double(gCtotal)/double(bCtotal);
	    background.s[3] = double(tCtotal)/double(bCtotal);

#ifdef DEBUG    
	    cerr<<"all:\t*\t*\t"<<background.s[0]<<"\t"<<background.s[1]<<"\t"<<background.s[2]<<"\t"<<background.s[3]<<endl;
#endif

	    //correction
	    for(int i=0;i<2*distFromEnd;i++){
		double aT;
		double cT;
		double gT;
		double tT;

		aT = sub5pPlus[i].s[0]-background.s[0];
		cT = sub5pPlus[i].s[1]-background.s[1];
		gT = sub5pPlus[i].s[2]-background.s[2];
		tT = sub5pPlus[i].s[3]-background.s[3];
#ifdef DEBUG    
		cerr<<"5p\t+f\t"<<i<<"\t"<<aT<<"\t"<<cT<<"\t"<<gT<<"\t"<<tT<<"\t"<<(aT+cT+gT+tT)<<endl;
#endif

		sub5pPlus[i].s[0] = 0.25+aT;
		sub5pPlus[i].s[1] = 0.25+cT;
		sub5pPlus[i].s[2] = 0.25+gT;
		sub5pPlus[i].s[3] = 0.25+tT;
#ifdef DEBUG    
		cerr<<"5p\t+a\t"<<i<<"\t"<<sub5pPlus[i].s[0]<<"\t"<<sub5pPlus[i].s[1]<<"\t"<<sub5pPlus[i].s[2]<<"\t"<<sub5pPlus[i].s[3]<<"\t"<<(sub5pPlus[i].s[0]+sub5pPlus[i].s[1]+sub5pPlus[i].s[2]+sub5pPlus[i].s[3])<<endl;
#endif
		aT = sub5pMinus[i].s[0]-background.s[0];
		cT = sub5pMinus[i].s[1]-background.s[1];
		gT = sub5pMinus[i].s[2]-background.s[2];
		tT = sub5pMinus[i].s[3]-background.s[3];
#ifdef DEBUG    
		cerr<<"5p\t-f\t"<<i<<"\t"<<aT<<"\t"<<cT<<"\t"<<gT<<"\t"<<tT<<"\t"<<(aT+cT+gT+tT)<<endl;
#endif
		sub5pMinus[i].s[0] = 0.25+aT;
		sub5pMinus[i].s[1] = 0.25+cT;
		sub5pMinus[i].s[2] = 0.25+gT;
		sub5pMinus[i].s[3] = 0.25+tT;
#ifdef DEBUG    
		cerr<<"5p\t-a\t"<<i<<"\t"<<sub5pMinus[i].s[0]<<"\t"<<sub5pMinus[i].s[1]<<"\t"<<sub5pMinus[i].s[2]<<"\t"<<sub5pMinus[i].s[3]<<"\t"<<(sub5pMinus[i].s[0]+sub5pMinus[i].s[1]+sub5pMinus[i].s[2]+sub5pMinus[i].s[3])<<endl;
#endif
		aT = sub3pPlus[i].s[0]-background.s[0];
		cT = sub3pPlus[i].s[1]-background.s[1];
		gT = sub3pPlus[i].s[2]-background.s[2];
		tT = sub3pPlus[i].s[3]-background.s[3];
#ifdef DEBUG    
		cerr<<"3p\t+f\t"<<i<<"\t"<<aT<<"\t"<<cT<<"\t"<<gT<<"\t"<<tT<<"\t"<<(aT+cT+gT+tT)<<endl;
#endif
		sub3pPlus[i].s[0] = 0.25+aT;
		sub3pPlus[i].s[1] = 0.25+cT;
		sub3pPlus[i].s[2] = 0.25+gT;
		sub3pPlus[i].s[3] = 0.25+tT;
#ifdef DEBUG    
		cerr<<"3p\t+a\t"<<i<<"\t"<<sub3pPlus[i].s[0]<<"\t"<<sub3pPlus[i].s[1]<<"\t"<<sub3pPlus[i].s[2]<<"\t"<<sub3pPlus[i].s[3]<<"\t"<<(sub3pPlus[i].s[0]+sub3pPlus[i].s[1]+sub3pPlus[i].s[2]+sub3pPlus[i].s[3])<<endl;
#endif
		aT = sub3pMinus[i].s[0]-background.s[0];
		cT = sub3pMinus[i].s[1]-background.s[1];
		gT = sub3pMinus[i].s[2]-background.s[2];
		tT = sub3pMinus[i].s[3]-background.s[3];
#ifdef DEBUG    
		cerr<<"3p\t-f\t"<<i<<"\t"<<aT<<"\t"<<cT<<"\t"<<gT<<"\t"<<tT<<"\t"<<(aT+cT+gT+tT)<<endl;
#endif

		sub3pMinus[i].s[0] = 0.25+aT;
		sub3pMinus[i].s[1] = 0.25+cT;
		sub3pMinus[i].s[2] = 0.25+gT;
		sub3pMinus[i].s[3] = 0.25+tT;
#ifdef DEBUG    
		cerr<<"3p\t-a\t"<<i<<"\t"<<sub3pMinus[i].s[0]<<"\t"<<sub3pMinus[i].s[1]<<"\t"<<sub3pMinus[i].s[2]<<"\t"<<sub3pMinus[i].s[3]<<"\t"<<(sub3pMinus[i].s[0]+sub3pMinus[i].s[1]+sub3pMinus[i].s[2]+sub3pMinus[i].s[3])<<endl;
#endif
	    }
	}else{
	    cerr << "Unable to open composition file "<<compFile<<endl;
	    return 1;
	}

    }else{//else no comp file
	distFromEnd=0;
    }


    // string bamfiletopen = string(argv[argc-1]);//bam file

    string inFile       = string(argv[argc-1]);//fasta file
    string fastaFile;//    = string(argv[argc-1]);//fasta file
    string fastaFileFai;//    = string(argv[argc-1]);//fasta file
    
    double maxProbP = 1.0;
    double maxProbM = 1.0;


    for(int i=0;i<2*distFromEnd;i++){
	maxProbP=maxProbP*maxSubrates(sub5pPlus[i] );
    }
    for(int i=0;i<2*distFromEnd;i++){
	maxProbM=maxProbM*maxSubrates(sub5pMinus[i]);	
    }

    for(int i=0;i<2*distFromEnd;i++){
	maxProbP=maxProbP*maxSubrates(sub3pPlus[i] );		
    }
    
    for(int i=0;i<2*distFromEnd;i++){
	maxProbM=maxProbM*maxSubrates(sub3pMinus[i]);	
    }


#ifdef DEBUG    
    cerr<<"Maxprob.+\t"<<maxProbM<<"\tMaxprob.-\t"<<maxProbP<<endl;
    cerr<<"----------------"<<endl;
    cerr<<"5p + misincorporation"<<endl;
    for(int i=0;i<2*distFromEnd;i++){
	cerr<<i<<"\t"<<sub5pPlus[i].s[0]<<"\t"<<sub5pPlus[i].s[1]<<"\t"<<sub5pPlus[i].s[2]<<"\t"<<sub5pPlus[i].s[3]<<"\t"<<(sub5pPlus[i].s[0]+sub5pPlus[i].s[1]+sub5pPlus[i].s[2]+sub5pPlus[i].s[3])<<endl;
    }
    cerr<<"----------------"<<endl;
    cerr<<"5p - misincorporation"<<endl;
    for(int i=0;i<2*distFromEnd;i++){
	cerr<<i<<"\t"<<sub5pMinus[i].s[0]<<"\t"<<sub5pMinus[i].s[1]<<"\t"<<sub5pMinus[i].s[2]<<"\t"<<sub5pMinus[i].s[3]<<"\t"<<(sub5pMinus[i].s[0]+sub5pMinus[i].s[1]+sub5pMinus[i].s[2]+sub5pMinus[i].s[3])<<endl;
    }
    cerr<<"----------------"<<endl;
    cerr<<"3p + misincorporation"<<endl;
    for(int i=0;i<2*distFromEnd;i++){
	cerr<<i<<"\t"<<sub3pPlus[i].s[0]<<"\t"<<sub3pPlus[i].s[1]<<"\t"<<sub3pPlus[i].s[2]<<"\t"<<sub3pPlus[i].s[3]<<"\t"<<(sub3pPlus[i].s[0]+sub3pPlus[i].s[1]+sub3pPlus[i].s[2]+sub3pPlus[i].s[3])<<endl;
    }
    cerr<<"----------------"<<endl;
    cerr<<"3p - misincorporation"<<endl;
    for(int i=0;i<2*distFromEnd;i++){
	cerr<<i<<"\t"<<sub3pMinus[i].s[0]<<"\t"<<sub3pMinus[i].s[1]<<"\t"<<sub3pMinus[i].s[2]<<"\t"<<sub3pMinus[i].s[3]<<"\t"<<(sub3pMinus[i].s[0]+sub3pMinus[i].s[1]+sub3pMinus[i].s[2]+sub3pMinus[i].s[3])<<endl;
    }
    cerr<<"----------------"<<endl;
#endif

    //return 1;
    bool isGzipped=false;
    string tempfile_ = tmpDir+"/tmpfileXXXXXX";
    IndexedGenome* genome=NULL;

    FastQParser * fp=NULL;
    FastQObj * fo;

    uint64_t genomeLength=0;
    vector<chrinfo> chrFound;

    
    
    typedef map<string,faidx1_t>::iterator it_type;
    
    if(fastqMode){

	if(outBAMb){
	    cerr<<"Error: cannot specify output BAM for fastq mode."<<endl;
	    return 1;
	}
	if(outFastagzb){
	    cerr<<"Error: cannot specify output zipped fastq for fastq mode."<<endl;
	    return 1;
	}
	if(gcBiasB){
	    cerr<<"Error: cannot specify GC bias for fastq mode."<<endl;
	    return 1;
	}

	fp = new FastQParser(inFile,false);

    }else{
	if(strEndsWith(inFile,".gz")){
	

	    igzstream fastagzfd;
	    fastagzfd.open(inFile.c_str(), ios::in);
	    if (!fastagzfd.good()){
		cerr<<"Unable to open fasta file "<<inFile<<endl;
		return 1;
	    }

	    vector<char> tmpname(tempfile_.begin(),tempfile_.end());
	    tmpname.push_back('\0');
	    int fdtemp = mkstemp(&tmpname[0]);
	    if(fdtemp == -1){
		cerr<<"Cannot create temp file using pattern: "<<tempfile_<<", either choose a different temp dir or unzip the file"<<endl;
		return 1;
	    }
	    close(fdtemp);
	    tempfile_ = string(&tmpname[0]);

	    cerr<<"File "<<inFile<<" is zipped, trying to write to temp. file: "<<tempfile_<<endl;

	    fastaFile    = tempfile_;
	    //the index of the unzipped data is built while unzipping
	    fastaFileFai = tempfile_+".fai";

	    string linetmp;
	    ofstream myFiletmp(tempfile_.c_str());
	    ofstream myFaitmp(fastaFileFai.c_str());
	    if(!myFiletmp.is_open() || !myFaitmp.is_open()){
		cerr<<"Cannot write to temp file "<<tempfile_<<endl;
		return 1;
	    }

	    string faiName;
	    bool   inRecord=false;
	    uint64_t faiLen=0, faiOffset=0, bytesWritten=0;
	    int32_t  faiBlen=0, faiLlen=0;
	    while ( getline (fastagzfd,linetmp)){
		if(!linetmp.empty() && linetmp[linetmp.size()-1]=='\r')
		    linetmp.erase(linetmp.size()-1);
		myFiletmp << linetmp << "\n";
		bytesWritten += linetmp.size()+1;
		if(!linetmp.empty() && linetmp[0]=='>'){
		    if(inRecord)
			myFaitmp<<faiName<<"\t"<<faiLen<<"\t"<<faiOffset<<"\t"<<faiBlen<<"\t"<<faiLlen<<"\n";
		    size_t sp=linetmp.find_first_of(" \t");
		    faiName   = linetmp.substr(1,sp==string::npos?string::npos:sp-1);
		    inRecord  = true;
		    faiLen    = 0;
		    faiBlen   = 0;
		    faiLlen   = 0;
		    faiOffset = bytesWritten;
		}else if(inRecord && !linetmp.empty()){
		    if(faiBlen==0){
			faiBlen = int32_t(linetmp.size());
			faiLlen = faiBlen+1;
		    }
		    faiLen += linetmp.size();
		}
	    }
	    if(inRecord)
		myFaitmp<<faiName<<"\t"<<faiLen<<"\t"<<faiOffset<<"\t"<<faiBlen<<"\t"<<faiLlen<<"\n";
	    myFiletmp.close();
	    myFaitmp.close();
	    fastagzfd.close();

	    cerr<<"unzipping is done"<<endl;

	    //fastaFile
	    isGzipped=true;
	}else{
	    fastaFile   =inFile;
	    fastaFileFai=inFile+".fai";	
	}
	genome=new IndexedGenome(fastaFile.c_str(),fastaFileFai.c_str(),uppercase);
	cerr<<"Mapped "<<fastaFile<<" into memory"<<endl;

	
	for(it_type iterator = genome->name2index.begin(); iterator != genome->name2index.end(); iterator++) {
#ifdef DEBUG    
	    cerr<<iterator->first<<"\t"<<iterator->second.len<<"\t"<<genomeLength<<endl;
#endif

	    chrinfo toadd;

	    toadd.name          = iterator->first;
	    toadd.startIndexChr = genomeLength+1;
	    toadd.length        = iterator->second.len;
	    toadd.endIndexChr   = genomeLength+iterator->second.len;
	    genomeLength       += iterator->second.len;

	    chrFound.push_back(toadd);
	}

    }//if not fastq
    

    //if circ was selected, try to check if the chr exists
    if(circ){
	faidx1_t faidxForName=genome->name2index[ circName ];			
	if(faidxForName.offset == 0){
	    cerr<<"ERROR: Cannot find chromosome "<<circName<<" which is specified via --circ"<<endl; 
	    return 1;
	}
	circOffset=faidxForName.offset;
    }

    /* For each chromosome, a pointer to its faidx entry (the original looked
     * it up by name in the map for every fragment) and the bounds that the
     * fragment start must satisfy, computed with the same (unsigned)
     * expressions as the original scans. */
    vector<const faidx1_t *> chrFaidx;
    ChrLookup lookupMain;
    ChrLookup lookupGc;
    if(!fastqMode){
	const int gcLength = 50;
	for(unsigned int i=0;i<chrFound.size();i++){
	    chrFaidx.push_back( &(genome->name2index.find(chrFound[i].name)->second) );
	    lookupMain.lo.push_back( chrFound[i].startIndexChr+distFromEnd   );
	    lookupMain.hi.push_back( chrFound[i].endIndexChr-distFromEnd+1   );
	    lookupGc.lo.push_back(   chrFound[i].startIndexChr+distFromEnd   );
	    lookupGc.hi.push_back(   chrFound[i].endIndexChr-gcLength-distFromEnd+1 );
	}
	lookupMain.finalize();
	lookupGc.finalize();
    }
    

#ifdef DEBUG    
    cerr<<"genomeLength "<<genomeLength<<endl;
#endif

    double theoMeanGC=0.4;
    double theoStdvGC=0.1;
    double maxNormGC = 1;

    if(gcBiasB){
	cerr<<"Computing average GC content"<<endl;


	unsigned int f       = 0;

	vector<double> gcVal;
	string temp;

	while(f<1000000){
	    int length      = 50;
	    unsigned int gcCount = 0;
	    unsigned int atCount = 0;
	    if(length<distFromEnd)//if the length of the fragment is lesser than the distance from end, creating a slight bias against short fragments but acceptable one if distFromEnd is small enough
		continue;

	    uint64_t coord;
	    temp.clear();

	    while(true){
		coord =randGenomicCoord(genomeLength);
		//first chromosome with start+distFromEnd <= coord <= end-length-distFromEnd+1
		long i = lookupGc.find(coord);
		if(i>=0){
		    genome->appendSeq(chrFaidx[i],coord-chrFound[i].startIndexChr-distFromEnd, length+2*distFromEnd,temp,toupperTable,flushPendingOutput);
		    break;
		}
	    }

	    bool plusStrand;
	    if(noRev){
		plusStrand = true;
	    }else{
		plusStrand = randomBool(!seedSpecified);
	    }

	    if(!isResolvedDNAstringFast(temp))
		continue;
	    
	    if(!plusStrand){
		reverseComplementInPlace(temp,true);
	    }
	    
	    for(unsigned int i=0;i<temp.size();i++){
		if(resolvedTable[(unsigned char)temp[i]]){
		    if(temp[i] == 'G' ||
		       temp[i] == 'C' ){
			gcCount++;
		    }else{
			atCount++;
		    }
		}	    
	    }
	    gcVal.push_back( double(gcCount)/double(gcCount+atCount) );
	    f++;	
	}

	theoMeanGC  = meanNorm( gcVal                            );
	theoStdvGC  = stdevNorm(gcVal,      theoMeanGC           );
	maxNormGC   = pdfNorm(  theoMeanGC, theoMeanGC,theoStdvGC);

	cerr<<"GC content: mean:"<<theoMeanGC<<" stdev:"<<theoStdvGC<<endl;
    }

#ifdef DEBUG    
    cerr<<"done computing mean GC "<<endl;
#endif



    // //return 1;
    // igzstream myFile;
    // string defline;
    // myFile.open(fastaFile.c_str(), ios::in);
    // string chrall="";
    // getline (myFile,line);//header
    // defline = line;
    // if (myFile.good()){
    // 	while ( getline (myFile,line)){
    // 	    //cout<<line<<endl;
    // 	    //chrall+=line;
    // 	    chrall =line;
    // 	}
    // 	myFile.close();
    // }else{
    // 	cerr << "Unable to open file "<<fastaFile<<endl;
    // 	return 1;
    // }
    ogzstream outFastagzfp;

    if(outFastagzb){
	outFastagzfp.open(outFastagz.c_str(), ios::out);
	if(!outFastagzfp.good()){
	    cerr<<"Cannot write to file "<<outFastagz<<endl; 
	    return 1; 
	}
    }

    BamWriter writer;
    if(outBAMb){
	SamHeader header;
	string pID          = "fragSim";   
	string pName        = "fragSim";   
	string pCommandLine = "";
	for(int i=0;i<(argc);i++){
	    pCommandLine += (string(argv[i])+" ");
	}
	putProgramInHeader(&header,pID,pName,pCommandLine,returnGitHubVersion(string(argv[0]),".."));
	RefVector references;

	if(produceUnCompressedBAM) 
	    writer.SetCompressionMode(BamWriter::Uncompressed);
	
	if ( !writer.Open(outBAM,header,references) ) {
	    cerr<<"Cannot open write to BAM output file "<<outBAM<<endl;
	    return 1;
	}

    }

    unsigned int   f       = 0;
  
    if(fastqMode){
	while(true){

	    string def;
	    string seq;
	    string qal;
	    if(!fp->hasData())
		break;
	    fo  = fp->getData();
	    def = *(fo->getID());
	    seq = *(fo->getSeq());
	    qal = *(fo->getQual());

	    int length      = selectFragmentLength(fileSizeFragB,
						   fileSizeFragBFreq,
						   specifiedLength,
						   specifiedScale,
						   sizeFragList,
						   fragLengthFreq,
						   sizeFragments,
						   generator,
						   distribution,
						   seedSpecified,
						   fragLengthFreqSorted);
	    if( int(seq.length()) < (trim5pfastq+length) ){
		cerr<<"ERROR: The sequence "<<def<<" has a length of "<<seq.length()<<" but we want a length of "<<length<<" and trim "<<trim5pfastq<<" from the 5' end"<<endl;
		return 1;
	    }
	    cout<<def<<endl<<seq.substr(trim5pfastq,length)<<endl<<"+"<<endl<<qal.substr(trim5pfastq,length)<<endl;
	    f++;
	}
    }else{
	g_outToStdout = (!outFastagzb && !outBAMb);
	g_outGz       = outFastagzb ? &outFastagzfp : NULL;

	string temp;
	string deflineToPrint;
	//only used if the fragment cannot be taken from temp in place (see below)
	string preFragS;
	string fragS;
	string posFragS;

	//writes the fragment, as the original did with endl after each record
	//(the stdout and -o records are buffered, see flushPendingOutput())
	auto writeFragment = [&](const char * fragPtr,size_t fragLen){
	    if(uniqTags){
		checkUniqueness(&deflineToPrint,
				&fragmentID2Count,
				tagb ,
				tag);
	    }

	    if(outBAMb && !outFastagzb){
		BamAlignment al;
		al.Name  = deflineToPrint;
		al.SetIsMapped (false);
		al.SetIsPaired(false);
		al.AlignmentFlag =  flagSingleReads;
		al.QueryBases  = string(fragPtr,fragLen);
		al.Qualities   = string(fragLen, '!');

		writer.SaveAlignment(al);
	    }else{
		g_outBuf += '>';
		g_outBuf += deflineToPrint;
		g_outBuf += '\n';
		g_outBuf.append(fragPtr,fragLen);
		g_outBuf += '\n';
		drainOutputIfFull();
	    }
	};

	while(f<nFragments){

	    int length      = selectFragmentLength(fileSizeFragB,
						   fileSizeFragBFreq,
						   specifiedLength,
						   specifiedScale,
						   sizeFragList,
						   fragLengthFreq,
						   sizeFragments,
						   generator,
						   distribution,
						   seedSpecified,
						   fragLengthFreqSorted);
	
	    if(length<distFromEnd)//if the length of the fragment is lesser than the distance from end, creating a slight bias against short fragments but acceptable one if distFromEnd is small enough
		continue;
	    if(length<minimumFragSize)
		continue;

	    if(length>maximumFragSize)
		continue;

	    uint64_t idx=0;
	    uint64_t coord;
	    long     chrI=-1;
	    temp.clear();

	    while(true){
		coord =randGenomicCoord(genomeLength);

		//first chromosome with start+distFromEnd <= coord <= end-distFromEnd+1
		long i = lookupMain.find(coord);
		if(i<0)
		    continue;//not found, draw again

		idx = coord-chrFound[i].startIndexChr;
		const faidx1_t * faidxForName = chrFaidx[i];

		if(circ){//we consider some references to be circular
		    if( circOffset==faidxForName->offset){//it is the circular chromosome
			if((coord <= (chrFound[i].endIndexChr-length-distFromEnd+1))){//distance to end is reasonable, no need to circularize

			}else{//need to circularize
			    //endIndexChr is inclusive (startIndexChr=genomeLength+1, endIndexChr=genomeLength+len),
			    //so from the fetch offset to the end of the chromosome there are
			    //endIndexChr-(coord-distFromEnd)+1 bases. Without the +1 the last base
			    //of the chromosome was dropped at the junction.
			    int l1= (chrFound[i].endIndexChr-(coord-distFromEnd)+1);

			    genome->appendSeq(faidxForName,
					      coord-chrFound[i].startIndexChr-distFromEnd,
					      l1,
					      temp,toupperTable,flushPendingOutput);

			    int l2= (length+2*distFromEnd-l1);

			    genome->appendSeq(faidxForName,
					      0,
					      l2,
					      temp,toupperTable,flushPendingOutput);
			    chrI = i;
			    break;
			}
		    }else{ // not the circular chromosome
			if((coord <= (chrFound[i].endIndexChr-length-distFromEnd+1))){//distance to end is reasonable

			}else{//too close to the end, draw again
			    continue;
			}
		    }
		}

		genome->appendSeq(faidxForName,coord-chrFound[i].startIndexChr-distFromEnd, length+2*distFromEnd,temp,toupperTable,flushPendingOutput);
		chrI = i;
		break;
	    }

	    bool plusStrand;
	    if(noRev){
		plusStrand = true;
	    }else{
		plusStrand = randomBool(!seedSpecified);
	    }

	    if(!isResolvedDNAstringFast(temp))
		continue;

	    deflineToPrint  = chrFound[chrI].name;
	    deflineToPrint += ':';
	    if(!plusStrand){
		reverseComplementInPlace(temp,true);
		deflineToPrint += "-:";
	    }else{
		deflineToPrint += "+:";
	    }
	    appendUint(deflineToPrint,idx);
	    deflineToPrint += ':';
	    appendUint(deflineToPrint,idx+length);
	    deflineToPrint += ':';
	    appendInt( deflineToPrint,length);

	    //preFrag = temp.substr(0,distFromEnd), frag = temp.substr(distFromEnd,length),
	    //posFrag = temp.substr(length+distFromEnd,distFromEnd); taken in place from temp
	    //when it has the expected length length+2*distFromEnd, which is always the case
	    //with a non-negative distFromEnd
	    const char * preFrag;
	    const char * frag;
	    const char * posFrag;
	    size_t       fragLen;
	    if(distFromEnd>=0 && temp.size() == size_t(length)+2*size_t(distFromEnd)){
		preFrag = temp.data();
		frag    = temp.data()+distFromEnd;
		posFrag = temp.data()+length+distFromEnd;
		fragLen = size_t(length);
	    }else{
		//substr can throw here (negative --dist), as in the original
		flushPendingOutput();
		preFragS = temp.substr(                 0 , distFromEnd);
		fragS    = temp.substr(       distFromEnd ,      length);
		posFragS = temp.substr(length+distFromEnd , distFromEnd);
		preFrag  = preFragS.data();
		frag     = fragS.data();
		posFrag  = posFragS.data();
		fragLen  = fragS.size();
	    }

	    if(tagb && !uniqTags){
		deflineToPrint += tag;
	    }

	    if(gcBiasB){

		unsigned int gcCount=0;
		unsigned int atCount=0;

		for(unsigned int i=0;i<temp.size();i++){		
		    if(resolvedTable[(unsigned char)temp[i]]){
			if(temp[i] == 'G' ||
			   temp[i] == 'C' ){
			    gcCount++;
			}else{
			    atCount++;
			}
		    }	    
		}
		double gcContent =  double(gcCount)/double(gcCount+atCount);
		double pSurv     = 1/(1+exp(gcBias*(gcContent-theoMeanGC)));
		pSurv            = pSurv * (pdfNorm(  gcContent, theoMeanGC, theoStdvGC)/maxNormGC);

		double rP = randomProb(!seedSpecified);
		bool killed = (rP>pSurv);
		if(killed){//killed do not increase f
		    continue;
		}
	    }

	    if(!compFileSpecified){ //no composition file, just produce the sequences	    

		if(gcBiasB){
		    //the original drew a second time for the GC bias here, kept for the random stream

		    unsigned int gcCount=0;
		    unsigned int atCount=0;

		    for(unsigned int i=0;i<temp.size();i++){		
			if(resolvedTable[(unsigned char)temp[i]]){
			    if(temp[i] == 'G' ||
			       temp[i] == 'C' ){
				gcCount++;
			    }else{
				atCount++;
			    }
			}	    
		    }
		    double gcContent =  double(gcCount)/double(gcCount+atCount);
		    double pSurv     = 1/(1+exp(gcBias*(gcContent-theoMeanGC)));
		    pSurv            = pSurv * (pdfNorm(  gcContent, theoMeanGC, theoStdvGC)/maxNormGC);

		    double rP = randomProb(!seedSpecified);
		    bool killed = (rP>pSurv);
		    if(killed){//killed do not increase f
			continue;
		    }
		}

		writeFragment(frag,fragLen);
		f++;
	    }else{
		double probAcc = 1.0;
		if(plusStrand){

		    //5p before frag
		    for(int i=0;i<distFromEnd;i++){
			probAcc *= sub5pPlus[            i].s[baseResolved2int( preFrag[i]                   )];
		    }

		    //5p in frag
		    for(int i=0;i<distFromEnd;i++){
			probAcc *= sub5pPlus[i+distFromEnd].s[baseResolved2int(    frag[i]                   )];
		    }

		    //3p in frag
		    for(int i=0;i<distFromEnd;i++){
			probAcc *= sub3pPlus[            i].s[baseResolved2int(    frag[length-distFromEnd+i])];
		    }

		    //3p after frag
		    for(int i=0;i<distFromEnd;i++){
			probAcc *= sub3pPlus[i+distFromEnd].s[baseResolved2int( posFrag[i]                   )];
		    }

		    probAcc = probAcc/maxProbP;

		}else{//minus strand

		    //5p before frag
		    for(int i=0;i<distFromEnd;i++){
			probAcc *= sub5pMinus[            i].s[baseResolved2int( preFrag[i]                   )];
		    }

		    //5p in frag
		    for(int i=0;i<distFromEnd;i++){
			probAcc *= sub5pMinus[i+distFromEnd].s[baseResolved2int(    frag[i]                   )];
		    }

		    //3p in frag
		    for(int i=0;i<distFromEnd;i++){
			probAcc *= sub3pMinus[            i].s[baseResolved2int(    frag[length-distFromEnd+i])];
		    }

		    //3p after frag
		    for(int i=0;i<distFromEnd;i++){
			probAcc *= sub3pMinus[i+distFromEnd].s[baseResolved2int( posFrag[i]                   )];
		    }

		    probAcc = probAcc/maxProbM;

		}

		if(randomProb(!seedSpecified)<probAcc){
		    writeFragment(frag,fragLen);
		    f++;
		}else{
		    //discard
		    continue;
		}
	    }

	    if( (f-1)%100000 == 0 && (f-1)!=0){
		flushPendingOutput();
		cerr<<"Produced "<<thousandSeparator(f-1)<<" out of "<< thousandSeparator(nFragments) <<" sequences"<<endl;
	    }

	}
	flushPendingOutput();
	g_outToStdout = false;
	g_outGz       = NULL;
    }

    if(outFastagzb){
	outFastagzfp.close();       
    }

    if(outBAMb){
	writer.Close();
    }


    if(isGzipped){
	cerr<<"removing temp file:"<<tempfile_<<endl;	   
	int rmrt=remove(tempfile_.c_str());
	if(rmrt == -1){
	    cerr<<"ERROR: Cannot remove temp file:"<<tempfile_<<endl;
	    return 1;
	}
    }
    cerr<<"Program "<<argv[0]<<" terminated succesfully, wrote "<<f<<" sequences"<<endl;
    return 0;
}

