#include <iostream>
#include <fstream>
#include <gzstream.h>
#include <cstring>
#include <deque>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <system_error>


#include <api/SamHeader.h>
#include <api/BamMultiReader.h>
#include <api/BamReader.h>
#include <api/BamWriter.h>
#include <api/BamAux.h>
#include "PutProgramInHeader.h"

#include "FastQParser.h"
#include "libgab.h"

using namespace std;

const uint32_t flagSingleReads =  4; // 00000100
const uint32_t flagFirstPair   = 77; // 01001101
const uint32_t flagSecondPair  =141; // 10001101

typedef struct { 
    double s[12];
 } substitutionRates;


//////////////////////////////////////////////////////////////////////////
// Speed-ups.  Everything below writes exactly the bytes the stream code it
// replaced wrote, draws the same random numbers in the same order, and
// leaves the outputs in the same state on every error exit.
//////////////////////////////////////////////////////////////////////////

//complement() of libgab.h as a table: compTable[c] is what complement(c)
//returns, 0 for a character it rejects (it prints an error and exits on those).
static unsigned char compTable[256];
//::toupper in the "C" locale, which adptSim runs in (it never calls
//setlocale): only 'a'..'z' change.
static unsigned char upperTable[256];

static void initTables(){
    for(int c=0;c<256;c++){
	compTable[c]  = 0;
	upperTable[c] = (unsigned char)( (c>='a' && c<='z') ? (c-'a'+'A') : c );
    }
    compTable[(unsigned char)'A']='T';    compTable[(unsigned char)'C']='G';
    compTable[(unsigned char)'G']='C';    compTable[(unsigned char)'T']='A';
    compTable[(unsigned char)'a']='t';    compTable[(unsigned char)'c']='g';
    compTable[(unsigned char)'g']='c';    compTable[(unsigned char)'t']='a';
    compTable[(unsigned char)'N']='N';
}

//rc = reverseComplement(in), without the per-character string appends of
//libgab's version.  Returns false, with rc undefined, if in holds a character
//complement() rejects; the caller then calls libgab's reverseComplement on the
//same string so that the error message and the exit are libgab's own.
static inline bool fastReverseComplement(const string & in,string & rc){
    const size_t n=in.size();
    rc.resize(n);
    const unsigned char * src=(const unsigned char *)in.data();
    char * dst=&rc[0];
    unsigned char bad=0xFF;
    for(size_t i=0;i<n;i++){
	unsigned char c=compTable[ src[n-1-i] ];
	bad &= (unsigned char)(c ? 0xFF : 0);
	dst[i]=(char)c;
    }
    return bad!=0;
}

//up = in upper-cased (transform with ::toupper) and rc its reverse complement,
//in one pass.  Returns false if up holds a character complement() rejects.
static inline bool upperAndReverseComplement(const char * in,size_t n,string & up,string & rc){
    up.resize(n);
    rc.resize(n);
    const unsigned char * src=(const unsigned char *)in;
    char * u=&up[0];
    char * r=&rc[0];
    unsigned char bad=0xFF;
    for(size_t i=0;i<n;i++){
	unsigned char c=upperTable[ src[i] ];
	unsigned char k=compTable[c];
	bad &= (unsigned char)(k ? 0xFF : 0);
	u[i]=(char)c;
	r[n-1-i]=(char)k;
    }
    return bad!=0;
}

//The padding of randomDNASeq(n,callSRAND) of libgab, appended in place: the
//same rand() draws, one per base, in the same order.
static inline void appendRandomDNA(string & s,int n,bool callSRAND){
    if(callSRAND)
	ensureSrandSeeded();
    for(int i=0;i<n;i++){
	s.push_back( "ACGT"[ rand()%4 ] );
    }
}

//Buffered writer for an ostream (cout or the plain ART file).  The original
//code ended every line with endl, i.e. a write() per line; this collects the
//text and writes it in large blocks.  sync() hands everything to the stream
//and flushes it, which is done wherever the original's output had to be
//complete: before anything is printed on stderr, before an exit on an error
//(the ofstream is not destroyed by exit(), so its buffer would be lost) and
//at the end.  A sink opened on /dev/null discards the text.
class PlainSink{
public:
    PlainSink():out(NULL),discard(false){ buf.reserve(BUFSIZE+4096); }
    void attach(ostream * o,bool discardIt){ out=o; discard=discardIt; }
    inline void put(const string & s){ buf.append(s); }
    inline void put(const char * s,size_t n){ buf.append(s,n); }
    inline void put(char c){ buf.push_back(c); }
    inline void endRecord(){ if(buf.size()>=BUFSIZE) writeOut(); }
    void sync(){
	if(out==NULL) return;
	writeOut();
	out->flush();
    }
private:
    static const size_t BUFSIZE=1<<18;
    void writeOut(){
	if(!buf.empty() && out!=NULL && !discard)
	    out->write(buf.data(),buf.size());
	buf.clear();
    }
    ostream * out;
    bool      discard;
    string    buf;
};

//Buffered writer for a gzip file, in place of an ogzstream.  ogzstream hands
//its 303-byte buffer to gzwrite() when it is full and on every endl.  For a
//write shorter than its input buffer (8192 bytes, zlib's default), gzwrite
//only copies the data into that buffer and compresses it when the buffer is
//full and more data arrives, so what deflate() sees, and therefore every byte
//of the file, depends only on the concatenated data and not on how it was
//cut into gzwrite() calls, as long as each call stays below that size.  This
//writer collects the text and passes it to gzwrite() in pieces of at most
//GZPIECE bytes.  sync() hands everything to gzwrite(), which leaves zlib in
//the state the ogzstream left it in after an endl.
//
//deflate is almost all of the run time when the output is gzipped, so with
//setThreaded(true) the gzwrite() calls are made by a thread of the sink's
//own, to which the main thread hands full buffers: -fr and -rr are then
//compressed side by side, and the ART output while the next records are
//made.  Only that thread touches the gzFile until close() has joined it, and
//it makes the same gzwrite() calls, in the same order, so the file is the
//same.  If the thread cannot be started (a libc without threads linked in),
//the sink writes from the calling thread as it does without setThreaded.
class GzSink{
public:
    GzSink():file(NULL),discard(false),threaded(false),started(false),
	     stopWorker(false),busy(false){ buf.reserve(BUFSIZE+4096); }
    //an ogzstream closes its file when it is destroyed, which matters when
    //main() returns on an error after it was opened (not on exit())
    ~GzSink(){ close(); }
    //gzopen(name,"wb") is what ogzstream::open(name,ios::out) does
    bool open(const string & name){
	file=gzopen(name.c_str(),"wb");
	discard=(name=="/dev/null");
	return file!=NULL;
    }
    void setThreaded(bool t){ threaded=t; }
    inline void put(const string & s){ buf.append(s); }
    inline void put(const char * s,size_t n){ buf.append(s,n); }
    inline void put(char c){ buf.push_back(c); }
    inline void endRecord(){ if(buf.size()>=BUFSIZE) handOff(); }
    //everything put so far has gone through gzwrite() when this returns
    void sync(){
	handOff();
	if(started){
	    unique_lock<mutex> lk(mtx);
	    cvIdle.wait(lk,[this]{ return queue.empty() && !busy; });
	}
    }
    void close(){
	if(file==NULL) return;
	sync();
	if(started){
	    {
		lock_guard<mutex> lk(mtx);
		stopWorker=true;
		cvWork.notify_one();
	    }
	    worker.join();
	    started=false;
	}
	gzclose(file);
	file=NULL;
    }
private:
    static const size_t BUFSIZE =1<<18;
    static const size_t GZPIECE =4096;
    static const size_t MAXQUEUE=4;

    static void writePieces(gzFile f,const string & b){
	const char * p=b.data();
	size_t left=b.size();
	while(left>0){
	    unsigned int w=(unsigned int)(left<GZPIECE?left:GZPIECE);
	    gzwrite(f,p,w);
	    p+=w;
	    left-=w;
	}
    }

    //passes buf on: to gzwrite() here, or to the queue of the thread
    void handOff(){
	if(buf.empty()) return;
	if(file==NULL || discard){
	    buf.clear();
	    return;
	}
	if(threaded && !started){
	    try{
		worker=thread(&GzSink::work,this);
		started=true;
	    }catch(const std::system_error &){
		threaded=false;
	    }
	}
	if(!started){
	    writePieces(file,buf);
	    buf.clear();
	    return;
	}
	string next;
	{
	    unique_lock<mutex> lk(mtx);
	    cvSpace.wait(lk,[this]{ return queue.size() < MAXQUEUE; });
	    queue.push_back(std::move(buf));
	    if(!spare.empty()){
		next=std::move(spare.back());
		spare.pop_back();
	    }
	    cvWork.notify_one();
	}
	buf=std::move(next);
	buf.clear();
	buf.reserve(BUFSIZE+4096);
    }

    void work(){
	unique_lock<mutex> lk(mtx);
	while(true){
	    cvWork.wait(lk,[this]{ return stopWorker || !queue.empty(); });
	    if(queue.empty())
		return;//stopWorker, and everything is written
	    string b=std::move(queue.front());
	    queue.pop_front();
	    busy=true;
	    cvSpace.notify_one();
	    lk.unlock();
	    writePieces(file,b);
	    b.clear();
	    lk.lock();
	    spare.push_back(std::move(b));
	    busy=false;
	    if(queue.empty())
		cvIdle.notify_all();
	}
    }

    gzFile file;
    bool   discard;
    bool   threaded;
    bool   started;
    string buf;

    //shared with the thread, under mtx (the condition variables are also
    //notified under it)
    thread             worker;
    mutex              mtx;
    condition_variable cvWork;  //queue not empty, or stopWorker
    condition_variable cvSpace; //room in the queue
    condition_variable cvIdle;  //queue empty and nothing being written
    deque<string>      queue;
    vector<string>     spare;
    bool               stopWorker;
    bool               busy;
};

//Reads the fasta records the way FastQParser(file,true) does, through the
//same gzopen(file,"rb") and the same gzread() calls of 299 bytes that its
//igzstream makes (so a corrupt gzip stream ends at the same byte), but with a
//large buffer and without the per-line istream calls and the allocations of
//a FastQObj per record.  next() returns what hasData()/getData() did: the
//defline (with its '>') and the concatenated sequence lines.
class FastaReader{
public:
    FastaReader():file(NULL),pos(0),end(0),eof(false){}
    //FastQParser's constructor: the same message and exit if it cannot open
    void open(const string & name){
	file=gzopen(name.c_str(),"rb");
	if(file==NULL){
	    cerr<<"Unable to open the file "<<name<<endl;
	    exit(1);
	}
	buffer.resize(BUFSIZE);
    }
    void close(){
	if(file!=NULL) gzclose(file);
	file=NULL;
    }
    //returns false at the end of the input; on a parse error, calls
    //beforeExit and exits as FastQParser does
    template <typename F>
    bool next(string & id,string & seq,F beforeExit){
	if(!getline(id))
	    return false;
	if(id.length() > 0 && id[0] != '>'){
	    beforeExit();
	    cerr<<"Parse error#1 with line "<<id<<endl;
	    exit(1);
	}
	seq.clear();
	while(true){
	    int c=peek();
	    if(c==EOF || c=='>')
		return true;
	    appendLine(seq);
	}
    }
private:
    static const size_t BUFSIZE=1<<17;
    static const int    GZREAD =299; //igzstream: bufferSize-4
    //refills the buffer, keeping nothing (it is only called when it is empty);
    //false at the end of the input
    bool fill(){
	pos=0;
	end=0;
	while(!eof && end+GZREAD<=BUFSIZE){
	    int num=gzread(file,&buffer[end],GZREAD);
	    if(num<=0){
		eof=true;
		break;
	    }
	    end+=num;
	}
	return end>0;
    }
    inline int peek(){
	if(pos==end && !fill())
	    return EOF;
	return (unsigned char)buffer[pos];
    }
    //std::getline: false if no character was left
    bool getline(string & line){
	line.clear();
	if(pos==end && !fill())
	    return false;
	appendLine(line);
	return true;
    }
    //appends up to the next '\n' (dropped) or the end of the input
    void appendLine(string & line){
	while(true){
	    if(pos==end && !fill())
		return;
	    const char * b=&buffer[pos];
	    const char * nl=(const char *)memchr(b,'\n',end-pos);
	    if(nl!=NULL){
		line.append(b,nl-b);
		pos+=(nl-b)+1;
		return;
	    }
	    line.append(b,end-pos);
	    pos=end;
	}
    }
    gzFile       file;
    vector<char> buffer;
    size_t       pos;
    size_t       end;
    bool         eof;
};

int main (int argc, char *argv[]) {

    string options_adapter_F_BAM="AGATCGGAAGAGCACACGTCTGAACTCCAGTCACCGATTCGATCTCGTATGCCGTCTTCTGCTTG";
    string options_adapter_S_BAM="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTT";

    int desiredLength           =100;
    bool addInName              =false;
    // string fwdrfName            ="/dev/stdout";
    // string revrfName            ="/dev/null";

    string outBAM                    ;
    bool   outBAMb              =false;
    bool   outBAMp              =false;

    bool   outFastagzb          =false      ;
    string outFastagzfwd                    ;
    string outFastagzrev        ="/dev/null";

    string outArt              ="/dev/null";
    bool   outArts             =false;
    bool   outArtp             =false;
    bool   outArtb             =false;

    bool produceUnCompressedBAM =false;
    bool     tagb             =false;
    string   tag              = "";

    // Fragments shorter than the desired read length are padded with random
    // bases; without a seed that padding differs between otherwise identical
    // runs, which is enough to make the whole pipeline irreproducible.
    bool seedSpecified          =false;
    unsigned int seed           =0;

    const string usage=string("\t"+string(argv[0])+
                              " [options]  [BAM/fasta file]"+"\n\n"+
			      " This program reads a fasta file containing aDNA fragments and\n"+
			      " splits them into two records, one containing the forward read\n"+
			      " and the second containing the reverse read (-fr,-rr)\n"+
			      " or into a single for single-end mode (-fr)"+
			      
			      "\n\tOptions:\n"+ 
			      "\n\t\tI/O options:\n"+ 
			      
			      "\t\t"+"-arts\t[out]" +"\t\t"+"Output single-end reads as ART (fasta) (Default: "+outArt+")"+"\n"+
			      "\t\t"+"-artp\t[out]" +"\t\t"+"Output reads as ART (fasta) (Default: "+outArt+")"+"\n"+
			      "\t\t"+""            +"\t\t\t"+"with wrap-around for paired-end mode"+"\n"+
			      "\t\t"+""            +"\t\t\t"+"a name ending in .gz is written gzipped, which the"+"\n"+
			      "\t\t"+""            +"\t\t\t"+"art_illumina shipped with gargammel reads directly"+"\n"+
		
			      "\t\t"+"-fr\t[out fwdr]" +"\t"+"Output forward read as zipped fasta (Default: "+outFastagzfwd+")"+"\n"+
			      "\t\t"+"-rr\t[out rwdr]" +"\t"+"Output reverse read as zipped fasta (Default: "+outFastagzrev+")"+"\n"+
			      "\t\t"+"-bs\t"+"[BAM out]"   +"\t"+"Read BAM and write output as a single-end BAM (Default: fasta)"+"\n"+
			      "\t\t"+"-bp\t"+"[BAM out]"   +"\t"+"Read BAM and write output as a single-end BAM (Default: fasta)"+"\n"+
			      "\t\t"+"-u"                 +"\t\t\t"+"Produce uncompressed BAM (good for unix pipe)"+"\n"+
			      "\n"+
			      
                              "\t"+"-f\t[seq]" +"\t\t\t"+"Adapter that is observed after the forward read (Default:  "+options_adapter_F_BAM.substr(0,10)+"...)"+"\n"+
                              "\t"+"-s\t[seq]" +"\t\t\t"+"Adapter that is observed after the reverse read (Default:  "+options_adapter_S_BAM.substr(0,10)+"...)"+"\n"+
                              "\t"+"-l\t[length]" +"\t\t"+"Desired read length  (Default:  "+stringify(desiredLength)+")"+"\n"+
			      "\t"+"-name" +"\t\t\t\t"+"Append BAM tags or to deflines if adapters are added (Default:  "+booleanAsString(tagb)+")"+"\n"+
			      "\t"+"-tag\t" +"[tag]\t\t\t"+"Append this string to deflines or BAM tags (Default:  "+booleanAsString(tagb)+")"+"\n"+
			      "\t"+"--seed\t" +"[int]\t\t\t"+"Use [seed] as seed for the random number generator (default random seed each execution)"+"\n"+

                              "");

    if( (argc== 1) ||
        (argc== 2 && string(argv[1]) == "-h") ||
        (argc== 2 && string(argv[1]) == "-help") ||
        (argc== 2 && string(argv[1]) == "--help") ){
        cout<<"Usage:"<<endl;
        cout<<""<<endl;
        cout<<usage<<endl;
        return 1;
    }

    for(int i=1;i<(argc-1);i++){ 
	
	if(string(argv[i]) == "-u"  ){
	    produceUnCompressedBAM=true;
	    continue;
	}

        if(string(argv[i]) == "-arts" ){
            outArt  = string(argv[i+1]);
            i++;
            outArtb = true;
            outArts = true;
            continue;
        }

        if(string(argv[i]) == "-artp" ){
            outArt  = string(argv[i+1]);
            i++;
            outArtb = true;
            outArtp = true;
            continue;
        }

        if(string(argv[i]) == "-bs" ){
            outBAM  = string(argv[i+1]);
            i++;
            outBAMb = true;
            outBAMp = false;
            continue;
        }

        if(string(argv[i]) == "-bp" ){
            outBAM  = string(argv[i+1]);
            i++;
            outBAMb = true;
            outBAMp = true;
            continue;
        }

	if(string(argv[i]) == "-l" ){
	    desiredLength          = destringify<int>(argv[i+1]);
	    i++;
	    continue;
	}

	if(string(argv[i]) == "-f" ){
	    options_adapter_F_BAM          = string(argv[i+1]);
	    i++;
	    continue;
	}

	if(string(argv[i]) == "-s" ){
	    options_adapter_S_BAM          = string(argv[i+1]);
	    i++;
	    continue;
	}

	if(string(argv[i]) == "-fr" ){
	    outFastagzfwd       = string(argv[i+1]);
	    i++;
	    outFastagzb         = true;
	    continue;
	}

	if(string(argv[i]) == "-rr" ){
	    outFastagzrev       = string(argv[i+1]);
	    i++;
	    outFastagzb         = true;
	    continue;
	}

	if(string(argv[i]) == "-name" ){
	    addInName=true;
	    continue;
	}

	if(string(argv[i]) == "-tag" ){
	    tagb=true;
	    tag       = string(argv[i+1]);
	    i++;
	    continue;
	}

	if(string(argv[i]) == "--seed" ){
	    seed=destringify<unsigned int>(argv[i+1]);
	    i++;
	    seedSpecified=true;
	    continue;
	}

        cerr<<"Error: unknown option "<<string(argv[i])<<endl;
        return 1;
    }

    //If the user has specified the seed, use it; otherwise libgab seeds
    //randomDNASeq() from the wall clock on first use.  The padding below asks
    //libgab not to reseed when we have seeded ourselves, by passing callSRAND
    //false, which is how fragSim and deamSim do it too.  libgab used to expose
    //the flag it seeds behind as a global "srandCalled" that a caller could set
    //instead; that was a file-scope static in the header, so every translation
    //unit had its own copy, and libgab 1.1.0 replaced it with an internal
    //ensureSrandSeeded().
    if(seedSpecified){
	srand(   seed );
	srand48( seed );
    }

    if(outFastagzb && outFastagzfwd.empty()){
        cerr<<"Error: need to specify the output forward read "<<endl;
        return 1;
    }

    if(outFastagzb && outBAMb){
        cerr<<"Error: cannot produce both fastq and BAM"<<endl;
        return 1;
    }

    if(outFastagzb && outArtb){
        cerr<<"Error: cannot produce both fastq and ART output"<<endl;
        return 1;
    }

    if(outBAMb && outArtb){
        cerr<<"Error: cannot produce both BAM and ART output"<<endl;
        return 1;
    }

    string infileName = string(argv[argc-1]);

    initTables();

    //Fasta input (FastQParser's semantics, see FastaReader)
    FastaReader fastaIn;

    //Gzipped fasta output (-fr/-rr), in place of two ogzstreams
    GzSink outFastaFgz;
    GzSink outFastaRgz;

    //The ART output goes either to a plain or to a gzipped file depending on
    //the name it was given.
    ofstream   outARTfp;
    PlainSink  outARTplain;
    GzSink     outARTgz;
    bool       outArtGz         = strEndsWith(outArt,".gz");

    //the default output: four lines per fragment on stdout
    PlainSink  outStdout;
    outStdout.attach(&cout,false);

    //If -fr and -rr name the same file, the two gzip streams are written
    //into it at the same time and what ends up there depends on the order in
    //which zlib writes each one out.  That order then has to be the one of the
    //original code, so each record is handed to gzwrite() as soon as it is
    //complete, forward read first.  Nobody should do this; it is only so the
    //output stays the same if somebody does.
    bool sameFastaOutputs = false;

    //Everything written so far goes out to the files and to zlib, as it had
    //with the original endl after every line.  Called before stderr is
    //written to and before an exit on an error.
    auto syncAll = [&](){
	outStdout.sync();
	outFastaFgz.sync();
	outFastaRgz.sync();
	outARTplain.sync();
	outARTgz.sync();
    };

    //BAM
    BamReader reader;
    BamWriter writer;



    //INPUT OUTPUT
    if(outBAMb){

	if ( reader.Open(infileName) ) {
	    SamHeader  myHeader=reader.GetHeader();
	    SamProgram sp;
   
	    string pID          = "adptSim";   
	    string pName        = "adptSim";   
	    string pCommandLine = "";
	    for(int i=0;i<(argc);i++){
		pCommandLine += (string(argv[i])+" ");
	    }

	    putProgramInHeader(&myHeader,pID,pName,pCommandLine,returnGitHubVersion(string(argv[0]),".."));
	    if(produceUnCompressedBAM)  
		writer.SetCompressionMode(BamWriter::Uncompressed); 
	    
	    if( !writer.Open(outBAM,myHeader,reader.GetReferenceData() ) ) {
		cerr << "Could not open output BAM file  "<<outBAM << endl;
		return 1;   
	    }

	}else{
	    cerr << "Could not open input BAM file  "<<infileName<< endl;
	    return 1;   
	}

    }else{
	fastaIn.open(infileName);

	if( outFastagzb){	    
	    if(!outFastaFgz.open(outFastagzfwd)){ cerr<<"Cannot write to file "<<outFastagzfwd<<endl; return 1; }

	    if(!outFastaRgz.open(outFastagzrev)){ cerr<<"Cannot write to file "<<outFastagzrev<<endl; return 1; }

	    struct stat stF,stR;
	    if(outFastagzfwd == outFastagzrev ||
	       (stat(outFastagzfwd.c_str(),&stF)==0 && stat(outFastagzrev.c_str(),&stR)==0 &&
		stF.st_dev==stR.st_dev && stF.st_ino==stR.st_ino)){
		sameFastaOutputs = true;
	    }
	    //each gzip file compressed by a thread of its own (at most two)
	    outFastaFgz.setThreaded(!sameFastaOutputs);
	    outFastaRgz.setThreaded(!sameFastaOutputs);
	}else{
	    if( outArtb){
		if(outArtGz){
		    if(!outARTgz.open(outArt)){ cerr<<"Cannot write to file "<<outArt<<endl; return 1; }
		    outARTgz.setThreaded(true);
		}else{
		    outARTfp.open(outArt.c_str(), ios::out);
		    if(!outARTfp.good()){ cerr<<"Cannot write to file "<<outArt<<endl; return 1; }
		    outARTplain.attach(&outARTfp,outArt=="/dev/null");
		}
	    }
	    //nothing
	}
    }

    //Before libgab's reverseComplement() is called on a sequence that it is
    //known to reject, to print its error and exit as the original did.
    auto failOnInvalid = [&](const string & s){
	syncAll();
	reverseComplement(s);//prints the error and exits
    };

    const bool   callSRAND     = !seedSpecified;
    //seq.substr(0,desiredLength) keeps the first min(desiredLength,size)
    //characters, with desiredLength converted to size_t: a negative length
    //keeps everything
    const size_t keepLength    = size_t(desiredLength);

    string id;
    string seqIn;
    string seqf;
    string seqr;
    string seqrRC;
    string suffix;

    unsigned int   f       = 0;
    while(true){

	bool addedAdapter = false;
	bool addedRandom  = false;

	if(outBAMb){
	    BamAlignment alf;
	    BamAlignment alr;
	    BamAlignment al;

	    if(!reader.GetNextAlignment(al))
		break;
	    string namef = al.Name;
	    string namer = namef;
	    if(!upperAndReverseComplement(al.QueryBases.data(),al.QueryBases.size(),seqf,seqr))
		failOnInvalid(seqf);

	    //forward
	    if(int(seqf.size()) < desiredLength){
		seqf.append(options_adapter_F_BAM);
		addedAdapter=true;
	    }
	    if(keepLength < seqf.size())
		seqf.resize(keepLength);

	    //if even with the adapter does not add up to length, add random seq
	    if(int(seqf.size()) < desiredLength){
		appendRandomDNA(seqf,desiredLength-int(seqf.size()),callSRAND);
		addedRandom=true;
	    }

	    //rev
	    if(int(seqr.size()) < desiredLength){
		seqr.append(options_adapter_S_BAM);
	    }
	    if(keepLength < seqr.size())
		seqr.resize(keepLength);

	    if(int(seqr.size()) < desiredLength){
		appendRandomDNA(seqr,desiredLength-int(seqr.size()),callSRAND);
	    }

            alf.QueryBases  = seqf;
	    alf.Qualities   = string(seqf.size(), '!');
            alr.QueryBases  = seqr;
	    alr.Qualities   = string(seqr.size(), '!');

	    alf.Name        = namef;
	    alr.Name        = namer;
	    
	    if(!outBAMp){
		alf.AlignmentFlag =  flagSingleReads;
	    }else{
		alf.AlignmentFlag =  flagFirstPair  ;
		alr.AlignmentFlag =  flagSecondPair ;
	    }

            if(addInName || tagb){
		string toaddtag="";
		if(addInName){
		    if(addedAdapter)
			toaddtag=toaddtag+"AD";	    
		    if(addedRandom)
			toaddtag=toaddtag+",RD";
		}

		if(tagb){
		    toaddtag=toaddtag+tag;	    
		}
		
                if(!alf.AddTag("XA", "Z",toaddtag) ) {
                    cerr<<"Internal error, cannot add tag to BAM alignment "<<alf.Name<<endl; 
                    return 1; 
                }

                if(!alr.AddTag("XA", "Z",toaddtag) ) {
                    cerr<<"Internal error, cannot add tag to BAM alignment "<<alr.Name<<endl; 
                    return 1; 
                }

            }
	    //add data and tags
	    
            writer.SaveAlignment(alf);
	    if(outBAMp)
		writer.SaveAlignment(alr);

	}else{//fasta
	    if(!fastaIn.next(id,seqIn,syncAll))
		break;

	    if(!upperAndReverseComplement(seqIn.data(),seqIn.size(),seqf,seqr))
		failOnInvalid(seqf);

	    //forward
	    if(int(seqf.size()) < desiredLength){
		seqf.append(options_adapter_F_BAM);
		addedAdapter=true;
	    }
	    if(keepLength < seqf.size())
		seqf.resize(keepLength);

	    //if even with the adapter does not add up to length, add random seq
	    if(int(seqf.size()) < desiredLength){
		appendRandomDNA(seqf,desiredLength-int(seqf.size()),callSRAND);
		addedRandom=true;
	    }

	    //rev
	    if(int(seqr.size()) < desiredLength){
		seqr.append(options_adapter_S_BAM);
	    }
	    if(keepLength < seqr.size())
		seqr.resize(keepLength);

	    if(int(seqr.size()) < desiredLength){
		appendRandomDNA(seqr,desiredLength-int(seqr.size()),callSRAND);
	    }

	    //The forward name is the defline, the reverse one the defline and
	    //"_r"; both get the same suffix.
	    suffix.clear();
	    if(addInName){
		if(addedAdapter)
		    suffix.append("_adpt");
		if(addedRandom)
		    suffix.append("_rand");
	    }
	    if(tagb){
		suffix.append(tag);
	    }

	    if(outFastagzb){
		outFastaFgz.put(id);     outFastaFgz.put(suffix);     outFastaFgz.put('\n');
		outFastaFgz.put(seqf);   outFastaFgz.put('\n');
		if(sameFastaOutputs) outFastaFgz.sync();
		outFastaRgz.put(id);     outFastaRgz.put("_r",2);     outFastaRgz.put(suffix); outFastaRgz.put('\n');
		outFastaRgz.put(seqr);   outFastaRgz.put('\n');
		if(sameFastaOutputs) outFastaRgz.sync();
		outFastaFgz.endRecord();
		outFastaRgz.endRecord();
	    }else{
		if(outArtb){
		    if(outArtGz){
			if(outArts){
			    outARTgz.put(id); outARTgz.put(suffix); outARTgz.put('\n');
			    outARTgz.put(seqf); outARTgz.put('\n');
			}
			if(outArtp){
			    if(!fastReverseComplement(seqr,seqrRC))
				failOnInvalid(seqr);
			    outARTgz.put(id); outARTgz.put(suffix); outARTgz.put('\n');
			    outARTgz.put(seqf); outARTgz.put(seqrRC); outARTgz.put('\n');
			}
			outARTgz.endRecord();
		    }else{
			if(outArts){
			    outARTplain.put(id); outARTplain.put(suffix); outARTplain.put('\n');
			    outARTplain.put(seqf); outARTplain.put('\n');
			}
			if(outArtp){
			    if(!fastReverseComplement(seqr,seqrRC))
				failOnInvalid(seqr);
			    outARTplain.put(id); outARTplain.put(suffix); outARTplain.put('\n');
			    outARTplain.put(seqf); outARTplain.put(seqrRC); outARTplain.put('\n');
			}
			outARTplain.endRecord();
		    }
		}else{
		    outStdout.put(id); outStdout.put(suffix); outStdout.put('\n');
		    outStdout.put(seqf); outStdout.put('\n');
		    outStdout.put(id); outStdout.put("_r",2); outStdout.put(suffix); outStdout.put('\n');
		    outStdout.put(seqr); outStdout.put('\n');
		    outStdout.endRecord();
		}
		
	    }
	}

	if(f%100000 == 0 && f!=0){
	    syncAll();
	    cerr<<"Produced "<<thousandSeparator(f)<<endl;
	}
	f++;
	
       
    }

    outStdout.sync();

    if(outFastagzb){
        outFastaFgz.close();
        outFastaRgz.close();
    }
    
    if(outBAMb){
        reader.Close();
        writer.Close();
    }

    if( outArtb){
	if(outArtGz){
	    outARTgz.close();
	}else{
	    outARTplain.sync();
	    outARTfp.close();
	}
    }

    fastaIn.close();

    cerr<<"Program "<<argv[0]<<" terminated succesfully, wrote "<<f<<" sequences"<<endl;



    return 0;
}

