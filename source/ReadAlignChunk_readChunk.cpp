#include "ReadAlignChunk.h"
#include "ThreadControl.h"
#include "ErrorWarning.h"
#include "SequenceFuns.h"
#include "GlobalVariables.h"
#include "SeedDiagnostics.h"
#include <chrono>
#include <algorithm>
#include <cstring>
#include <string_view>
#include "ChunkInputPrefetcher.h"
using namespace std;
inline uint64 fastqReadOneLine(ifstream&,char*);
inline void removeStringEndControl(string&);

namespace {
// Lines of a read file straight from its stream buffer's get area. A call returns false,
// having consumed nothing, unless the whole line ('\n' included) is already buffered and
// the stream is good; the caller then makes the original istream call. So every result is
// the one the istream call would give, and only lines that cross a buffer refill go the
// slow way.
struct BufferedLine : std::streambuf {
    static bool find(std::istream& in, size_t limit, const char*& begin, size_t& length) {
        if (!in.good()) return false;
        std::streambuf* b=in.rdbuf();
        char* g=(b->*(&BufferedLine::gptr))();
        char* e=(b->*(&BufferedLine::egptr))();
        if (!g || g>=e) return false;
        const void* nl=std::memchr(g,'\n',std::min<size_t>(size_t(e-g),limit));
        if (!nl) return false;
        begin=g; length=size_t(static_cast<const char*>(nl)-g);
        return true;
    }
    static void consume(std::istream& in, size_t n) {
        std::streambuf* b=in.rdbuf();
        (b->*(&BufferedLine::gbump))(static_cast<int>(n));
    }
};
inline bool isFormattedSpace(char c) {return c==' '||c=='\t'||c=='\n'||c=='\v'||c=='\f'||c=='\r';}
bool fastHeader(std::istream& in, std::string& word, std::string& rest) {
    const char* p; size_t n;
    if (!BufferedLine::find(in,size_t(-1),p,n) || n==0 || isFormattedSpace(p[0])) return false;
    size_t w=1;
    while (w<n && !isFormattedSpace(p[w])) ++w;
    word.assign(p,w); rest.assign(p+w,n-w);
    BufferedLine::consume(in,n+1);
    return true;
}
bool fastGetline(std::istream& in, std::string& line) {
    const char* p; size_t n;
    if (!BufferedLine::find(in,size_t(-1),p,n)) return false;
    line.assign(p,n);
    BufferedLine::consume(in,n+1);
    return true;
}
bool fastIgnoreLine(std::istream& in, std::streamsize count) {
    const char* p; size_t n;
    if (count<1 || !BufferedLine::find(in,size_t(count),p,n)) return false;
    BufferedLine::consume(in,n+1);
    return true;
}
struct InputLock {
    std::lock_guard<std::mutex> lock{g_threadChunks.mutexInRead};
};

bool skipBlankLines(std::istream& in) {
    while (in.good()) {
        const int c=in.peek();
        if (c!=' ' && c!='\t' && c!='\r' && c!='\n') return true;
        string line;
        getline(in,line);
        if (line.find_first_not_of(" \t\r")!=string::npos) return false;
    }
    return true;
}

// A read name without its leading @ and one mate suffix: /N or _N, .RN, or .N when another '.'
// comes before it (SRR1.5.1, not SRR1.1, where the number is the read's); N is one digit.
std::string_view mateName(std::string_view name) {
    if (!name.empty() && (name[0]=='@' || name[0]=='>')) name.remove_prefix(1);
    const size_t n=name.size();
    if (n>=2 && name[n-1]>='0' && name[n-1]<='9') {
        const char sep=name[n-2];
        if (sep=='/' || sep=='_') return name.substr(0,n-2);
        if (sep=='R' && n>=3 && name[n-3]=='.') return name.substr(0,n-3);
        if (sep=='.' && name.substr(0,n-2).find('.')!=std::string_view::npos) return name.substr(0,n-2);
    }
    return name;
}

void checkMateNames(Parameters& P, const string& name1, std::string_view nameN, uint64 imate) {
    if (mateName(name1)==mateName(nameN)) return;
    ostringstream errOut;
    errOut << ERROR_OUT <<" EXITING because of FATAL ERROR in input reads: the names of mate 1 and mate " << imate+1
           << " of read # " << P.iReadAll << " differ:\n" << name1 << "   vs   " << nameN << '\n'
           << "SOLUTION: give the files of each mate in the same order, holding the same reads in the same order."
           << " Names may differ only by a mate suffix: /1 /2, _1 _2, .R1 .R2, or .1 .2 after another '.'\n";
    exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
}

// Blank lines may only end a file. Returns true at the end of the input, false when the
// next file's FILE marker follows.
bool skipBlankLinesAtFileEnd(Parameters& P) {
    for (uint64 imate=0; imate<P.readNends; imate++) {
        std::istream& in=P.inOut->readIn[imate];
        const bool blankOnly=skipBlankLines(in);
        const int next=in.peek();
        if (!blankOnly || (next!=EOF && next!='F')) {
            ostringstream errOut;
            errOut << ERROR_OUT <<" EXITING because of FATAL ERROR in input reads: a blank line is followed by more reads in read file "
                   << P.readFiles.names.at(imate).at(P.readFilesIndex) << '\n'
                   << "SOLUTION: remove the blank lines from the file. Only the end of a file may hold blank lines.\n";
            exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
        };
    };
    return !P.inOut->readIn[0].good() || P.inOut->readIn[0].peek()==EOF;
}
}

namespace {
using ChunkSizes = std::array<uint64,MAX_N_MATES>;

void readSamRecord(Parameters& P,char** chunkIn,ChunkSizes& chunkInSizeBytesTotal,bool& newFile) {
    string str1;
    P.inOut->readIn[0] >> str1;
    if (str1=="FILE") {
        newFile=true;
    } else {
        P.iReadAll++;

        uint64 flag1;
        P.inOut->readIn[0] >> flag1;
        uint64 imate1=0;
        for (uint64 imate=0;imate<P.readNmates;imate++) {
            if (imate>0) {
                string str2;
                uint64 flag2;
                P.inOut->readIn[0] >> str2;
                P.inOut->readIn[0] >> flag2;

                if ( str1 != str2 ) {
                    ostringstream errOut;
                    errOut << ERROR_OUT <<" EXITING because of FATAL ERROR in input BAM file: the consecutive lines in paired-end BAM have different read IDs:\n"
                           << str1 <<"   vs   "<< str2 << '\n'
                           << "\n SOLUTION: fix BAM file formatting. Paired-end reads should be always consecutive lines, with exactly 2 lines per paired-end read" ;
                    exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
                };

                if (! ( ((flag1 & 0x40) && (flag2 & 0x80)) || ((flag2 & 0x40) && (flag1 & 0x80)) ) ) {
                    ostringstream errOut;
                    errOut << ERROR_OUT <<" EXITING because of FATAL ERROR in input BAM file: the consecutive lines in paired-end BAM have wrong mate FLAG bits:\n"
                           << str1 <<"   "<< flag1 <<"   vs   "<< str2 <<"   "<< flag2 << '\n'
                           << "\n SOLUTION: fix BAM file formatting. Paired-end reads should be always consecutive lines, with exactly 2 lines per paired-end read."
                           << " Mate1 should have 0x40 bit set in the FLAG, Mate2 should have 0x80 bit set in the FLAG";
                    exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
                };

                str1 = str2;
                flag1 = flag2;
            };
            char passFilterIllumina=(flag1 & 0x800 ? 'Y' : 'N');

            if (imate==1) {
                imate1=1-imate1;
            } else if (P.readNmates==2 && (flag1 & 0x80)) {
                imate1=1;
            } else {
                imate1=0;
            };

            if (P.outSAMreadID=="Number") {
                chunkInSizeBytesTotal[imate1] += snprintf(chunkIn[imate1] + chunkInSizeBytesTotal[imate1], P.chunkInSizeBytesArray - chunkInSizeBytesTotal[imate1], "@%llu", P.iReadAll);
            } else {
                chunkInSizeBytesTotal[imate1] += snprintf(chunkIn[imate1] + chunkInSizeBytesTotal[imate1], P.chunkInSizeBytesArray - chunkInSizeBytesTotal[imate1], "@%s", str1.c_str());
            };

            chunkInSizeBytesTotal[imate1] += snprintf(chunkIn[imate1] + chunkInSizeBytesTotal[imate1], P.chunkInSizeBytesArray - chunkInSizeBytesTotal[imate1], " %llu %c %i", P.iReadAll, passFilterIllumina, P.readFilesIndex);

            string dummy;
            for (int ii=3; ii<=9; ii++)
                P.inOut->readIn[0] >> dummy;

            string seq1,qual1;
            P.inOut->readIn[0]  >> seq1 >> qual1;
            if (flag1 & 0x10) {
                revComplementNucleotides(seq1);
                reverse(qual1.begin(),qual1.end());
            };

            string attrs;
            getline(P.inOut->readIn[0], attrs);
            chunkInSizeBytesTotal[imate1] += snprintf(chunkIn[imate1] + chunkInSizeBytesTotal[imate1], P.chunkInSizeBytesArray - chunkInSizeBytesTotal[imate1], "%s\n%s\n+\n%s\n", attrs.c_str(), seq1.c_str(), qual1.c_str());
        };
    };
}

void copyFastqReadID(Parameters& P,char** chunkIn,ChunkSizes& chunkInSizeBytesTotal,std::vector<std::string>& headerExtra) {
    string readID;
    const bool headerParsed=fastHeader(P.inOut->readIn[0], readID, headerExtra[0]);
    if (!headerParsed) P.inOut->readIn[0] >> readID;
    removeStringEndControl(readID);
    string readName1;
    if (P.readNends>1) readName1=readID;
    if (P.outSAMreadIDnumber) {
        readID="@"+to_string(P.iReadAll);
    };
    if (!headerParsed) getline(P.inOut->readIn[0], headerExtra[0]);
    removeStringEndControl(headerExtra[0]);
    for (uint64 imate=1; imate<P.readNends; imate++) {
        if (!fastGetline(P.inOut->readIn[imate], headerExtra[imate]))
            getline(P.inOut->readIn[imate], headerExtra[imate]);
        removeStringEndControl(headerExtra[imate]);
        const size_t comment = headerExtra[imate].find_first_of(" \t");
        checkMateNames(P, readName1, std::string_view(headerExtra[imate]).substr(0, comment), imate);
        if (comment == string::npos) headerExtra[imate].clear();
        else headerExtra[imate].erase(0, comment);
    }
    char passFilterIllumina='N';
    if (!headerExtra[0].empty()) {
        const size_t field2 = headerExtra[0].find_first_not_of(" \t");
        if (field2 != string::npos && headerExtra[0].size()-field2>=4 &&
            headerExtra[0][field2+1]==':' && headerExtra[0][field2+2]=='Y' && headerExtra[0][field2+3]==':' )
            passFilterIllumina='Y';
    };

    readID += ' '+ to_string(P.iReadAll)+' '+passFilterIllumina+' '+to_string(P.readFilesIndex);

    for (uint64 imate=0; imate<P.readNends; imate++) {
        if (readID.size() + headerExtra[imate].size() >= DEF_readNameLengthMax)
            exitWithError("EXITING: FASTQ header including comment is too long\n", std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
        chunkInSizeBytesTotal[imate] += readID.copy(chunkIn[imate] + chunkInSizeBytesTotal[imate], readID.size(),0);
        chunkInSizeBytesTotal[imate] += headerExtra[imate].copy(chunkIn[imate] + chunkInSizeBytesTotal[imate], headerExtra[imate].size(),0);
        chunkInSizeBytesTotal[imate]++;
        chunkIn[imate][chunkInSizeBytesTotal[imate]-1]='\n';
    };
}

void copyFastqBodies(Parameters& P,char** chunkIn,ChunkSizes& chunkInSizeBytesTotal) {
    for (uint64 imate=0; imate<P.readNends; imate++) {
        if (P.outFilterBySJoutStage == 2)
            chunkInSizeBytesTotal[imate] += fastqReadOneLine(P.inOut->readIn[imate], chunkIn[imate] + chunkInSizeBytesTotal[imate]);
        chunkInSizeBytesTotal[imate] += fastqReadOneLine(P.inOut->readIn[imate], chunkIn[imate] + chunkInSizeBytesTotal[imate]);
        if (!fastIgnoreLine(P.inOut->readIn[imate], DEF_readNameSeqLengthMax))
            P.inOut->readIn[imate].ignore(DEF_readNameSeqLengthMax, '\n');
        chunkIn[imate][chunkInSizeBytesTotal[imate]] = '+';
        chunkIn[imate][chunkInSizeBytesTotal[imate]+1] = '\n';
        chunkInSizeBytesTotal[imate] += 2;
        uint64 lenIn = fastqReadOneLine(P.inOut->readIn[imate], chunkIn[imate] + chunkInSizeBytesTotal[imate]);
        chunkInSizeBytesTotal[imate] += lenIn;
    };
}

void readFastaRecord(Parameters& P,char** chunkIn,ChunkSizes& chunkInSizeBytesTotal) {
    for (uint64 imate=0; imate<P.readNends; imate++) {
        if (P.outFilterBySJoutStage!=2) {

            if (P.outSAMreadID=="Number") {
                chunkInSizeBytesTotal[imate] += snprintf(chunkIn[imate] + chunkInSizeBytesTotal[imate], P.chunkInSizeBytesArray - chunkInSizeBytesTotal[imate], ">%llu", P.iReadAll);
            } else {
                string fastaReadID;
                P.inOut->readIn[imate] >> fastaReadID;
                if (fastaReadID.size() + 64 >= DEF_readNameLengthMax)
                    exitWithError("EXITING: FASTA header is too long\n", std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
                chunkInSizeBytesTotal[imate] += fastaReadID.copy(
                    chunkIn[imate] + chunkInSizeBytesTotal[imate], fastaReadID.size());
            };

            P.inOut->readIn[imate].ignore(DEF_readNameSeqLengthMax,'\n');

            chunkInSizeBytesTotal[imate] += snprintf(chunkIn[imate] + chunkInSizeBytesTotal[imate], P.chunkInSizeBytesArray - chunkInSizeBytesTotal[imate], " %llu %c %i \n", P.iReadAll, 'N', P.readFilesIndex);
        };

        char nextChar=P.inOut->readIn[imate].peek();
        while (nextChar!='@' && nextChar!='>' && nextChar!=' ' && nextChar!='\n' && P.inOut->readIn[imate].good()) {
            P.inOut->readIn[imate].getline(chunkIn[imate] + chunkInSizeBytesTotal[imate], DEF_readSeqLengthMax + 1 );
            if (P.inOut->readIn[imate].gcount()<2)
                break;

            chunkInSizeBytesTotal[imate] += P.inOut->readIn[imate].gcount()-1;
            if ( int(chunkIn[imate][chunkInSizeBytesTotal[imate]-1]) < 33) {
                chunkInSizeBytesTotal[imate]--;
            };

            nextChar=P.inOut->readIn[imate].peek();
        };
        chunkIn[imate][chunkInSizeBytesTotal[imate]]='\n';
        chunkInSizeBytesTotal[imate] ++;
    };
}

// a line that is not a read: it must be the FILE marker of the next input file
void readFileMarker(Parameters& P,bool& newFile) {
    string word1;
    P.inOut->readIn[0] >> word1;
    if (word1=="FILE") {
        newFile=true;
    } else {
        ostringstream errOut;
        string str1;
        std::getline(P.inOut->readIn[0], str1);
        errOut << ERROR_OUT <<" EXITING because of FATAL ERROR in input reads: wrong read ID line format: the read ID lines should start with @ or > \n";
        errOut << "Offending line for read # " << P.iReadAll+1 << "\n" << word1 <<" "<< str1 << "\n";
        errOut << "SOLUTION: verify and correct the input read files\n";
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
    };
}

void startNextReadFile(Parameters& P,bool& newFile) {
    P.inOut->readIn[0] >> P.readFilesIndex;
    std::lock_guard<std::recursive_mutex> logLock(g_threadChunks.mutexLogMain);
    P.inOut->logMain << "Starting to map file # " << P.readFilesIndex<<"\n";
    for (uint64 imate=0; imate<P.readFiles.names.size(); imate++) {
        P.inOut->logMain << "mate " <<imate+1 <<":   "<<P.readFiles.names.at(imate).at(P.readFilesIndex) <<"\n";
        if (imate>0) skipBlankLines(P.inOut->readIn[imate]);
        P.inOut->readIn[imate].ignore(numeric_limits<streamsize>::max(),'\n');
    };
    P.inOut->logMain<<flush;
    newFile=false;
}

void finishInputChunk(Parameters& P,char** chunkIn,const ChunkSizes& chunkInSizeBytesTotal,bool& noReadsLeft,uint64& iChunkIn) {
    if (chunkInSizeBytesTotal[0]==0) {
        noReadsLeft=true;
        iChunkIn=g_threadChunks.chunkInN;
        g_threadChunks.chunkInN++;
    } else {
        noReadsLeft=false;
        iChunkIn=g_threadChunks.chunkInN;
        g_threadChunks.chunkInN++;
    };

    for (uint64 imate=0; imate<P.readNends; imate++)
        chunkIn[imate][chunkInSizeBytesTotal[imate]]='\n';
}
}

// Reads the next chunk of input reads into chunkIn; the caller holds the input lock.
void fillInputChunk(Parameters& P,char** chunkIn,std::array<uint64,MAX_N_MATES>& chunkInSizeBytesTotal,
                    std::vector<std::string>& headerExtra,bool& newFile,int iThread,bool& noReadsLeft,uint64& iChunkIn) {
    chunkInSizeBytesTotal={0,0};

    while (chunkInSizeBytesTotal[0] < P.chunkInSizeBytes && chunkInSizeBytesTotal[1] < P.chunkInSizeBytes && P.inOut->readIn[0].good() && P.inOut->readIn[1].good()) {
        char nextChar=P.inOut->readIn[0].peek();
        if (P.iReadAll==P.readMapNumber) {
            break;

        } else if (P.readFiles.typeN==10 && P.inOut->readIn[0].good() && P.outFilterBySJoutStage!=2) {
            if (nextChar=='@') {
                P.inOut->readIn[0].ignore(DEF_readNameSeqLengthMax,'\n');
                continue;
            };
            readSamRecord(P,chunkIn,chunkInSizeBytesTotal,newFile);

        } else if (nextChar=='@') {
            P.iReadAll++;
            if (P.outFilterBySJoutStage!=2) {
                copyFastqReadID(P,chunkIn,chunkInSizeBytesTotal,headerExtra);
            };
            copyFastqBodies(P,chunkIn,chunkInSizeBytesTotal);

        } else if (nextChar=='>') {
            P.iReadAll++;
            readFastaRecord(P,chunkIn,chunkInSizeBytesTotal);

        } else if (nextChar==' ' || nextChar=='\t' || nextChar=='\r' || nextChar=='\n' || !P.inOut->readIn[0].good()) {
            if (skipBlankLinesAtFileEnd(P)) {
                std::lock_guard<std::recursive_mutex> logLock(g_threadChunks.mutexLogMain);
                P.inOut->logMain << "Thread #" <<iThread <<" end of input stream, nextChar="<<int(nextChar) <<endl;
                break;
            };
            continue;
        } else {
            readFileMarker(P,newFile);
        };

        if (newFile) {
            startNextReadFile(P,newFile);
        };
    };
    finishInputChunk(P,chunkIn,chunkInSizeBytesTotal,noReadsLeft,iChunkIn);
}

void ReadAlignChunk::readChunk() {
        if (P.outFilterBySJoutStage<2 && P.inOut->chunkInputPrefetcher) {
            P.inOut->chunkInputPrefetcher->take(inputStorage,chunkInSizeBytesTotal,noReadsLeft,iChunkIn);
            for (uint64 imate=0; imate<P.readNends; imate++) chunkIn[imate]=inputStorage[imate].get();
        } else if (P.outFilterBySJoutStage<2) {

            #ifdef STAR_CAPTURE_SEEDS
            const auto lockRequested=std::chrono::steady_clock::now();
            #endif
            InputLock lock;
            const auto heldSince=std::chrono::steady_clock::now();
            struct HeldTimer {double& s; std::chrono::steady_clock::time_point t; ~HeldTimer(){s+=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();}} held{inputLockHeldSeconds,heldSince};
            #ifdef STAR_CAPTURE_SEEDS
            const auto lockAcquired=std::chrono::steady_clock::now();
            if (P.runThreadN>1) if(auto* w=seedTrace::worker()) {
                w->inputLockWaitNs+=std::chrono::duration_cast<std::chrono::nanoseconds>(lockAcquired-lockRequested).count();
                ++w->inputLockChunks;
            }
            #endif

            fillInputChunk(P,chunkIn,chunkInSizeBytesTotal,headerExtra,newFile,iThread,noReadsLeft,iChunkIn);

            #ifdef STAR_CAPTURE_SEEDS
            if (P.runThreadN>1) if(auto* w=seedTrace::worker())
                w->inputLockHeldNs+=std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-lockAcquired).count();
            #endif

        } else {
            noReadsLeft=true;
            for (uint64 imate=0; imate<P.readNends; imate++) {
                RA->chunkOutFilterBySJoutFiles[imate].flush();
                RA->chunkOutFilterBySJoutFiles[imate].seekg(0,ios::beg);
                RA->readInStream[imate]=& RA->chunkOutFilterBySJoutFiles[imate];
            };
        };

}

inline uint64 fastqReadOneLine(ifstream &streamIn, char *arrIn)
{
    uint64 lenIn;
    const char* line; size_t n;
    if (BufferedLine::find(streamIn, DEF_readNameSeqLengthMax, line, n)) {
        std::memcpy(arrIn, line, n); arrIn[n]=0;
        BufferedLine::consume(streamIn, n+1);
        lenIn = n+1;
    } else {
        streamIn.getline(arrIn, DEF_readNameSeqLengthMax+1 );
        lenIn = streamIn.gcount();
    };

    if (lenIn < 2) {
        // Empty line (1) or end of input (0): store nothing, arrIn[-1] must not be touched.
        return 0;
    };

    if ( int(arrIn[lenIn-2]) < 33) {
        --lenIn;
    };

    arrIn[lenIn-1]='\n';
    return lenIn;
};

inline void removeStringEndControl(string &str)
{
    if (!str.empty() && int(str.back())<33)
        str.pop_back();
};
