#include "ReadAlign.h"
#include "readLoad.h"
#include "readBarcodeLoad.h"
#include "SequenceFuns.h"
#include "ErrorWarning.h"
#include <chrono>
#include "GlobalVariables.h"
using namespace std;
int ReadAlign::oneRead() {
    if(loadRead()<0) return -1;
    return alignLoadedRead();
}

int ReadAlign::loadRead() {

    std::vector<int> readStatus(P.readNends);

    for (uint32 im=0; im<P.readNends; im++) {
        readStatus[im] = readLoad(*(readInStream[im]), P, readLength[im], readLengthOriginal[im], readNameMates[im], Read0[im], Read1[im], Qual0[im], clipMates[im], iReadAll, readFilesIndex, readFilter, readNameExtra[im]);
        if (readStatus[im] != readStatus[0]) {
            ostringstream errOut;
            errOut << "EXITING because of FATAL ERROR: read files are not consistent, reached the end of the one before the other one\n";
            errOut << "SOLUTION: Check you your input files: they may be corrupted\n";
            exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
        };
    };

    if (readStatus[0]==-1) {
        return -1;
    };    
    
    if (P.outFilterBySJoutStage != 2) {
        for (uint32 im=0; im<P.readNmates; im++) {
            for (uint64 ix=clipMates[im][0].clippedN; ix<readLengthOriginal[im]-clipMates[im][1].clippedN; ix++) {
                qualHist[im][(uint8)Qual0[im][ix]]++;
            };
        };
    };
    
    if (P.readNmates==2) {
        Lread=readLength[0]+readLength[1]+1;
        readLengthPairOriginal=readLengthOriginal[0]+readLengthOriginal[1]+1;
        if (Lread>DEF_readSeqLengthMax) {
            ostringstream errOut;
            errOut << "EXITING because of FATAL ERROR in reads input: Lread of the pair = " << Lread << "   while DEF_readSeqLengthMax=" << DEF_readSeqLengthMax <<endl;
            errOut << "Read Name="<<readNameMates[0]<<endl;
            errOut << "SOLUTION: increase DEF_readSeqLengthMax in IncludeDefine.h and re-compile STAR"<<endl<<flush;
            exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
        };

        Read1[0][readLength[0]]=MARK_FRAG_SPACER_BASE;
        
        complementSeqNumbers(Read1[1],Read1[0]+readLength[0]+1,readLength[1]);
        for (uint64 ii=0;ii<readLength[1]/2;ii++) {
            swap(Read1[0][Lread-ii-1],Read1[0][ii+readLength[0]+1]);
        };

    } else {

        if (readStatus[0]==-1) {
            return -1;
        };

        Lread=readLength[0];
        readLengthPairOriginal=readLengthOriginal[0];
        readLength[1]=0;

    };
      
    readFileType=readStatus[0];

    complementSeqNumbers(Read1[0],Read1[1],Lread);
    for (uint64 ii=0;ii<Lread;ii++) {
        Read1[2][Lread-ii-1]=Read1[1][ii];
    };

    statsRA.readN++;
    statsRA.readBases += readLength[0]+readLength[1];

    outFilterMismatchNmaxTotal=min(P.alignFilter.mismatchMax, (uint64) (P.alignFilter.mismatchOverReadLengthMax*(readLength[0]+readLength[1])));

    return 0;
}

int ReadAlign::alignLoadedRead() {
    using PhaseClock=std::chrono::steady_clock;
    auto phaseTick=PhaseClock::now();
    auto phaseLap=[&](AlignPhase k){auto n=PhaseClock::now(); alignPhaseSeconds[k]+=std::chrono::duration<double>(n-phaseTick).count(); phaseTick=n;};
    if (P.pGe.gType==101) {
        mapOneReadSpliceGraph();
    } else {
        mapOneRead();
    };
    if (stitchCollect) {phaseLap(AlignPhase::collectMap); return 0;}
    phaseLap(AlignPhase::map);

    peOverlapMergeMap();

    multMapSelect();

    mappedFilter();

    transformGenome();
    phaseLap(AlignPhase::select);

    if (!peOv.yes) {
        chimericDetection();
    };
    phaseLap(AlignPhase::chimeric);

    if (P.pCh.out.bam && chimRecord) {//chimeric alignment was recorded in main BAM files, and it contains the representative portion, so non-chimeric aligmnent is not output
        return 0;
    };

    waspMap();

    #ifdef OFF_BEFORE_OUTPUT
        #warning OFF_BEFORE_OUTPUT
        return 0;
    #endif

    outputAlignments();
    phaseLap(AlignPhase::output);

    {
    #ifdef DEBUG_OutputLastRead
        lastReadStream.seekp(ios::beg);
        lastReadStream << iReadAll <<" "<< readName <<endl;
    #endif
    };

    return 0;

};


