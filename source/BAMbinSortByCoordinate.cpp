#include "BAMbinSortByCoordinate.h"
#include "ErrorWarning.h"
#include "serviceFuns.cpp"
#include "BAMfunctions.h"
#include "unaligned.h"
#include "bamEndian.h"
#include "SequenceFuns.h"
#include "uninitArray.h"
using namespace std;
void BAMbinSortByCoordinate(uint32 iBin, uint64 binN, uint64 binS, uint64 nThreads, string dirBAMsort, Parameters &P, Genome &genome, Solo &solo) {

    if (binS==0) return; //nothing to do for empty bins
    //allocate arrays
    auto bamInStorage=makeUninitArray<char>(binS+1);
    auto startPosStorage=makeUninitArray<uint64>(binN*3);
    char *bamIn=bamInStorage.get();
    uint64 *startPos=startPosStorage.get();

    uint64 bamInBytes=0;
    //load all aligns
    for (uint64 it=0; it<nThreads; it++) {
        string bamInFile=dirBAMsort+to_string(it)+"/"+to_string((uint64) iBin);
        ifstream bamInStream;
        bamInStream.open(bamInFile.c_str(),std::ios::binary | std::ios::ate);//open at the end to get file size
        int64 s1=bamInStream.tellg();
        if (s1>0)         {
            bamInStream.seekg(std::ios::beg);
            bamInStream.read(bamIn+bamInBytes,s1);//read the whole file
        } else if (s1<0) {
            ostringstream errOut;
            errOut << "EXITING because of FATAL ERROR: failed reading from temporary file: " << dirBAMsort+to_string(it)+"/"+to_string((uint64) iBin);
            exitWithError(errOut.str(),std::cerr, P.inOut->logMain, 1, P);
        };
        bamInBytes += bamInStream.gcount();
        bamInStream.close();
        remove(bamInFile.c_str());
    };
    if (bamInBytes!=binS) {
        ostringstream errOut;
        errOut << "EXITING because of FATAL ERROR: number of bytes expected from the BAM bin does not agree with the actual size on disk: ";
        errOut << "Expected bin size=" <<binS <<" ; size on disk="<< bamInBytes <<" ; bin number="<< iBin <<"\n";
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, 1, P);
    };

    //extract coordinates

    for (uint64 ib=0,ia=0;ia<binN;ia++) {
        uint32 bamIn32[3];
        std::memcpy(bamIn32, bamIn+ib, sizeof(bamIn32));
        startPos[ia*3]  =( ((uint64) bamIn32[1]) << 32) | ( (uint64)bamIn32[2] );
        startPos[ia*3+2]=ib;
        ib+=bamIn32[0]+sizeof(uint32);//note that size of the BAM record does not include the size record itself
        startPos[ia*3+1]=loadUnaligned<uint64>(bamIn+ib); //read order
        ib+=sizeof(uint64);
    };

    //sort
    qsort((void*) startPos, binN, sizeof(uint64)*3, funCompareArrays<uint64,3>);

    BGZF *bgzfBin;
    bgzfBin=bgzf_open((dirBAMsort+"/b"+to_string((uint64) iBin)).c_str(),("w"+to_string((long long) P.output.bamCompression)).c_str());
    if (bgzfBin==NULL) {
        ostringstream errOut;
        errOut <<"EXITING because of fatal ERROR: could not open temporary bam file: " << dirBAMsort+"/b"+to_string((uint64) iBin) << "\n";
        errOut <<"SOLUTION: check that the disk is not full, increase the max number of open files with Linux command ulimit -n before running STAR";
        exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_FILE_OPEN, P);
    };

    if (!outBAMwriteHeader(bgzfBin,P.samHeaderSortedCoord,genome.chrNameAll,genome.chrLengthAll))
        exitBAMwriteError("temporary sorted BAM file " + dirBAMsort+"/b"+to_string((uint64) iBin), P);
    //send ordered aligns to bgzf one-by-one
    char bam1[BAM_ATTR_MaxSize];//temp array
    for (uint64 ia=0;ia<binN;ia++) {
        char* bam0=bamIn+startPos[ia*3+2];
        uint32 size0=loadUnaligned<uint32>(bam0)+sizeof(uint32);
        
        if (solo.pSolo.samAttrYes)
            solo.soloFeat[solo.pSolo.featureInd[solo.pSolo.samAttrFeature]]->addBAMtags(bam0,size0,bam1);
        
        if (bamWriteNativeRecords(bgzfBin, bam0, size0) != size0)
            exitWithError("EXITING: sorted BAM output write error", std::cerr, P.inOut->logMain, EXIT_CODE_FILE_WRITE, P);
    };

    const int flushStatus=bgzf_flush(bgzfBin);
    const int closeStatus=bgzf_close(bgzfBin);
    if (flushStatus!=0 || closeStatus!=0)
        exitBAMwriteError("temporary sorted BAM file " + dirBAMsort+"/b"+to_string((uint64) iBin), P);
};
