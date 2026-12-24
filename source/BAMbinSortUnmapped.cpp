#include "BAMbinSortUnmapped.h"
#include "ErrorWarning.h"
#include "BAMfunctions.h"
#include "unaligned.h"
#include "bamEndian.h"
#include "uninitArray.h"
using namespace std;
void BAMbinSortUnmapped(uint32 iBin, uint64 nThreads, string dirBAMsort, Parameters &P, Genome &genome, Solo &solo) {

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


    vector<string> bamInFile;
    std::map <uint64,uint64> startPos;

    for (uint64 it=0; it<nThreads; it++) {
        bamInFile.push_back(dirBAMsort+to_string(it)+"/"+to_string((uint64) iBin));
        bamInFile.push_back(dirBAMsort+to_string(it)+"/"+to_string((uint64) iBin)+".BySJout");
    };
    vector<uint32> bamSize(bamInFile.size(),0);

    vector<std::unique_ptr<char[]>> bamIn(bamInFile.size());
    vector<ifstream> bamInStream(bamInFile.size());

    for (uint64 it=0; it<bamInFile.size(); it++) {
        bamIn[it] = makeUninitArray<char>(BAMoutput_oneAlignMaxBytes);

        bamInStream[it].open(bamInFile.at(it).c_str());

        bamInStream[it].read(bamIn[it].get(),sizeof(int32));
        if (bamInStream[it].good()) {
            bamSize[it]=loadUnaligned<uint32>(bamIn[it].get())+sizeof(int32);
            bamInStream[it].read(bamIn[it].get()+sizeof(int32),bamSize.at(it)-sizeof(int32)+sizeof(uint64));
            uint64 iRead=loadUnaligned<uint64>(bamIn[it].get()+bamSize.at(it));
            iRead = iRead >> 32;
            startPos[iRead]=it;
        } else {
        };
    };

    char bam1[BAM_ATTR_MaxSize];
    while (startPos.size()>0) {
        uint64 it=startPos.begin()->second;
        uint64 startNext=startPos.size()>1 ? (++startPos.begin())->first : (uint64) -1;

        while (true) {
            char* bam0=bamIn[it].get();
            uint32 size0=bamSize.at(it);
            
            if (solo.pSolo.samAttrYes)
	        solo.soloFeat[solo.pSolo.featureInd[solo.pSolo.samAttrFeature]]->addBAMtags(bam0,size0,bam1);

            if (bamWriteNativeRecords(bgzfBin, bam0, size0) != size0)
                exitWithError("EXITING: unmapped BAM output write error", std::cerr, P.inOut->logMain, EXIT_CODE_FILE_WRITE, P);
            bamInStream[it].read(bamIn[it].get(),sizeof(int32));
            if (bamInStream[it].good()) {
                 bamSize[it]=loadUnaligned<uint32>(bamIn[it].get())+sizeof(int32);
                 bamInStream[it].read(bamIn[it].get()+sizeof(int32),bamSize.at(it)-sizeof(int32)+sizeof(uint64));
                 uint64 iRead=loadUnaligned<uint64>(bamIn[it].get()+bamSize.at(it));
                 iRead = iRead >> 32;
                 if (iRead>startNext) {
                     startPos[iRead]=it;
                     break;
                 };
            } else {
                 break;
            };
        };
        startPos.erase(startPos.begin());
    };

    const int flushStatus=bgzf_flush(bgzfBin);
    const int closeStatus=bgzf_close(bgzfBin);
    if (flushStatus!=0 || closeStatus!=0)
        exitBAMwriteError("temporary sorted BAM file " + dirBAMsort+"/b"+to_string((uint64) iBin), P);


    for (uint64 it=0; it<bamInFile.size(); it++) {
        bamInStream[it].close();
        remove(bamInFile.at(it).c_str());
    };
};
