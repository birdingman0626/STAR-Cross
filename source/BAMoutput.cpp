#include "BAMoutput.h"
#include "AsyncByteWriter.h"
#include "unaligned.h"
#include "bamEndian.h"
#include <sys/stat.h>
#include "GlobalVariables.h"
#ifdef _WIN32
    #include "wincompat.h"
#else
    #include <pthread.h>
#endif
#include "serviceFuns.cpp"
#include "ThreadControl.h"
#include "streamFuns.h"
#include "ErrorWarning.h"
#include "uninitArray.h"
using namespace std;
void BAMoutput::checkStream(uint32 bin) {
    if (!*binStream[bin])
        exitWithError("EXITING because of fatal BAM temporary-file write/close error: " + bamDir,
                      std::cerr, P.inOut->logMain, EXIT_CODE_FILE_WRITE, P);
}

void BAMoutput::finalize() {
    for (uint32 bin=0; bin<binStream.size(); ++bin) {
        if (binStream[bin]->is_open()) {
            binStream[bin]->close();
            checkStream(bin);
        }
    }
}

BAMoutput::BAMoutput (int iChunk, string tmpDir, Parameters &Pin) : P(Pin){

    nBins=P.outBAMcoordNbins;
    binSize=P.chunkOutBAMsizeBytes/nBins;
    bamArraySize=binSize*nBins;
    bamArray=makeUninitArray<char>(bamArraySize);

    bamDir=tmpDir+to_string((uint64) iChunk);

    mkdir(bamDir.c_str(),P.runDirPerm);
    binStart=makeUninitArray<char*>(nBins);
    binBytes=makeUninitArray<uint64>(nBins);
    binStream.resize(nBins);
    binTotalN=makeUninitArray<uint64>(nBins);
    binTotalBytes=makeUninitArray<uint64>(nBins);
    for (uint64 ii=0;ii<nBins;ii++) {
        binStart[ii]=bamArray.get()+bamArraySize/nBins*ii;
        binBytes[ii]=0;
        binStream[ii] = std::make_unique<std::ofstream>(ofstrOpenOwned((bamDir +"/"+to_string(ii)).c_str(), ERROR_OUT, P));
        binTotalN[ii]=0;
        binTotalBytes[ii]=0;
    };

    binSize1=binStart[nBins-1]-binStart[0];
    nBins=1;
};

BAMoutput::BAMoutput (BGZF *bgzfBAMin, Parameters &Pin) : P(Pin){

    bamArraySize=P.chunkOutBAMsizeBytes;
    bamArray=makeUninitArray<char>(bamArraySize);
    binBytes1=0;
    bgzfBAM=bgzfBAMin;
    binSize=0;
    nBins=0;
};

void BAMoutput::unsortedOneAlign (char *bamIn, uint64 bamSize, uint64 bamSize2) {

    if (bamSize==0) return;

    if (binBytes1+bamSize2 > bamArraySize) {

        writeUnsortedBatch();

        binBytes1=0;
    };

    memcpy(bamArray.get()+binBytes1, bamIn, bamSize);
    binBytes1 += bamSize;

};

void BAMoutput::unsortedFlush () {
    writeUnsortedBatch();
    binBytes1=0;
};

void BAMoutput::writeUnsortedBatch() {
    auto* writer=(bgzfBAM==P.inOut->outBAMfileUnsorted ? P.inOut->unsortedWriter.get() :
                  bgzfBAM==P.inOut->outQuantBAMfile ? P.inOut->quantWriter.get() : nullptr);
    if (writer) {
        writer->submit(bamArray.get(),binBytes1);
        return;
    }
    decltype(bamWriteNativeRecords(bgzfBAM,bamArray.get(),binBytes1)) written;
    {
        std::lock_guard<std::mutex> lock(g_threadChunks.mutexOutBAM);
        written=bamWriteNativeRecords(bgzfBAM,bamArray.get(),binBytes1);
    }
    if (written < 0 || static_cast<uint64>(written) != binBytes1)
        exitWithError("EXITING because of fatal BAM output flush error", std::cerr, P.inOut->logMain, EXIT_CODE_FILE_WRITE, P);
};

void BAMoutput::coordOneAlign (char *bamIn, uint64 bamSize, uint64 iRead) {

    uint32 bamIn32[3];
    uint64 alignG;
    uint32 iBin=0;

    if (bamSize==0) {
        return;
    } else {
        std::memcpy(bamIn32, bamIn, sizeof(bamIn32));
        alignG=( ((uint64) bamIn32[1]) << 32 ) | ( (uint64)bamIn32[2] );
        if (bamIn32[1] == ((uint32) -1) ) {
            iBin=P.outBAMcoordNbins-1;
        } else if (nBins>1) {
            iBin=binarySearch1a <uint64> (alignG, P.outBAMsortingBins.data(), (int32) (nBins-1));
        };
    };

    if (binBytes[iBin]+bamSize+sizeof(uint64) > ( (iBin>0 || nBins>1) ? binSize : binSize1) ) {
        if ( nBins>1 || iBin==(P.outBAMcoordNbins-1) ) {
            binStream[iBin]->write(binStart[iBin],binBytes[iBin]);
            checkStream(iBin);
            binBytes[iBin]=0;
        } else {
            coordBins();
            coordOneAlign (bamIn, bamSize, iRead);
            return;
        };
    };

    memcpy(binStart[iBin]+binBytes[iBin], bamIn, bamSize);
    binBytes[iBin] += bamSize;
    memcpy(binStart[iBin]+binBytes[iBin], &iRead, sizeof(uint64));
    binBytes[iBin] += sizeof(uint64);
    binTotalBytes[iBin] += bamSize+sizeof(uint64);
    binTotalN[iBin] += 1;
    return;
};

void BAMoutput::coordBins() {
    nBins=P.outBAMcoordNbins;

    {
    // A worker with no mapped reads has nothing to sample and leaves the choice
    // to a worker that has some. coordFlush() calls this once per worker after
    // its last chunk, so that worker gets no mapped reads after switching to
    // the full bin count.
    auto binsLock=P.outBAMsortingBins.lock();
    if (!P.outBAMsortingBins.determined() && binTotalN[0]>0) {
        auto startPosStorage=makeUninitArray<uint64>(binTotalN[0]);
        uint64 *startPos=startPosStorage.get();
        for (uint64 ib=0,ia=0;ia<binTotalN[0];ia++) {
            uint32 bamIn32[3];
            std::memcpy(bamIn32, binStart[0]+ib, sizeof(bamIn32));
            startPos[ia]  =( ((uint64) bamIn32[1]) << 32) | ( (uint64)bamIn32[2] );
            ib+=bamIn32[0]+sizeof(uint32)+sizeof(uint64);
        };
        qsort((void*) startPos, binTotalN[0], sizeof(uint64), funCompareUint1);
        P.outBAMsortingBins.choose(startPos, binTotalN[0]);

        std::lock_guard<std::recursive_mutex> logLock(g_threadChunks.mutexLogMain);
        P.inOut->logMain << "BAM sorting: "<<binTotalN[0]<< " mapped reads\n";
        P.inOut->logMain << "BAM sorting bins genomic start loci:\n";
        const uint64 *binStarts=P.outBAMsortingBins.data();
        for (uint32 ib=1; ib<(nBins-1); ib++)
            P.inOut->logMain << ib <<"\t"<< (binStarts[ib]>>32) << "\t" << ((binStarts[ib]<<32)>>32) <<endl;
    };
    }

    uint64 binTotalNold=binTotalN[0];
    auto binStartOldStorage=makeUninitArray<char>(binSize1);
    char *binStartOld=binStartOldStorage.get();
    memcpy(binStartOld,binStart[0],binBytes[0]);

    binBytes[0]=0;
    binTotalN[0]=0;
    binTotalBytes[0]=0;

    for (uint64 ib=0,ia=0;ia<binTotalNold;ia++) {
        const uint32 recordSize=loadUnaligned<uint32>(binStartOld+ib);
        uint64 ib1=ib+recordSize+sizeof(uint32);
        coordOneAlign (binStartOld+ib, (uint64) (recordSize+sizeof(uint32)), loadUnaligned<uint64>(binStartOld+ib1) );
        ib=ib1+sizeof(uint64);
    };
    return;
};

void BAMoutput::coordFlush () {
    if (nBins==1) {
        coordBins();
    };
    for (uint32 iBin=0; iBin<nBins; iBin++) {
        binStream[iBin]->write(binStart[iBin],binBytes[iBin]);
        binStream[iBin]->flush();
        checkStream(iBin);
        binBytes[iBin]=0;
    };
};

void BAMoutput::coordUnmappedPrepareBySJout () {
    uint64 iBin=P.outBAMcoordNbins-1;
    binStream[iBin]->write(binStart[iBin],binBytes[iBin]);
    binStream[iBin]->flush();
    checkStream(iBin);
    binBytes[iBin]=0;
    binStream[iBin]->close();
    checkStream(iBin);
    binStream[iBin]->open((bamDir +"/"+to_string(iBin)+".BySJout").c_str());
    checkStream(iBin);
};
