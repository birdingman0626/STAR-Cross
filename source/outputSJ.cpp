#include "ReadAlignChunk.h"
#include "streamFuns.h"
#include "Parameters.h"
#include "OutSJ.h"
#include <limits.h>
#include "ErrorWarning.h"
#include "uninitArray.h"
using namespace std;
int compareUint(const void* i1, const void* i2) {
    uint64 s1=loadUnaligned<uint64>(i1);
    uint64 s2=loadUnaligned<uint64>(i2);

    if (s1>s2) {
        return 1;
    } else if (s1<s2) {
        return -1;
    } else {
        return 0;
    };
};

void outputSJ(ReadAlignChunk** RAchunk, Parameters& P) {

    Junction oneSJ(RAchunk[0]->RA->genOut);
    auto sjChunks=makeUninitArray<char*>(P.runThreadN+1);
    #define OUTSJ_limitScale 2
    OutSJ allSJ (P.limit.outSJcollapsed*OUTSJ_limitScale, P, RAchunk[0]->RA->genOut);

    if (P.outFilterBySJoutStage!=1) {
        for (int ic=0;ic<P.runThreadN;ic++) {
            sjChunks[ic]=RAchunk[ic]->chunkOutSJ->data;
            memset(sjChunks[ic]+RAchunk[ic]->chunkOutSJ->N*oneSJ.dataSize,255,oneSJ.dataSize);
        };
    } else {
        for (int ic=0;ic<P.runThreadN;ic++) {
            sjChunks[ic]=RAchunk[ic]->chunkOutSJ1->data;
            memset(sjChunks[ic]+RAchunk[ic]->chunkOutSJ1->N*oneSJ.dataSize,255,oneSJ.dataSize);
        };
    };

    while (true) {
        int icOut=-1;
        for (int ic=0;ic<P.runThreadN;ic++) {
            if ( loadUnaligned<uint64>(sjChunks[ic])<ULONG_MAX && (icOut==-1 ||compareSJ((void*) sjChunks[ic], (void*) sjChunks[icOut])<0 ) ) {
                    icOut=ic;
                };
        };

        if (icOut<0) break;

        for (int ic=0;ic<P.runThreadN;ic++) {
            if (ic!=icOut && compareSJ((void*) sjChunks[ic], (void*) sjChunks[icOut])==0) {
                oneSJ.collapseOneSJ(sjChunks[icOut],sjChunks[ic],P);
                sjChunks[ic] += oneSJ.dataSize;
            };
        };

        oneSJ.junctionPointer(sjChunks[icOut],0);
        bool sjFilter;
        sjFilter=*oneSJ.annot>0 \
                || ( ( *oneSJ.countUnique>=(uint64) P.outSJfilter.countUniqueMin[(*oneSJ.motif+1)/2] \
                    || (*oneSJ.countMultiple+*oneSJ.countUnique)>=(uint64) P.outSJfilter.countTotalMin[(*oneSJ.motif+1)/2] )\
                && *oneSJ.overhangLeft >= (uint64) P.outSJfilter.overhangMin[(*oneSJ.motif+1)/2] \
                && *oneSJ.overhangRight >= (uint64) P.outSJfilter.overhangMin[(*oneSJ.motif+1)/2] \
                && ( (*oneSJ.countMultiple+*oneSJ.countUnique)>P.outSJfilter.intronMaxVsReadN.size() || *oneSJ.gap<=(uint64) P.outSJfilter.intronMaxVsReadN[*oneSJ.countMultiple+*oneSJ.countUnique-1]) );

        if (sjFilter) {
            memcpy(allSJ.data+allSJ.N*oneSJ.dataSize,sjChunks[icOut],oneSJ.dataSize);
            allSJ.N++;
            if (allSJ.N == allSJ.Nstore-1 ) {
                allSJ.dataSizeIncrease();
                P.inOut->logMain << "Increased the size of chunkOutSJ to " << allSJ.Nstore <<'\n';
            };
        };

        sjChunks[icOut] += oneSJ.dataSize;
    };

    auto sjFilter=makeUninitArray<bool>(allSJ.N);
    if (P.outFilterBySJoutStage!=2) {
        auto sjAStorage=makeUninitArray<uint64>(allSJ.N*3);
        uint64* sjA=sjAStorage.get();
        for (uint64 ii=0;ii<allSJ.N;ii++) {
            oneSJ.junctionPointer(allSJ.data,ii);

            sjFilter[ii]=false;
            uint64 x1=0, x2=(uint64) -1;
            if (ii>0)         x1=loadUnaligned<uint64>(allSJ.data+(ii-1)*oneSJ.dataSize);
            if (ii+1<allSJ.N) x2=loadUnaligned<uint64>(allSJ.data+(ii+1)*oneSJ.dataSize);
            uint64 minDist=min(*oneSJ.start-x1, x2-*oneSJ.start);
            sjFilter[ii]= minDist >= (uint64) P.outSJfilter.distToOtherSJmin[(*oneSJ.motif+1)/2];
            sjA[ii*3]=*oneSJ.start+(uint64)*oneSJ.gap;
            sjA[ii*3+1]=ii;

            if (*oneSJ.annot==0) {
                sjA[ii*3+2]=*oneSJ.motif;
            } else {
                sjA[ii*3+2]=SJ_MOTIF_SIZE+1;
            };

        };
        qsort((void*) sjA, allSJ.N, sizeof(uint64)*3, compareUint);
        for (uint64 ii=0;ii<allSJ.N;ii++) {
            if (sjA[ii*3+2]==SJ_MOTIF_SIZE+1) {
                sjFilter[sjA[ii*3+1]]=true;
            } else {
                uint64 x1=0, x2=(uint64) -1;
                if (ii>0)         x1=sjA[ii*3-3];
                if (ii+1<allSJ.N) x2=sjA[ii*3+3];
                uint64 minDist=min(sjA[ii*3]-x1, x2-sjA[ii*3]);
                sjFilter[sjA[ii*3+1]] = sjFilter[sjA[ii*3+1]] && ( minDist >= (uint64) P.outSJfilter.distToOtherSJmin[(sjA[ii*3+2]+1)/2] );
            };
        };
    };

    //output junctions
    // sjAll populated lazily by SoloFeature_processRecords.cpp only when SJ feature is requested
    // Avoids reserving allSJ.N entries for non-SJ STARsolo runs

    if (P.outFilterBySJoutStage!=1) {
        ofstream outSJfileStream = ofstrOpenOwnedText(P.outFileNamePrefix+"SJ.out.tab", ERROR_OUT, P);
        ofstream outSJtmpStream = ofstrOpenOwnedText(P.outFileTmp+"SJ.start_gap.tsv", ERROR_OUT, P);
        for (uint64 ii=0;ii<allSJ.N;ii++) {
            if ( P.outFilterBySJoutStage==2 || sjFilter[ii]  ) {
                oneSJ.junctionPointer(allSJ.data,ii);
                oneSJ.outputStream(outSJfileStream);
                outSJtmpStream << *oneSJ.start <<'\t'<< *oneSJ.gap <<'\n';
            };
        };
        ofstrClose(outSJfileStream, P.outFileNamePrefix+"SJ.out.tab", ERROR_OUT, P);
        ofstrClose(outSJtmpStream, P.outFileTmp+"SJ.start_gap.tsv", ERROR_OUT, P);
    } else {
        std::vector<uint64> novelStart,novelEnd;
        for (uint64 ii=0;ii<allSJ.N;ii++) {
            if (sjFilter[ii]) {
                oneSJ.junctionPointer(allSJ.data,ii);
                if (*oneSJ.annot==0) {
                    novelStart.push_back(*oneSJ.start);
                    novelEnd.push_back(*oneSJ.start+(uint64)(*oneSJ.gap)-1);
                };
            };
        };
        P.inOut->logMain <<"Detected " <<novelStart.size()<<" novel junctions that passed filtering, will proceed to filter reads that contained unannotated junctions"<<endl;
        P.sjNovel.assign(std::move(novelStart),std::move(novelEnd));
    };

};
