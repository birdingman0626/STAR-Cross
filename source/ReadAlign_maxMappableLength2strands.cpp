#include "ReadAlign.h"
#include "SuffixArrayFuns.h"
#include "ErrorWarning.h"
#include <array>
#include "SeedTrace.h"
using namespace std;
uint64 ReadAlign::maxMappableLength2strands(uint64 pieceStartIn, uint64 pieceLengthIn, uint64 iDir, uint64 iSA1, uint64 iSA2, uint64& maxLbest, uint64 iFrag) {
    #ifdef STAR_CAPTURE_SEEDS
    seedTrace::Timer diagnostic(&seedTrace::Worker::seedNs);
    #endif
    uint64 Nrep=0, indStartEnd[2], maxL;

    // Dense indexes have only one result: commit it directly without allocating
    // three temporary vectors for every seed. Sparse indexes retain competition.
    const uint64 distances=min(pieceLengthIn,P.pGe.gSAsparseD);
    const uint64 buffered=distances>1 ? distances : 0;
    std::vector<uint64> NrepAll(buffered), maxLall(buffered);
    std::vector<std::array<uint64,2>> indStartEndAll(buffered);
    maxLbest=0;

    bool dirR = iDir==0;

    for (uint64 iDist=0; iDist<distances; iDist++) {
        uint64 pieceStart;
        uint64 pieceLength=pieceLengthIn-iDist;

        uint64 Lmax=min(P.pGe.gSAindexNbases,pieceLength);
        uint64 ind1=0;
        if (dirR) {
            pieceStart=pieceStartIn+iDist;
            for (uint64 ii=0;ii<Lmax;ii++) {
                ind1 <<=2LLU;
                ind1 += ((uint64) Read1[0][pieceStart+ii]);
            };
        } else {
            pieceStart=pieceStartIn-iDist;
            for (uint64 ii=0;ii<Lmax;ii++) {
                ind1 <<=2LLU;
                ind1 += ( 3-((uint64) Read1[0][pieceStart-ii]) );
            };
        };

        uint64 Lind=Lmax;
        while (Lind>0) {
            iSA1=mapGen.SAi[mapGen.genomeSAindexStart[Lind-1]+ind1];
            if ((iSA1 & mapGen.SAiMarkAbsentMaskC) == 0) {
                break;
            } else {
                --Lind;
                ind1 = ind1 >> 2;
            };
        };

        bool iSA2good = true;
        if (mapGen.genomeSAindexStart[Lind-1]+ind1+1 < mapGen.genomeSAindexStart[Lind]) {
            iSA2 = mapGen.SAi[mapGen.genomeSAindexStart[Lind-1]+ind1+1];
            if ( (iSA2 & mapGen.SAiMarkAbsentMaskC) == 0) {
                iSA2 = (iSA2 & mapGen.SAiMarkNmask) - 1;
            } else {
                iSA2 = mapGen.nSA-1;
                iSA2good = false;
            };
        } else {
            iSA2=mapGen.nSA-1;
            iSA2good = false;
        };

    #ifdef SA_SEARCH_FULL
        maxL=0;
        Nrep = maxMappableLength(mapGen, Read1, pieceStart, pieceLength, iSA1 & mapGen.SAiMarkNmask, iSA2, dirR, maxL, indStartEnd);
    #else
        bool iSA1noN = (iSA1 & mapGen.SAiMarkNmaskC)==0;
        if (Lind < P.pGe.gSAindexNbases && iSA1noN && iSA2good) {
            #ifdef STAR_CAPTURE_SEEDS
            if(auto* w=seedTrace::worker()) ++w->prefix;
            #endif
            indStartEnd[0]=iSA1;
            indStartEnd[1]=iSA2;
            Nrep=indStartEnd[1]-indStartEnd[0]+1;
            maxL=Lind;
        } else {
            // No shortcut for iSA1==iSA2: it can segfault on certain genomes (upstream PR #535).
            if (iSA2good && iSA1noN) {
                maxL = Lind;
            } else {
                maxL=0;
            };        
            #ifdef STAR_CAPTURE_SEEDS
            const uint64 initialLength=maxL;
            #endif
            Nrep = maxMappableLength(mapGen, Read1, pieceStart, pieceLength, iSA1 & mapGen.SAiMarkNmask, iSA2, dirR, maxL, indStartEnd);
            #ifdef STAR_CAPTURE_SEEDS
            captureSeed(mapGen,Read1,Lread,iReadAll,pieceStart,pieceLength,dirR,
                        iSA1 & mapGen.SAiMarkNmask,iSA2,initialLength,maxL,indStartEnd,Nrep);
            #endif
        };
    #endif

        if (distances==1) {
            maxLbest=maxL;
            storeAligns(iDir,pieceStartIn,Nrep,maxL,indStartEnd,iFrag);
            return Nrep;
        }
        if (maxL+iDist > maxLbest) {
            maxLbest=maxL+iDist;
        };
        NrepAll[iDist]=Nrep;
        indStartEndAll[iDist][0]=indStartEnd[0];
        indStartEndAll[iDist][1]=indStartEnd[1];
        maxLall[iDist]=maxL;
    };

    for (uint64 iDist=0; iDist<distances; iDist++) {
        if ( (maxLall[iDist]+iDist) == maxLbest) {
            storeAligns(iDir, (dirR ? pieceStartIn+iDist : pieceStartIn-iDist), NrepAll[iDist], maxLall[iDist], indStartEndAll[iDist].data(), iFrag);
        };
    };
    return Nrep;
};
