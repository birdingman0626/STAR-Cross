#include <cmath>

#include "IncludeDefine.h"
#include "Parameters.h"
#include "Transcript.h"
#include "WindowStitcher.h"
#include "stitchAlignToTranscript.h"
#include "extendAlign.h"
#include "binarySearch2.h"
#include "ErrorWarning.h"
#include "SeedDiagnostics.h"
using namespace std;
void WindowStitcher::stitch (uint64 iW, uint64 iWrec, bool *WAexcl, char *R) {
    if (!scoreSeedChains(iW, WAexcl, R))
        return;

    uint64 scoreBestInd=bestChainEnd(iW, R);
    uint64 seedN=traceSeedChain(scoreBestInd);
    buildChainTranscript(iW, seedN, R);
    if (!finishTranscript())
        return;

    if (WAexcl==NULL) {
        *(trAll[iWrec][0])=trA;
        nWinTr[iWrec]=1;
    } else {
        *(trAll[iWrec][1])=trA;
        nWinTr[iWrec]=2;
    };
};

bool WindowStitcher::scoreSeedChains(uint64 iW, bool *WAexcl, char *R)
{
    for (uint64 iS1=0;iS1<nWA[iW];iS1++) {
        scoreSeedBest[iS1]=0;
        scoreSeedBestMM[iS1]=0;
        scoreSeedBestInd[iS1]=(uint64) -1;
        if (WAexcl!=NULL && WAexcl[iS1]) continue;
        intScore score2=0;
        for (uint64 iS2=0;iS2<=iS1;iS2++) {
            trA1=*trInit;
            if (iS2<iS1) {
                trA1.nExons=1;
                trA1.nMM=scoreSeedBestMM[iS2];
                trA1.exons[0][EX_R] = WA[iW][iS2][WA_rStart];
                trA1.exons[0][EX_G] = WA[iW][iS2][WA_gStart];
                trA1.exons[0][EX_L] = WA[iW][iS2][WA_Length];
                trA1.exons[0][EX_iFrag]=WA[iW][iS2][WA_iFrag];
                trA1.exons[0][EX_sjA]=WA[iW][iS2][WA_sjA];
                #ifdef STAR_CAPTURE_SEEDS
                if(auto* w=seedTrace::worker()) ++w->transitions;
                #endif
                score2=
                    stitchAlignToTranscript(WA[iW][iS2][WA_rStart]+WA[iW][iS2][WA_Length]-1, WA[iW][iS2][WA_gStart]+WA[iW][iS2][WA_Length]-1,
                                        WA[iW][iS1][WA_rStart], WA[iW][iS1][WA_gStart], WA[iW][iS1][WA_Length], WA[iW][iS1][WA_iFrag],  WA[iW][iS1][WA_sjA],
                                        P, R, mapGen, &trA1, outFilterMismatchNmaxTotal);

                if (P.outFilterBySJoutStage==2 && trA1.nExons>1 && !P.sjNovel.allows(trA1,0)) return false;

                bool exonLongEnough = trA1.exons[0][EX_L] >= ( trA1.sjAnnot[0]==0 ? P.align.SJoverhangMin : P.align.SJDBoverhangMin );

                if (exonLongEnough && score2>0 && score2+scoreSeedBest[iS2] > scoreSeedBest[iS1] ) {
                    scoreSeedBest[iS1]=score2+scoreSeedBest[iS2];
                    scoreSeedBestMM[iS1]=trA1.nMM;
                    scoreSeedBestInd[iS1]=iS2;
                };
            } else {
                score2=WA[iW][iS1][WA_Length];
                if ( WA[iW][iS1][WA_rStart]>0
                     && extendAlign(R, mapGen.G, WA[iW][iS1][WA_rStart]-1, WA[iW][iS1][WA_gStart]-1, -1, -1, WA[iW][iS1][WA_rStart], 100000, 0, outFilterMismatchNmaxTotal, P.alignFilter.mismatchOverLengthMax,
                                    P.align.endsType.ext[WA[iW][iS1][WA_iFrag]][trA.Str], &trA1) ) {
                    score2 += trA1.maxScore;
                };

                bool exonLongEnough = (WA[iW][iS1][WA_Length]+trA1.extendL) >= P.align.SJoverhangMin;

                if (exonLongEnough && score2 > scoreSeedBest[iS1] ) {
                    scoreSeedBest[iS1]=score2;
                    scoreSeedBestInd[iS1]=iS1;
                };
            };
        };
    };
    return true;
}

uint64 WindowStitcher::bestChainEnd(uint64 iW, char *R)
{
    intScore scoreBest=0;
    uint64 scoreBestInd=0;
    for (uint64 iS1=0;iS1<nWA[iW];iS1++) {
        trA1=*trInit;
        uint64 tR2=WA[iW][iS1][WA_rStart]+WA[iW][iS1][WA_Length];
        uint64 tG2=WA[iW][iS1][WA_gStart]+WA[iW][iS1][WA_Length];
        if ( tR2 < Lread-1
            && extendAlign(R, mapGen.G, tR2, tG2, +1, +1, Lread-tR2, 100000, scoreSeedBestMM[iS1], outFilterMismatchNmaxTotal, P.alignFilter.mismatchOverLengthMax,
                           P.align.endsType.ext[WA[iW][iS1][WA_iFrag]][1-trA.Str], &trA1) ) {
            scoreSeedBest[iS1]+=trA1.maxScore;
        };

        bool exonLongEnough = (WA[iW][iS1][WA_Length]+trA1.extendL) >= P.align.SJoverhangMin;

        if (exonLongEnough && scoreSeedBest[iS1]>scoreBest) {
            scoreBest=scoreSeedBest[iS1];
            scoreBestInd=iS1;
        };
    };
    return scoreBestInd;
}

uint64 WindowStitcher::traceSeedChain(uint64 scoreBestInd)
{
    uint64 seedN=0;
    while (true) {
        seedChain[seedN++]=scoreBestInd;
        WAincl[scoreBestInd]=true;
        if (scoreBestInd>scoreSeedBestInd[scoreBestInd]){
            scoreBestInd=scoreSeedBestInd[scoreBestInd];
        } else {
            break;
        };
    };
    return seedN;
}

void WindowStitcher::buildChainTranscript(uint64 iW, uint64 seedN, char *R)
{
    {
        uint64 iS1=seedChain[seedN-1];
        trA.maxScore = WA[iW][iS1][WA_Length];
        trA.nMatch = WA[iW][iS1][WA_Length];
        trA.nMM = 0;

        trA.exons[0][EX_R] = trA.rStart = WA[iW][iS1][WA_rStart];
        trA.exons[0][EX_G] = trA.gStart = WA[iW][iS1][WA_gStart];
        trA.exons[0][EX_L] = WA[iW][iS1][WA_Length];
        trA.exons[0][EX_iFrag]=WA[iW][iS1][WA_iFrag];
        trA.exons[0][EX_sjA]=WA[iW][iS1][WA_sjA];

        trA.nExons=1;
    };
    int Score=trA.maxScore;

    for (uint64 iSc=seedN-1; iSc>0; iSc--) {
        uint64 iS1=seedChain[iSc], iS2=seedChain[iSc-1];
        Score+= stitchAlignToTranscript(WA[iW][iS1][WA_rStart]+WA[iW][iS1][WA_Length]-1, WA[iW][iS1][WA_gStart]+WA[iW][iS1][WA_Length]-1,
                                        WA[iW][iS2][WA_rStart], WA[iW][iS2][WA_gStart], WA[iW][iS2][WA_Length], WA[iW][iS2][WA_iFrag],  WA[iW][iS2][WA_sjA],
                                        P, R, mapGen, &trA, outFilterMismatchNmaxTotal);
    };

    trA.maxScore=Score;

    {
        trA1=*trInit;
        if ( trA.exons[0][EX_R]>0
             && extendAlign(R, mapGen.G, trA.exons[0][EX_R]-1, trA.exons[0][EX_G]-1, -1, -1, trA.exons[0][EX_R], 100000, 0, outFilterMismatchNmaxTotal, P.alignFilter.mismatchOverLengthMax,
                P.align.endsType.ext[trA.exons[0][EX_iFrag]][trA.Str], &trA1) ) {

            trA.add(&trA1);

            trA.exons[0][EX_R] -=  trA1.extendL;
            trA.exons[0][EX_G] -=  trA1.extendL;
            trA.exons[0][EX_L] +=  trA1.extendL;
            trA.rStart = trA.exons[0][EX_R];
            trA.gStart = trA.exons[0][EX_G];
        };
    };

    {
        uint64 iS1=seedChain[0];
        trA1=*trInit;
        uint64 tR2=WA[iW][iS1][WA_rStart]+WA[iW][iS1][WA_Length];
        uint64 tG2=WA[iW][iS1][WA_gStart]+WA[iW][iS1][WA_Length];
        if ( tR2 < Lread
            && extendAlign(R, mapGen.G, tR2, tG2, +1, +1, Lread-tR2, 100000, scoreSeedBestMM[iS1], outFilterMismatchNmaxTotal, P.alignFilter.mismatchOverLengthMax,
                P.align.endsType.ext[trA.exons[trA.nExons-1][EX_iFrag]][1-trA.Str], &trA1) ) {
                trA.add(&trA1);
                trA.exons[trA.nExons-1][EX_L] += trA1.extendL;
        };
    };
}

bool WindowStitcher::finishTranscript()
{
    trA.rLength = 0;
    for (uint64 isj=0;isj<trA.nExons;isj++) {
        trA.rLength += trA.exons[isj][EX_L];
    };
    trA.gLength = trA.exons[trA.nExons-1][EX_G]+1-trA.gStart;

    trA.roStart = (trA.roStr == 0) ? trA.rStart : Lread - trA.rStart - trA.rLength;

    if (trA.exons[0][EX_iFrag]==trA.exons[trA.nExons-1][EX_iFrag]) {
        trA.iFrag=trA.exons[0][EX_iFrag];
        maxScoreMate[trA.iFrag] = max (maxScoreMate[trA.iFrag] , trA.maxScore);
    } else {
        trA.iFrag=-1;
    };

    if (P.score.genomicLengthLog2scale!=0) {
        trA.maxScore += int(ceil( log2( (double) ( trA.exons[trA.nExons-1][EX_G]+trA.exons[trA.nExons-1][EX_L] - trA.exons[0][EX_G]) )
                 * P.score.genomicLengthLog2scale - 0.5));
        trA.maxScore = max(0,trA.maxScore);
    };

    uint64 sjN=0;
    trA.intronMotifs[0]=0;trA.intronMotifs[1]=0;trA.intronMotifs[2]=0;
    for (uint64 iex=0;iex<trA.nExons-1;iex++) {
        if (trA.canonSJ[iex]>=0) {
            sjN++;
            trA.intronMotifs[trA.sjStr[iex]]++;
        };
    };

    if (trA.intronMotifs[1]>0 && trA.intronMotifs[2]==0)
        trA.sjMotifStrand=1;
    else if (trA.intronMotifs[1]==0 && trA.intronMotifs[2]>0)
        trA.sjMotifStrand=2;
    else
        trA.sjMotifStrand=0;

    if (trA.intronMotifs[1]>0 && trA.intronMotifs[2]>0 && P.outFilterIntronStrands=="RemoveInconsistentStrands")
        return false;

    if (sjN>0 && trA.sjMotifStrand==0 && P.outSAMstrandField.type==1) {
        return false;
    };

    if (P.outFilterIntronMotifs=="None") {
    } else if (P.outFilterIntronMotifs=="RemoveNoncanonical") {
        for (uint64 iex=0;iex<trA.nExons-1;iex++) {
            if (trA.canonSJ[iex]==0) return false;
        };
    } else if (P.outFilterIntronMotifs=="RemoveNoncanonicalUnannotated") {
        for (uint64 iex=0;iex<trA.nExons-1;iex++) {
            if (trA.canonSJ[iex]==0 && trA.sjAnnot[iex]==0) return false;
        };
    } else {
        ostringstream errOut;
        errOut << "EXITING because of FATAL INPUT error: unrecognized value of --outFilterIntronMotifs=" <<P.outFilterIntronMotifs <<"\n";
        errOut << "SOLUTION: re-run STAR with --outFilterIntronMotifs = None -OR- RemoveNoncanonical -OR- RemoveNoncanonicalUnannotated\n";
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
    };
    return true;
}
