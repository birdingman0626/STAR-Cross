#include "stitchWindowAligns.h"
#include "blocksOverlap.h"
#include "ErrorWarning.h"
#include "binarySearch2.h"
#include <cmath>
#include <ctime>
#include "SeedDiagnostics.h"
using namespace std;

namespace {

void extendTranscriptEnds(Transcript &trA, int &Score, uint64 &tR2, uint64 &tG2, uint64 Lread, char* R, Genome &mapGen, \
                          Parameters& P, const WindowAlignmentContext& context) {
    Transcript trAstep1;

    int vOrder[2];

    #if EXTEND_ORDER==1
    if ( trA.roStr==0) {
        vOrder[0]=0; vOrder[1]=1;
    } else {
        vOrder[0]=1; vOrder[1]=0;
    };
    #elif EXTEND_ORDER==2
        vOrder[0]=0; vOrder[1]=1;
    #else
        #error "EXTEND_ORDER value unrecognized"
    #endif

    for (int iOrd=0;iOrd<2;iOrd++) {

        switch (vOrder[iOrd]) {

        case 0:

        if (trA.rStart>0) {
            trAstep1.reset();
            uint64 imate=trA.exons[0][EX_iFrag];
            if ( extendAlign(R, mapGen.G, trA.rStart-1, trA.gStart-1, -1, -1, trA.rStart, tR2-trA.rStart+1, \
                             trA.nMM, context.mismatchLimit, P.alignFilter.mismatchOverLengthMax, \
                             P.align.endsType.ext[imate][(int)(trA.Str!=imate)], &trAstep1) ) {

                trA.add(&trAstep1);
                Score += trAstep1.maxScore;

                trA.exons[0][EX_R] = trA.rStart = trA.rStart - trAstep1.extendL;
                trA.exons[0][EX_G] = trA.gStart = trA.gStart - trAstep1.extendL;
                trA.exons[0][EX_L] += trAstep1.extendL;

            };
        };
        break;

        case 1:

        if ( tR2<Lread) {
            trAstep1.reset();
            uint64 imate=trA.exons[trA.nExons-1][EX_iFrag];
            if ( extendAlign(R, mapGen.G, tR2+1, tG2+1, +1, +1, Lread-tR2-1, tR2-trA.rStart+1, \
                             trA.nMM, context.mismatchLimit,  P.alignFilter.mismatchOverLengthMax, \
                             P.align.endsType.ext[imate][(int)(imate==trA.Str)], &trAstep1) ) {

                trA.add(&trAstep1);
                Score += trAstep1.maxScore;

                tR2 += trAstep1.extendL;
                tG2 += trAstep1.extendL;

                trA.exons[trA.nExons-1][EX_L] += trAstep1.extendL;

            };
        };
    };
    };
};

bool softClipWithinChromosome(const Transcript &trA, uint64 Lread, Genome &mapGen, Parameters& P) {
    if (!P.align.softClipAtReferenceEnds.yes &&  \
            ( (trA.exons[trA.nExons-1][EX_G] + Lread-trA.exons[trA.nExons-1][EX_R]) > (mapGen.chrStart[trA.Chr]+mapGen.chrLength[trA.Chr]) || \
               trA.exons[0][EX_G]<(mapGen.chrStart[trA.Chr]+trA.exons[0][EX_R]) ) ) {
        return false;
    };
    return true;
};

void setTranscriptLengths(Transcript &trA, uint64 tG2) {
    trA.rLength = 0;
    for (uint64 isj=0;isj<trA.nExons;isj++) {
        trA.rLength += trA.exons[isj][EX_L];
    };
    trA.gLength = tG2+1-trA.gStart;
};

bool junctionOverhangsPass(const Transcript &trA, Parameters& P) {
    for (uint64 isj=0;isj<trA.nExons-1;isj++) {
        if ( trA.canonSJ[isj]>=0) {
            if (trA.sjAnnot[isj]==1) {
                if (  ( trA.exons[isj][EX_L]   < P.align.SJDBoverhangMin && (isj==0            || trA.canonSJ[isj-1]==-3 || (trA.sjAnnot[isj-1]==0 && trA.canonSJ[isj-1]>=0) ) )\
                   || ( trA.exons[isj+1][EX_L] < P.align.SJDBoverhangMin && (isj==trA.nExons-2 || trA.canonSJ[isj+1]==-3 || (trA.sjAnnot[isj+1]==0 && trA.canonSJ[isj+1]>=0) ) ) )return false;
            } else {
                if (  trA.exons[isj][EX_L] < P.align.SJoverhangMin + trA.shiftSJ[isj][0] \
                   || trA.exons[isj+1][EX_L] < P.align.SJoverhangMin + trA.shiftSJ[isj][1]   ) return false;
            };
        };
    };
    if (trA.nExons>1 && trA.sjAnnot[trA.nExons-2]==1 && trA.exons[trA.nExons-1][EX_L] < P.align.SJDBoverhangMin) return false;
    return true;
};

bool junctionMotifsPass(Transcript &trA, Parameters& P) {
    uint64 sjN=0;
    trA.intronMotifs[0]=0;trA.intronMotifs[1]=0;trA.intronMotifs[2]=0;
    trA.sjYes=false;
    for (uint64 iex=0;iex<trA.nExons-1;iex++) {
        if (trA.canonSJ[iex]>=0)
        {
            sjN++;
            trA.intronMotifs[trA.sjStr[iex]]++;
            trA.sjYes=true;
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
};

bool splicedMateLengthsPass(const Transcript &trA, Parameters& P, const WindowAlignmentContext& context) {
    uint64 nsj=0,exl=0;
    for (uint64 iex=0;iex<trA.nExons;iex++) {
        exl+=trA.exons[iex][EX_L];
        if (iex==trA.nExons-1 || trA.canonSJ[iex]==-3) {
            if (nsj>0 && (exl<P.align.splicedMateMapLmin || exl < (uint64) (P.align.splicedMateMapLminOverLmate*context.readLength[trA.exons[iex][EX_iFrag]])) ) {
                return false;
            };
            exl=0;nsj=0;
        } else if (trA.canonSJ[iex]>=0) {
            nsj++;
        };
    };
    return true;
};

bool novelJunctionsPass(const Transcript &trA, Parameters& P) {
    return P.outFilterBySJoutStage!=2 || P.sjNovel.allowsAll(trA);
};

bool mateOverlapConsistent(const Transcript &trA, uint64 Lread, Parameters& P) {
    if ( trA.exons[0][EX_iFrag]!=trA.exons[trA.nExons-1][EX_iFrag] ) {
        if (trA.exons[trA.nExons-1][EX_G]+trA.exons[trA.nExons-1][EX_L] <= trA.exons[0][EX_G]) return false;
        uint64 iexM2=trA.nExons;
        for (uint64 iex=0;iex<trA.nExons-1;iex++) {
            if (trA.canonSJ[iex]==-3) {
                iexM2=iex+1;
                break;
            };
        };

        if ( trA.exons[iexM2-1][EX_G] + trA.exons[iexM2-1][EX_L] > trA.exons[iexM2][EX_G] ) {

            if (trA.exons[0][EX_G] > \
                trA.exons[iexM2][EX_G]+trA.exons[0][EX_R]+P.align.endsProtrude.nBasesMax) return false;
            if (trA.exons[iexM2-1][EX_G]+trA.exons[iexM2-1][EX_L] > \
               trA.exons[trA.nExons-1][EX_G]+Lread-trA.exons[trA.nExons-1][EX_R]+P.align.endsProtrude.nBasesMax) return false;

            uint64 iex1=1, iex2=iexM2+1;
            for  (; iex1<iexM2; iex1++) {
                if (trA.exons[iex1][EX_G] >= trA.exons[iex2-1][EX_G] + trA.exons[iex2-1][EX_L]) break;
            };
            while (iex1<iexM2 && iex2<trA.nExons) {
                if (trA.canonSJ[iex1-1]<0) {
                    iex1++;
                    continue;
                };
                if (trA.canonSJ[iex2-1]<0) {
                    iex2++;
                    continue;
                };

                if ( ( trA.exons[iex1][EX_G]!=trA.exons[iex2][EX_G] ) || ( (trA.exons[iex1-1][EX_G]+trA.exons[iex1-1][EX_L]) != (trA.exons[iex2-1][EX_G]+trA.exons[iex2-1][EX_L]) ) ) {
                    return false;
                };
                iex1++;
                iex2++;

            };
        };
    };
    return true;
};

void finalizeTranscriptScore(Transcript &trA, int &Score, uint64 Lread, char* R, Genome &mapGen, \
                             Parameters& P, const WindowAlignmentContext& context) {
    if (P.score.genomicLengthLog2scale!=0) {
        Score += int(ceil( log2( (double) ( trA.exons[trA.nExons-1][EX_G]+trA.exons[trA.nExons-1][EX_L] - trA.exons[0][EX_G]) ) \
                 * P.score.genomicLengthLog2scale - 0.5));
        Score = max(0,Score);
    };

    trA.roStart = (trA.roStr == 0) ? trA.rStart : Lread - trA.rStart - trA.rLength;
    trA.maxScore=Score;

    if (trA.exons[0][EX_iFrag]==trA.exons[trA.nExons-1][EX_iFrag]) {
        trA.iFrag=trA.exons[0][EX_iFrag];
        context.maxScoreMate[trA.iFrag] = max (context.maxScoreMate[trA.iFrag] , Score);
    } else {
        trA.iFrag=-1;
    };

    Score+=trA.variationAdjust(mapGen, R);

    trA.maxScore=Score;
};

void recordWindowTranscript(Transcript &trA, int Score, Parameters& P, Transcript** wTr, uint64* nWinTr, \
                            const WindowAlignmentContext& context) {
    if (       Score+P.alignFilter.multimapScoreRange >= wTr[0]->maxScore \
            || ( trA.iFrag>=0 && Score+P.alignFilter.multimapScoreRange >= context.maxScoreMate[trA.iFrag] ) \
            || P.pCh.segmentMin>0) {

        uint64 iTr=0;

        trA.mappedLength=0;
        for (uint64 iex=0;iex<trA.nExons;iex++) {
            trA.mappedLength += trA.exons[iex][EX_L];
        };

        while (iTr < *nWinTr) {

            uint64 nOverlap=blocksOverlap(trA,*wTr[iTr]);
            uint64 uNew=trA.mappedLength-nOverlap;
            uint64 uOld=wTr[iTr]->mappedLength-nOverlap;

            if (uNew==0 && Score < wTr[iTr]->maxScore) {
                break;
            } else if (uOld==0) {
                Transcript *pTr=wTr[iTr];
                for  (uint64 ii=iTr+1;ii<*nWinTr;ii++) wTr[ii-1]=wTr[ii];
                (*nWinTr)--;
                wTr[*nWinTr]=pTr;
            } else if (uOld>0 && (uNew>0 || Score >= wTr[iTr]->maxScore) ) {
                iTr++;
            };

        };

        if (iTr==*nWinTr) {
            for (iTr=0;iTr<*nWinTr;iTr++) {
                if (Score>wTr[iTr]->maxScore || (Score==wTr[iTr]->maxScore && trA.gLength<wTr[iTr]->gLength) ) break;
            };

            Transcript *pTr=wTr[*nWinTr];
            for (int ii=*nWinTr; ii> int(iTr); ii--) {
                wTr[ii]=wTr[ii-1];
            };
            wTr[iTr]=pTr;
            *(wTr[iTr])=trA;
            if (*nWinTr<P.align.transcriptsPerWindowNmax) {
                (*nWinTr)++;
            } else {
            };
        };
    };
};

void finalizeWindowTranscript(int Score, uint64 tR2, uint64 tG2, Transcript &trA, \
                              uint64 Lread, char* R, Genome &mapGen, \
                              Parameters& P, Transcript** wTr, uint64* nWinTr, const WindowAlignmentContext& context) {
    extendTranscriptEnds(trA, Score, tR2, tG2, Lread, R, mapGen, P, context);

    if (!softClipWithinChromosome(trA, Lread, mapGen, P)) return;

    setTranscriptLengths(trA, tG2);

    if (!junctionOverhangsPass(trA, P)) return;
    if (!junctionMotifsPass(trA, P)) return;
    if (!splicedMateLengthsPass(trA, P, context)) return;
    if (!novelJunctionsPass(trA, P)) return;
    if (!mateOverlapConsistent(trA, Lread, P)) return;

    finalizeTranscriptScore(trA, Score, Lread, R, mapGen, P, context);

    recordWindowTranscript(trA, Score, P, wTr, nWinTr, context);
};

// Mirrors the early-return checks in stitchAlignToTranscript to avoid the Transcript copy;
// keep the two in sync. The exclude branch still has to run.
bool alignCannotBeIncluded(uint64 iA, uint64 tR2, uint64 tG2, const Transcript &trA, uiWA* WA) {
    bool skipInclude = false;
    if (trA.nExons>0) {
        if (trA.nExons>=MAX_N_EXONS) {
            skipInclude = true;
        } else if (WA[iA][WA_iFrag] == trA.exons[trA.nExons-1][EX_iFrag]) {
            uint64 rBend = WA[iA][WA_rStart] + WA[iA][WA_Length] - 1;
            uint64 gBend = WA[iA][WA_gStart] + WA[iA][WA_Length] - 1;
            if (rBend <= tR2 || gBend <= tG2)
                skipInclude = true;
        }
    }
    return skipInclude;
};

int startTranscriptWithAlign(uint64 iA, uint64 nA, bool WAincl[], uiWA* WA, Transcript &trAi) {
    int dScore=0;
    trAi.exons[0][EX_R]=trAi.rStart=WA[iA][WA_rStart];
    trAi.exons[0][EX_G]=trAi.gStart=WA[iA][WA_gStart];
    trAi.exons[0][EX_L]=WA[iA][WA_Length];
    trAi.exons[0][EX_iFrag]=WA[iA][WA_iFrag];
    trAi.exons[0][EX_sjA]=WA[iA][WA_sjA];

    trAi.nExons=1;

    for (uint64 ii=0;ii<WA[iA][WA_Length];ii++) dScore+=scoreMatch;

    trAi.nMatch=WA[iA][WA_Length];

    for (uint64 ii=0; ii<nA; ii++) WAincl[ii]=false;
    return dScore;
};

}

void stitchWindowAligns(uint64 iA, uint64 nA, int Score, bool WAincl[], uint64 tR2, uint64 tG2, Transcript trA, \
                        uint64 Lread, uiWA* WA, char* R, Genome &mapGen, \
                        Parameters& P, Transcript** wTr, uint64* nWinTr, const WindowAlignmentContext& context) {
    #ifdef STAR_CAPTURE_SEEDS
    if(auto* w=seedTrace::worker()) ++w->recursiveStates;
    #endif

    if (iA>=nA && tR2==0) return;

    if (iA>=nA) {
        finalizeWindowTranscript(Score, tR2, tG2, trA, Lread, R, mapGen, P, wTr, nWinTr, context);
        return;
    };

    ///////////////////////////////////////////////////////////////////////////////////
    // Do not prune on remaining seed lengths: terminal 5'/3' extension and
    // final score adjustments are not bounded by those lengths. A suffix cache
    // would accelerate the same unproven bound, not make it safe.

    int dScore=0;

    if (!alignCannotBeIncluded(iA, tR2, tG2, trA, WA)) {
        Transcript trAi=trA;
        if (trA.nExons>0) {

            #ifdef STAR_CAPTURE_SEEDS
            if(auto* w=seedTrace::worker()) ++w->transitions;
            #endif
            dScore=stitchAlignToTranscript(tR2, tG2, WA[iA][WA_rStart], WA[iA][WA_gStart], WA[iA][WA_Length], WA[iA][WA_iFrag],  WA[iA][WA_sjA], P, R, mapGen, &trAi, context.mismatchLimit);

        } else {
            dScore=startTranscriptWithAlign(iA, nA, WAincl, WA, trAi);
        };

        if (dScore>-1000000) {
            WAincl[iA]=true;

            if ( WA[iA][WA_Nrep]==1) trAi.nUnique++;
            if ( WA[iA][WA_Anchor]>0) trAi.nAnchor++;

            stitchWindowAligns(iA+1, nA, Score+dScore, WAincl, WA[iA][WA_rStart]+WA[iA][WA_Length]-1, WA[iA][WA_gStart]+WA[iA][WA_Length]-1, trAi, Lread, WA, R, mapGen, P, wTr, nWinTr, context);
        };
    }

    if (WA[iA][WA_Anchor]!=2 || trA.nAnchor>0) {
        WAincl[iA]=false;
        stitchWindowAligns(iA+1, nA, Score, WAincl, tR2, tG2, trA, Lread, WA, R, mapGen, P, wTr, nWinTr, context);
    };
    return;
};

