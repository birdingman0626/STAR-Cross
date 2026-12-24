#include "IncludeDefine.h"
#include "Parameters.h"
#include "Transcript.h"
#include "extendAlign.h"
#include "binarySearch2.h"
using namespace std;

namespace {

struct GapStitch {
    int Score=0;
    uint64 nMatch=0, nMM=0;
    uint64 Del=0, Ins=0, nIns=0, nDel=0;
    int jR=0;
    int jCan=999;
};

int stitchAnnotatedJunction(int &Score, uint64 rBstart, uint64 gBstart, uint64 L, uint64 sjAB, Parameters& P, Genome &mapGen, Transcript *trA)
{
    if (mapGen.sjdbMotif[sjAB]==0 && (L<=mapGen.sjdbShiftRight[sjAB] || trA->exons[trA->nExons-1][EX_L]<=mapGen.sjdbShiftLeft[sjAB]) ) {
        return -1000006;
    };
    trA->exons[trA->nExons][EX_L] = L;
    trA->exons[trA->nExons][EX_R] = rBstart;
    trA->exons[trA->nExons][EX_G] = gBstart;
    trA->canonSJ[trA->nExons-1]=mapGen.sjdbMotif[sjAB];
    trA->shiftSJ[trA->nExons-1][0]=mapGen.sjdbShiftLeft[sjAB];
    trA->shiftSJ[trA->nExons-1][1]=mapGen.sjdbShiftRight[sjAB];
    trA->sjAnnot[trA->nExons-1]=1;
    trA->sjStr[trA->nExons-1]=mapGen.sjdbStrand[sjAB];
    trA->nExons++;
    trA->nMatch+=L;
    for (uint64 ii=rBstart;ii<rBstart+L;ii++) Score+=scoreMatch;
    Score+=P.pGe.sjdbScore;
    return 0;
}

void stitchEqualGap(GapStitch &s, const char *R, const char *G, uint64 rAend, uint64 gAend, int rGap)
{
    for (int ii=1;ii<=rGap;ii++) {
        if (G[gAend+ii]<4 && R[rAend+ii]<4) {
            if ( R[rAend+ii]==G[gAend+ii] ) {
                s.Score+=scoreMatch;
                s.nMatch++;
            } else {
                s.Score-=scoreMatch;
                s.nMM++;
            };
        };
    };
}

inline int intronMotif(const char *G, uint64 gAend, uint64 gBstart1, int jR1, const Parameters &P, int &jPen1)
{
    jPen1=0;
    if ( G[gAend+jR1+1]==2 && G[gAend+jR1+2]==3 && G[gBstart1+jR1-1]==0 && G[gBstart1+jR1]==2) {
        return 1;
    } else if ( G[gAend+jR1+1]==1 && G[gAend+jR1+2]==3 && G[gBstart1+jR1-1]==0 && G[gBstart1+jR1]==1) {
        return 2;
    } else if ( G[gAend+jR1+1]==2 && G[gAend+jR1+2]==1 && G[gBstart1+jR1-1]==0 && G[gBstart1+jR1]==2) {
        jPen1=P.score.gapGCAG;
        return 3;
    } else if ( G[gAend+jR1+1]==1 && G[gAend+jR1+2]==3 && G[gBstart1+jR1-1]==2 && G[gBstart1+jR1]==1) {
        jPen1=P.score.gapGCAG;
        return 4;
    } else if ( G[gAend+jR1+1]==0 && G[gAend+jR1+2]==3 && G[gBstart1+jR1-1]==0 && G[gBstart1+jR1]==1) {
        jPen1=P.score.gapATAC;
        return 5;
    } else if ( G[gAend+jR1+1]==2 && G[gAend+jR1+2]==3 && G[gBstart1+jR1-1]==0 && G[gBstart1+jR1]==3) {
        jPen1=P.score.gapATAC;
        return 6;
    };
    jPen1=P.score.gapNoncan;
    return 0;
}

int stitchDeletion(GapStitch &s, const char *R, const char *G, uint64 rAend, uint64 gAend, uint64 rBend, uint64 gBstart1,
                   uint64 L, int rGap, int gGap, Parameters &P, Genome &mapGen, Transcript *trA)
{
    s.nDel=1;
    s.Del=gGap-rGap;

    if (s.Del>P.align.intronMax && P.align.intronMax>0) {
        return -1000003;
    };

    int Score1=0;
    int jR1=1;
    do {
        jR1--;
        if ( R[rAend+jR1]!=G[gBstart1+jR1] && G[gBstart1+jR1]<4 && R[rAend+jR1]==G[gAend+jR1]) Score1 -= scoreMatch;
    }  while ( Score1+P.score.stitchSJshift >= 0 && int(trA->exons[trA->nExons-1][EX_L]) + jR1 > 1);

    int maxScore2=-999999;
    Score1=0;
    int jPen=0;
    do {
        if  ( R[rAend+jR1]==G[gAend+jR1] && R[rAend+jR1]!=G[gBstart1+jR1] )  Score1+=scoreMatch;
        if  ( R[rAend+jR1]!=G[gAend+jR1] && R[rAend+jR1]==G[gBstart1+jR1] )  Score1-=scoreMatch;

        int jCan1=-1;
        int jPen1=0;
        int Score2=Score1;

        if (s.Del>=P.align.intronMin) {
            jCan1=intronMotif(G, gAend, gBstart1, jR1, P, jPen1);
            Score2 += jPen1;
        };

        if (maxScore2 < Score2) {
            maxScore2=Score2;
            s.jR=jR1;
            s.jCan=jCan1;
            jPen=jPen1;
        };
        jR1++;
    } while ( jR1 < int(rBend) - int(rAend) );

    int &jR=s.jR;
    uint64 jjL=0,jjR=0;
    while ( gAend+jR>=jjL && G[gAend-jjL+jR]==G[gBstart1-jjL+jR] && G[gAend-jjL+jR]<4 && jjL<=MAX_SJ_REPEAT_SEARCH) {
        jjL++;
    };

    while ( gAend+jjR+jR+1<mapGen.nGenome && G[gAend+jjR+jR+1]==G[gBstart1+jjR+jR+1] && G[gAend+jjR+jR+1]<4 && jjR<=MAX_SJ_REPEAT_SEARCH) {
        jjR++;
    };

    if (s.jCan<=0) {
        jR-=jjL;
        if (int(trA->exons[trA->nExons-1][EX_L])+jR<1) return -1000005;
        jjR+=jjL;
        jjL=0;
    };

    for (int ii=min(1,jR+1);ii<=max(rGap,jR);ii++) {
        uint64 g1=(ii<=jR) ? (gAend+ii):(gBstart1+ii);
        if (G[g1]<4 && R[rAend+ii]<4) {
            if ( R[rAend+ii]==G[g1] ) {
                if (ii>=1 && ii <=rGap) {
                    s.Score+=scoreMatch;
                    s.nMatch++;
                };
            } else {
                s.Score-=scoreMatch;
                s.nMM++;
                if (ii<1 || ii>rGap) {
                    s.Score-=scoreMatch;
                    s.nMatch--;
                };
            };
        };
    };

    if (mapGen.sjdbN>0) {
        uint64 jS=gAend+jR+1, jE=gBstart1+jR;
        int sjdbInd=binarySearch2(jS,jE,mapGen.sjdbStart,mapGen.sjdbEnd,mapGen.sjdbN);
        if (sjdbInd<0) {
            if (s.Del>=P.align.intronMin) {
                s.Score += P.score.gap + jPen;
            } else {
                s.Score += s.Del*P.score.delBase + P.score.delOpen;
                s.jCan=-1;
                trA->sjAnnot[trA->nExons-1]=0;
            };
        } else {
            s.jCan=mapGen.sjdbMotif[sjdbInd];
            if (mapGen.sjdbMotif[sjdbInd]==0) {
                if (L<=mapGen.sjdbShiftLeft[sjdbInd] || trA->exons[trA->nExons-1][EX_L]<=mapGen.sjdbShiftLeft[sjdbInd]) {
                    //looks redundant with the rAend+jR >= rBend check below, but removing it changes the results
                    return -1000006;
                };
                jR += (int) mapGen.sjdbShiftLeft[sjdbInd];
                if ( rAend+jR >= rBend) {
                    return -1000006;
                };
                jjL=mapGen.sjdbShiftLeft[sjdbInd];
                jjR=mapGen.sjdbShiftRight[sjdbInd];
            };
            trA->sjAnnot[trA->nExons-1]=1;
            trA->sjStr[trA->nExons-1]=mapGen.sjdbStrand[sjdbInd];
            s.Score += P.pGe.sjdbScore;
        };
    } else {
        if (s.Del>=P.align.intronMin) {
            s.Score += P.score.gap + jPen;
        } else {
            s.Score += s.Del*P.score.delBase + P.score.delOpen;
            s.jCan=-1;
            trA->sjAnnot[trA->nExons-1]=0;
        };
    };

    trA->shiftSJ[trA->nExons-1][0]=jjL;
    trA->shiftSJ[trA->nExons-1][1]=jjR;
    trA->canonSJ[trA->nExons-1]=s.jCan;

    if (trA->sjAnnot[trA->nExons-1]==0) {
        if (s.jCan>0) {
             trA->sjStr[trA->nExons-1]=2-s.jCan%2;
        } else {
             trA->sjStr[trA->nExons-1]=0;
        };
    };
    return 0;
}

int stitchInsertion(GapStitch &s, const char *R, const char *G, uint64 rAend, uint64 gAend, uint64 rBend, int rGap, int gGap, Parameters &P)
{
    s.Ins=rGap-gGap;
    s.nIns=1;
    int &jR=s.jR;
    if (gGap==0) {
        jR=0;
    } else if (gGap<0) {
        jR=0;
        for (int ii=0; ii<-gGap; ii++) {
            s.Score -= scoreMatch;
        };
    } else {
        const uint64 Ins=s.Ins;
        int Score1=0; int maxScore1=0;
        for (int jR1=1;jR1<=gGap;jR1++) {
            if (G[gAend+jR1]<4) {
                Score1+=( R[rAend+jR1]==G[gAend+jR1] ) ? scoreMatch:-scoreMatch;
                Score1+=( R[rAend+Ins+jR1]==G[gAend+jR1] ) ? -scoreMatch:+scoreMatch;
            };

            if (Score1>maxScore1 || (Score1==maxScore1 && P.align.insertionFlush.flushRight)) {
                maxScore1=Score1;
                jR=jR1;
            };
        };
        for (int ii=1;ii<=gGap;ii++) {
            uint64 r1=rAend+ii+(ii<=jR ? 0:Ins);
            if (G[gAend+ii]<4 && R[r1]<4) {
                if ( R[r1]==G[gAend+ii] ) {
                    s.Score+=scoreMatch;
                    s.nMatch++;
                } else {
                    s.Score-=scoreMatch;
                    s.nMM++;
                };
            };
        };
    };

    if (P.align.insertionFlush.flushRight) {
        for (; jR<(int)rBend-(int)rAend-(int)s.Ins; jR++ ){
            if (R[rAend+jR+1]!=G[gAend+jR+1] || G[gAend+jR+1]==4) {
                break;
            };
        };
        if (jR==(int)rBend-(int)rAend-(int)s.Ins) {
            return -1000009;
        };
    };
    s.Score += s.Ins*P.score.insBase + P.score.insOpen;
    s.jCan=-2;
    return 0;
}

int stitchSameFragment(int &Score, uint64 rAend, uint64 gAend, uint64 rBstart, uint64 gBstart, uint64 L, uint64 iFragB,
                       Parameters& P, const char* R, Genome &mapGen, Transcript *trA, const uint64 outFilterMismatchNmaxTotal)
{
    const char *G=mapGen.G;
    uint64 gBend=gBstart+L-1;
    uint64 rBend=rBstart+L-1;

    if (rBend<=rAend) return -1000001;
    if (gBend<=gAend && trA->exons[trA->nExons-1][EX_iFrag]==iFragB) return -1000002;

    if (rBstart<=rAend) {
        gBstart+=rAend-rBstart+1;
        rBstart=rAend+1;
        L=rBend-rBstart+1;
    };

    GapStitch s;
    for (uint64 ii=rBstart;ii<=rBend;ii++) s.Score+=scoreMatch;

    int gGap=gBstart-gAend-1;
    int rGap=rBstart-rAend-1;

    s.nMatch=L;
    uint64 gBstart1=gBstart-rGap-1;

    int status=0;
    if ( gGap==0 && rGap==0) {
    } else if ( gGap>0 && rGap>0 && rGap==gGap) {
        stitchEqualGap(s, R, G, rAend, gAend, rGap);
    } else if ( gGap>rGap) {
        status=stitchDeletion(s, R, G, rAend, gAend, rBend, gBstart1, L, rGap, gGap, P, mapGen, trA);
    } else if ( rGap>gGap) {
        status=stitchInsertion(s, R, G, rAend, gAend, rBend, rGap, gGap, P);
    };
    Score=s.Score;
    if (status!=0) return status;

#ifdef COMPILE_FOR_LONG_READS
    if ( (trA->nMM + s.nMM)<=outFilterMismatchNmaxTotal )
#else
    if ( (trA->nMM + s.nMM)<=outFilterMismatchNmaxTotal
                 && ( s.jCan<0 || (s.jCan<7 && s.nMM<= (uint64) P.align.SJstitchMismatchNmax[(s.jCan+1)/2]) ) )
#endif
    {
        trA->nMM += s.nMM;
        trA->nMatch += s.nMatch;

        if (s.Del>=P.align.intronMin) {
            trA->nGap += s.nDel;
            trA->lGap += s.Del;
        } else {
            trA->nDel += s.nDel;
            trA->lDel += s.Del;
        };

        const int jR=s.jR;
        if (s.Del==0 && s.Ins==0) {
            trA->exons[trA->nExons-1][EX_L] += rBend-rAend;
        } else if (s.Del>0) {
            trA->exons[trA->nExons-1][EX_L] += jR;
            trA->exons[trA->nExons][EX_L] = rBend-rAend-jR;
            trA->exons[trA->nExons][EX_R] = rAend+jR+1;
            trA->exons[trA->nExons][EX_G] = gBstart1+jR+1;
            trA->nExons++;
        } else if (s.Ins>0) {
            trA->nIns += s.nIns;
            trA->lIns += s.Ins;
            trA->exons[trA->nExons-1][EX_L] += jR;
            trA->exons[trA->nExons][EX_L] = rBend-rAend-jR-s.Ins;
            trA->exons[trA->nExons][EX_R] = rAend+jR+s.Ins+1;
            trA->exons[trA->nExons][EX_G] = gAend+1+jR;
            trA->canonSJ[trA->nExons-1]=-2;
            trA->sjAnnot[trA->nExons-1]=0;
            trA->nExons++;
        };
        return 0;
    };
    return -1000007;
}

int stitchMates(int &Score, uint64 rAend, uint64 gAend, uint64 rBstart, uint64 gBstart, uint64 L, uint64 iFragB,
                Parameters& P, char* R, Genome &mapGen, Transcript *trA, const uint64 outFilterMismatchNmaxTotal)
{
    char *G=mapGen.G;
    if (P.align.matesGapMax>0 && gBstart > trA->exons[trA->nExons-1][EX_G] + trA->exons[trA->nExons-1][EX_L] + P.align.matesGapMax) {
        return -1000004;
    };

    for (uint64 ii=rBstart;ii<rBstart+L;ii++) Score+=scoreMatch;

    Transcript trExtend;

    trExtend.reset();
    if ( extendAlign(R, G, rAend+1, gAend+1, 1, 1, DEF_readSeqLengthMax, trA->nMatch, trA->nMM, outFilterMismatchNmaxTotal, P.alignFilter.mismatchOverLengthMax,
                     P.align.endsType.ext[trA->exons[trA->nExons-1][EX_iFrag]][1], &trExtend) ) {
        trA->add(&trExtend);
        Score += trExtend.maxScore;
        trA->exons[trA->nExons-1][EX_L] += trExtend.extendL;
    };

    trA->exons[trA->nExons][EX_R] = rBstart;
    trA->exons[trA->nExons][EX_G] = gBstart;
    trA->exons[trA->nExons][EX_L] = L;
    trA->nMatch += L;

    trExtend.reset();
    uint64 extlen=P.align.endsType.ext[iFragB][1] ? DEF_readSeqLengthMax : gBstart-trA->exons[0][EX_G]+trA->exons[0][EX_R];
    if ( extendAlign(R, G, rBstart-1, gBstart-1, -1, -1, extlen, trA->nMatch, trA->nMM, outFilterMismatchNmaxTotal, P.alignFilter.mismatchOverLengthMax,
                     P.align.endsType.ext[iFragB][1], &trExtend) ) {
        trA->add(&trExtend);
        Score += trExtend.maxScore;
        trA->exons[trA->nExons][EX_R] -= trExtend.extendL;
        trA->exons[trA->nExons][EX_G] -= trExtend.extendL;
        trA->exons[trA->nExons][EX_L] += trExtend.extendL;
    };

    trA->canonSJ[trA->nExons-1]=-3;
    trA->sjAnnot[trA->nExons-1]=0;

    trA->nExons++;
    return 0;
}

}

intScore stitchAlignToTranscript(uint64 rAend, uint64 gAend, uint64 rBstart, uint64 gBstart, uint64 L, uint64 iFragB, uint64 sjAB, Parameters& P, char* R, Genome &mapGen, Transcript *trA, const uint64 outFilterMismatchNmaxTotal) {

    if (trA->nExons>=MAX_N_EXONS)
        return -1000010;

    int Score=0;

    if (sjAB!=((uint64) -1) && trA->exons[trA->nExons-1][EX_sjA]==sjAB
            && trA->exons[trA->nExons-1][EX_iFrag]==iFragB && rBstart==rAend+1 && gAend+1<gBstart) {
        int status=stitchAnnotatedJunction(Score, rBstart, gBstart, L, sjAB, P, mapGen, trA);
        if (status!=0) return status;
    } else {
        trA->sjAnnot[trA->nExons-1]=0;
        trA->sjStr[trA->nExons-1]=0;

        int status;
        if (trA->exons[trA->nExons-1][EX_iFrag]==iFragB) {
            status=stitchSameFragment(Score, rAend, gAend, rBstart, gBstart, L, iFragB, P, R, mapGen, trA, outFilterMismatchNmaxTotal);
        } else if (gBstart+trA->exons[0][EX_R]+P.align.endsProtrude.nBasesMax >= trA->exons[0][EX_G] || trA->exons[0][EX_G] < trA->exons[0][EX_R]){
            status=stitchMates(Score, rAend, gAend, rBstart, gBstart, L, iFragB, P, R, mapGen, trA, outFilterMismatchNmaxTotal);
        } else {
            status=-1000008;
        };
        if (status!=0) return status;
    };

    trA->exons[trA->nExons-1][EX_iFrag]=iFragB;
    trA->exons[trA->nExons-1][EX_sjA]=sjAB;

    return Score;
};
