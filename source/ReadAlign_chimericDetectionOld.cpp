#include "IncludeDefine.h"
#include "Parameters.h"
#include "Transcript.h"
#include "ReadAlign.h"
#include "blocksOverlap.h"
using namespace std;
namespace {
uint64 chimericStrand(const Transcript &t)
{
    if (t.intronMotifs[1]==0 && t.intronMotifs[2]==0) {
        return 0;
    } else if ( (t.Str==0) == (t.intronMotifs[1]>0)) {
        return 1;
    };
    return 2;
}

void originalReadSpan(const Transcript &t, uint64 Lread, uint64 readLength0, uint64 &roStart, uint64 &roEnd)
{
    roStart=t.Str==0 ? t.exons[0][EX_R] : Lread - t.exons[t.nExons-1][EX_R] - t.exons[t.nExons-1][EX_L];
    roEnd=t.Str==0 ? t.exons[t.nExons-1][EX_R] + t.exons[t.nExons-1][EX_L] - 1 : Lread - t.exons[0][EX_R] - 1;
    if (roStart>readLength0) roStart--;
    if (roEnd>readLength0) roEnd--;
}

inline char strandBase(const char *G, uint64 pos, uint64 Str)
{
    char b=G[pos];
    if (Str!=0 && b<4) b=3-b;
    return b;
}
}

bool ReadAlign::chimericDetectionOld() {

    if (nTr>P.pCh.mainSegmentMultNmax && nTr!=2)
    {
        return false;
    };

    if ( !(P.pCh.segmentMin>0 && trBest->rLength >= P.pCh.segmentMin
            && ( trBest->exons[trBest->nExons-1][EX_R] + trBest->exons[trBest->nExons-1][EX_L] + P.pCh.segmentMin <= Lread
              || trBest->exons[0][EX_R] >= P.pCh.segmentMin )
             && trBest->intronMotifs[0]==0 && (trBest->intronMotifs[1]==0 || trBest->intronMotifs[2]==0) ) ) {
        return false;
    };

    int chimScoreBest=0,chimScoreNext=0;
    Transcript* trChim1=NULL;
    uint64 chimStrBest=0;
    chimOld.tr[0]=*trBest;
    chimOld.str=chimericStrand(*trBest);
    findChimericPartner(chimScoreBest, chimScoreNext, trChim1, chimStrBest);

    if (!(chimScoreBest >= P.pCh.scoreMin && chimScoreBest+P.pCh.scoreDropMax >= (int) (readLength[0]+readLength[1]) ) ) {
        return false;
    };

    if (nTr>P.pCh.mainSegmentMultNmax) {
        if ( trChim1!=trMult[0] && trChim1!=trMult[1] ) {
            return false;
        };
    };

    if (chimOld.str==0) chimOld.str=chimStrBest;

    chimOld.N=0;
    if (chimScoreNext + P.pCh.scoreSeparation >= chimScoreBest) {
        return false;
    };
    if (chimOld.tr[0].roStart > chimOld.tr[1].roStart) swap (chimOld.tr[0],chimOld.tr[1]);

    uint64 e0 = chimOld.tr[0].Str==1 ? 0 : chimOld.tr[0].nExons-1;
    uint64 e1 = chimOld.tr[1].Str==0 ? 0 : chimOld.tr[1].nExons-1;

    chimOld.repeat0=0;chimOld.repeat1=0;chimOld.j0=0;chimOld.j1=0;chimOld.motif=0;

    chimOld.N=2;
    if ( chimOld.tr[0].exons[e0][EX_iFrag] > chimOld.tr[1].exons[e1][EX_iFrag] ) {
        return false;
    } else if ( chimOld.tr[0].exons[e0][EX_iFrag] < chimOld.tr[1].exons[e1][EX_iFrag] ) {
        chimOld.N=2;
        chimOld.repeat=0;
        chimOld.motif=-1;
        if (chimOld.tr[0].Str==1) {
            chimOld.j0=chimOld.tr[0].exons[e0][EX_G]-1;
        } else {
            chimOld.j0=chimOld.tr[0].exons[e0][EX_G]+chimOld.tr[0].exons[e0][EX_L];
        };
        if (chimOld.tr[1].Str==0) {
            chimOld.j1=chimOld.tr[1].exons[e1][EX_G]-1;
        } else {
            chimOld.j1=chimOld.tr[1].exons[e1][EX_G]+chimOld.tr[1].exons[e1][EX_L];
        };
    } else {
        if (!chimericJunctionInMate(e0, e1, chimScoreBest))
            return false;
        chimericRepeats();
    };

    if ( chimOld.tr[0].Str!=chimOld.tr[1].Str ||  chimOld.tr[0].Chr!=chimOld.tr[1].Chr
            || (chimOld.tr[0].Str==0 ? chimOld.j1-chimOld.j0+1LLU : chimOld.j0-chimOld.j1+1LLU) > (chimOld.motif>=0 ? P.align.intronMax :  P.align.matesGapMax) ) {

        if (chimOld.motif>=0 &&
           (chimOld.tr[0].exons[e0][EX_L]<P.pCh.junctionOverhangMin+chimOld.repeat0 || chimOld.tr[1].exons[e1][EX_L]<P.pCh.junctionOverhangMin+chimOld.repeat1) ) {
            return false;
        };
        return true;
    };

    return false;
};

void ReadAlign::findChimericPartner(int &chimScoreBest, int &chimScoreNext, Transcript* &trChim1, uint64 &chimStrBest)
{
    uint64 roStart1, roEnd1;
    originalReadSpan(*trBest, Lread, readLength[0], roStart1, roEnd1);

    for (uint64 iW=0; iW<nW; iW++) {
        for (uint64 iWt=0; iWt<nWinTr[iW]; iWt++){
            if (trBest!=trAll[iW][0] && iWt>0) break;
            if (trBest==trAll[iW][0] && iWt==0) continue;
            const Transcript &t=*trAll[iW][iWt];
            if (t.intronMotifs[0]>0) continue;
            const uint64 chimStr1=chimericStrand(t);

            if (chimOld.str!=0 && chimStr1!=0 && chimOld.str!=chimStr1) continue;

            uint64 roStart2, roEnd2;
            originalReadSpan(t, Lread, readLength[0], roStart2, roEnd2);

            uint64 chimOverlap = roStart2>roStart1 ?  (roStart2>roEnd1 ? 0 : roEnd1-roStart2+1) : (roEnd2<roStart1 ? 0 : roEnd2-roStart1+1);
            bool diffMates=(roEnd1 < readLength[0] && roStart2 >= readLength[0]) || (roEnd2 < readLength[0] && roStart1 >= readLength[0]);

            if (roEnd1 > P.pCh.segmentMin + roStart1 + chimOverlap && roEnd2> P.pCh.segmentMin + roStart2 + chimOverlap
                && ( diffMates || ( (roEnd1 + P.pCh.segmentReadGapMax + 1) >= roStart2 && (roEnd2 + P.pCh.segmentReadGapMax + 1) >= roStart1 ) ) ) {

                int chimScore=trBest->maxScore + t.maxScore - (int)chimOverlap;

                uint64 overlap1=0;
                if (iWt>0 && chimScoreBest>0)
                {
                    overlap1=blocksOverlap(chimOld.tr[1],*trAll[iW][iWt]);
                };

                if (chimScore > chimScoreBest) {
                    chimOld.tr[1]=t;
                    trChim1=trAll[iW][iWt];
                    if (overlap1==0)
                    {
                        chimScoreNext=chimScoreBest;
                    };
                    chimScoreBest=chimScore;
                    chimOld.tr[1].roStart = chimOld.tr[1].roStr ==0 ? chimOld.tr[1].rStart : Lread - chimOld.tr[1].rStart - chimOld.tr[1].rLength;
                    chimOld.tr[1].cStart  = chimOld.tr[1].gStart - mapGen.chrStart[chimOld.tr[1].Chr];
                    chimStrBest=chimStr1;
                } else if (chimScore>chimScoreNext && overlap1==0) {
                    chimScoreNext=chimScore;
                };
            };
        };
    };
}

bool ReadAlign::chimericJunctionInMate(uint64 e0, uint64 e1, int &chimScoreBest)
{
    if (!(chimOld.tr[0].exons[e0][EX_L]>=P.pCh.junctionOverhangMin && chimOld.tr[1].exons[e1][EX_L]>=P.pCh.junctionOverhangMin )) {
        return false;
    };
    const char *G=mapGen.G;
    const uint64 str0=chimOld.tr[0].Str, str1=chimOld.tr[1].Str;
    uint64 roStart0 = str0==0 ? chimOld.tr[0].exons[e0][EX_R] : Lread - chimOld.tr[0].exons[e0][EX_R] - chimOld.tr[0].exons[e0][EX_L];
    uint64 roStart1 = str1==0 ? chimOld.tr[1].exons[e1][EX_R] : Lread - chimOld.tr[1].exons[e1][EX_R] - chimOld.tr[1].exons[e1][EX_L];

    auto pos0=[&](uint64 jR, int64 d) -> uint64 {
        return str0==0 ? chimOld.tr[0].exons[e0][EX_G]+jR+d : chimOld.tr[0].exons[e0][EX_G]+chimOld.tr[0].exons[e0][EX_L]-1-jR-d;
    };
    auto pos1=[&](uint64 jR, int64 d) -> uint64 {
        return str1==0 ? chimOld.tr[1].exons[e1][EX_G]-roStart1+roStart0+jR+d : chimOld.tr[1].exons[e1][EX_G]+chimOld.tr[1].exons[e1][EX_L]-1+roStart1-roStart0-jR-d;
    };

    uint64 jR, jRbest=0;
    int jScore=0,jMotif=0,jScoreBest=-999999,jScoreJ=0;
    uint64 jRmax = roStart1+chimOld.tr[1].exons[e1][EX_L];
    jRmax = jRmax>roStart0 ? jRmax-roStart0-1 : 0;
    if (jRmax == 0) {
        return false;
    };
    for (jR=0; jR<jRmax; jR++) {

        if (jR==readLength[0]) jR++;

        char bR=Read1[0][roStart0+jR];
        char b0=strandBase(G, pos0(jR,0), str0);
        char b1=strandBase(G, pos1(jR,0), str1);

        if ( ( P.pCh.filter.genomicN && (b0>3 || b1>3) ) || bR>3) {
            chimOld.N=0;
            break;
        };

        char b01=strandBase(G, pos0(jR,1), str0);
        char b02=strandBase(G, pos0(jR,2), str0);
        char b11=strandBase(G, pos1(jR,-1), str1);
        char b12=strandBase(G, pos1(jR,0), str1);

        jMotif=0;
        if (b01==2 && b02==3 && b11==0 && b12==2) {
            if (chimOld.str!=2) {
                jMotif=1;
            };
        } else if(b01==1 && b02==3 && b11==0 && b12==1) {
            if (chimOld.str!=1) {
                jMotif=2;
            };
        };

        if (bR==b0 && bR!=b1) {
            jScore++;
        } else if (bR!=b0 && bR==b1) {
            jScore--;
        };

        jScoreJ =jMotif==0 ? jScore +  P.pCh.scoreJunctionNonGTAG : jScore ;

        if ( jScoreJ > jScoreBest || (jScoreJ == jScoreBest && jMotif>0) ) {
            chimOld.motif=jMotif;
            jRbest=jR;
            jScoreBest=jScoreJ;
        };
    };
    if ( chimOld.N==0) {
        return false;
    };

    if (chimOld.motif==0) {
        chimScoreBest += 1+P.pCh.scoreJunctionNonGTAG;
        if ( !(chimScoreBest >= P.pCh.scoreMin && chimScoreBest+P.pCh.scoreDropMax >= (int) (readLength[0]+readLength[1])) ) {
            return false;
        };
    };

    if (str0==1) {
        chimOld.tr[0].exons[e0][EX_R] +=chimOld.tr[0].exons[e0][EX_L]-jRbest-1;
        chimOld.tr[0].exons[e0][EX_G] +=chimOld.tr[0].exons[e0][EX_L]-jRbest-1;
        chimOld.tr[0].exons[e0][EX_L]=jRbest+1;
        chimOld.j0=chimOld.tr[0].exons[e0][EX_G]-1;
    } else {
        chimOld.tr[0].exons[e0][EX_L]=jRbest+1;
        chimOld.j0=chimOld.tr[0].exons[e0][EX_G]+chimOld.tr[0].exons[e0][EX_L];
    };

    if (str1==0) {
        chimOld.tr[1].exons[e1][EX_R] +=roStart0+jRbest+1-roStart1;
        chimOld.tr[1].exons[e1][EX_G] +=roStart0+jRbest+1-roStart1;
        chimOld.tr[1].exons[e1][EX_L]=roStart1+chimOld.tr[1].exons[e1][EX_L]-roStart0-jRbest-1;
        chimOld.j1=chimOld.tr[1].exons[e1][EX_G]-1;
    } else {
        chimOld.tr[1].exons[e1][EX_L]=roStart1+chimOld.tr[1].exons[e1][EX_L]-roStart0-jRbest-1;
        chimOld.j1=chimOld.tr[1].exons[e1][EX_G]+chimOld.tr[1].exons[e1][EX_L];
    };
    return true;
}

void ReadAlign::chimericRepeats()
{
    const char *G=mapGen.G;
    const uint64 str0=chimOld.tr[0].Str, str1=chimOld.tr[1].Str;
    uint64 jR;
    for (jR=0;jR<100;jR++) {
        char b0=strandBase(G, str0==0 ? chimOld.j0+jR : chimOld.j0-jR, str0);
        char b1=strandBase(G, str1==0 ? chimOld.j1+1+jR : chimOld.j1-1-jR, str1);
        if (b0!=b1) break;
    };
    chimOld.repeat1=jR;
    for (jR=0;jR<100;jR++) {
        char b0=strandBase(G, str0==0 ? chimOld.j0-1-jR : chimOld.j0+1+jR, str0);
        char b1=strandBase(G, str1==0 ? chimOld.j1-jR : chimOld.j1+jR, str1);
        if (b0!=b1) break;
    };
    chimOld.repeat0=jR;
}
