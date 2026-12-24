#include "ReadAlign.h"
#include "SequenceFuns.h"
#include "PairedReadMerger.h"
using namespace std;
void ReadAlign::peOverlapMergeMap() {

    if (!P.peOverlap.yes || P.readNmates!=2) {
        peOv.yes=false;
        return;
    };


    peMergeRA->copyRead(*this);
    peMergeRA->peMergeMates();
    peOv=peMergeRA->peOv;
    peOv.yes=false;

    if (peOv.nOv==0) {
        return;
    };

    peMergeRA->mapOneRead();
    if (peMergeRA->nW==0) {
        return;
    };

    intScore peScore=trBest->maxScore;

    peMergeRA->peOv=peOv;
    peOverlapSEtoPE(*peMergeRA);


    chimericDetectionPEmerged(*peMergeRA);

    if (peScore<=trBest->maxScore || chimRecord) {
        peOv.yes=true;
    };

    return;
};

void ReadAlign::peMergeMates() {

    const auto merged=mergePairedRead(Read1[0],DEF_readSeqLengthMax+1,
        readLength[0],readLength[1],P.peOverlap.NbasesMin,P.peOverlap.MMp);
    peOv.nOv=merged.overlap;
    if (!peOv.nOv) return;
    peOv.mateStart[0]=merged.mateStart[0];
    peOv.mateStart[1]=merged.mateStart[1];
    Lread=merged.length;
    readLength[0]=Lread;
    readLength[1]=0;
    readLengthOriginal[0]=Lread;
    readLengthOriginal[1]=0;
    readNmates=1;

    complementSeqNumbers(Read1[0],Read1[1],Lread);
    for (uint64 ii=0;ii<Lread;ii++) {
        Read1[2][Lread-ii-1]=Read1[1][ii];
    };

    return;
};

void Transcript::peOverlapSEtoPE(uint64* mateStart, const Transcript &t) {

    uint64 mLen[2];
    mLen[0]=readLength[t.Str];
    mLen[1]=readLength[1-t.Str];

    uint64 mSta2[2];
    mSta2[0]=0;
    mSta2[1]=mLen[0]+1;

    uint64 mSta[2];
    mSta[0]=mateStart[0];
    mSta[1]=mateStart[1];
    if (t.Str==1) {
	for (uint64 ii=0;ii<2;ii++) {
            mSta[ii]=t.Lread-readLength[ii]-mSta[ii];
        };
        swap(mSta[0],mSta[1]);
    };

    uint64 mEnd[2];
    mEnd[0]=mSta[0]+mLen[0];
    mEnd[1]=mSta[1]+mLen[1];

    nExons=0;
    for (uint64 imate=0; imate<2; imate++) {
        for (uint64 iex=0; iex<t.nExons; iex++) {
            if (t.exons[iex][EX_R] >= mEnd[imate] || t.exons[iex][EX_R]+t.exons[iex][EX_L] <= mSta[imate]) {
                continue;
            };

            exons[nExons][EX_iFrag]=(imate==0 ? t.Str : 1-t.Str);
            exons[nExons][EX_sjA]=t.exons[iex][EX_sjA];
            if (iex<t.nExons-1) {
                canonSJ[nExons]=t.canonSJ[iex];
                sjAnnot[nExons]=t.sjAnnot[iex];
                sjStr[nExons]=t.sjStr[iex];
                shiftSJ[nExons][0]=t.shiftSJ[iex][0];
                shiftSJ[nExons][1]=t.shiftSJ[iex][1];
            };
            if (t.exons[iex][EX_R]>=mSta[imate]) {
                exons[nExons][EX_G]=t.exons[iex][EX_G];
                exons[nExons][EX_L]=t.exons[iex][EX_L];
                exons[nExons][EX_R]=t.exons[iex][EX_R]-mSta[imate]+mSta2[imate];
            } else {
                exons[nExons][EX_R]=mSta2[imate];
                uint64 delta=mSta[imate]-t.exons[iex][EX_R];
                exons[nExons][EX_L]=t.exons[iex][EX_L]-delta;
                exons[nExons][EX_G]=t.exons[iex][EX_G]+delta;
            };

            if (t.exons[iex][EX_R]+t.exons[iex][EX_L] > mEnd[imate]) {
                exons[nExons][EX_L]-=t.exons[iex][EX_R]+t.exons[iex][EX_L]-mEnd[imate];
            };

            ++nExons;
            if (nExons>MAX_N_EXONS) {
                maxScore=0;
                nExons=0;
                return;
            };
        };
        canonSJ[nExons-1]=-3;
        sjAnnot[nExons-1]=0;
        sjStr[nExons-1]=0;
        shiftSJ[nExons-1][0]=0;
        shiftSJ[nExons-1][1]=0;
    };

    for (uint64 ii=0;ii<3;ii++) {
        intronMotifs[ii]=t.intronMotifs[ii];
    };
    sjMotifStrand=t.sjMotifStrand;
    Chr=t.Chr;
    Str=t.Str;
    roStr=t.roStr;
    gStart=t.gStart;
    gLength=t.gLength;
    cStart=t.cStart;

    rLength=0;
    for (uint64 iex=0;iex<nExons;iex++) {
        rLength += exons[iex][EX_L];
    };
    mappedLength=rLength ;
    rStart = exons[0][EX_R];
    roStart = (roStr == 0) ? rStart : Lread - rStart - rLength;

    nGap=t.nGap;
    lGap=t.lGap;
    nDel=t.nDel;
    nIns=t.nIns;
    lDel=t.nDel;
    lIns=t.lIns;

    nUnique=t.nUnique;
    nAnchor=t.nAnchor;

    return;
};

void ReadAlign::peOverlapSEtoPE(ReadAlign &seRA) {

    uint64 trNtotal=0;
    intScore bestScore=-10*Lread;
    trBest=trArray;
    
    uint64 iW1=0;
    for (uint64 iW=0; iW<seRA.nW; iW++) {
        trAll[iW1]=trArrayPointer+trNtotal;
        uint64 iTr1=0;
        for (uint64 iTr=0; iTr<seRA.nWinTr[iW]; iTr++) {
            *trAll[iW1][iTr1]=*trInit;
            
            trAll[iW1][iTr1]->peOverlapSEtoPE(peOv.mateStart, *seRA.trAll[iW][iTr]);
            if (trAll[iW1][iTr1]->nExons==0)
                continue;
            
            trAll[iW1][iTr1]->alignScore(Read1,mapGen.G,P);
            if (trAll[iW1][iTr1]->maxScore > trAll[iW1][0]->maxScore) {
                swap(trAll[iW][iTr1],trAll[iW][0]);
            };
            
            ++iTr1;
            ++trNtotal;            
        };
        if (iTr1>0) {
            nWinTr[iW1]=iTr1;
            if (trAll[iW1][0]->maxScore > bestScore) {
                trBest=trAll[iW1][0];
                bestScore=trBest->maxScore;
            };            
            ++iW1;
        };
    };

    nW=iW1;
    return;
};

void ReadAlign::peOverlapChimericSEtoPE(const Transcript *seTrIn1, const Transcript *seTrIn2, Transcript *peTrOut1, Transcript *peTrOut2) {

    Transcript tempTrChim[2];
    tempTrChim[0]=*trInit;
    tempTrChim[1]=*trInit;
    tempTrChim[0].peOverlapSEtoPE(peOv.mateStart,*seTrIn1);
    tempTrChim[1].peOverlapSEtoPE(peOv.mateStart,*seTrIn2);

    uint64 segLen[2][2];
    uint64 segEx[2];
    uint64 i1=0,i2=0;
    uint64 posOfJunctionInRead=0;
    for (uint64 ii=0; ii<2; ii++) {
        segLen[ii][0]=0;
        segLen[ii][1]=0;
        for (uint64 iex=0; iex<tempTrChim[ii].nExons; iex++) {
            if (tempTrChim[ii].exons[iex][EX_iFrag]==tempTrChim[ii].exons[0][EX_iFrag]) {
                segLen[ii][0]+=tempTrChim[ii].exons[iex][EX_L];
                segEx[ii]=iex;
            } else {
                segLen[ii][1]+=tempTrChim[ii].exons[iex][EX_L];
            };
        };

        uint64 readLen0=readLengthOriginal[tempTrChim[ii].exons[0][EX_iFrag]];
        uint64 readLen1=readLengthOriginal[1-tempTrChim[ii].exons[0][EX_iFrag]];
        for (uint64 jj=0; jj<2; jj++) {
            uint64 curPosOfJunctionInRead = tempTrChim[ii].exons[jj][EX_R]>readLen0 ? readLen0+readLen1+1-tempTrChim[ii].exons[jj][EX_R] : tempTrChim[ii].exons[jj][EX_R];
            if (segLen[ii][jj]<segLen[i1][i2] || (segLen[ii][jj]==segLen[i1][i2] && curPosOfJunctionInRead>posOfJunctionInRead)) {
                posOfJunctionInRead=curPosOfJunctionInRead;
                i1=ii;
                i2=jj;
            };
        };
    };

    if (i2==1) {
        tempTrChim[i1].nExons=segEx[i1]+1;
    } else {
        for (uint64 iex=0; iex<tempTrChim[i1].nExons; iex++) {
            uint64 iex1=iex+segEx[i1]+1;
            for (uint64 ii=0; ii<EX_SIZE; ii++) {
                tempTrChim[i1].exons[iex][ii]=tempTrChim[i1].exons[iex1][ii];
            };
            tempTrChim[i1].canonSJ[iex]=tempTrChim[i1].canonSJ[iex1];
            tempTrChim[i1].sjAnnot[iex]=tempTrChim[i1].sjAnnot[iex1];
            tempTrChim[i1].sjStr[iex]=tempTrChim[i1].sjStr[iex1];
            tempTrChim[i1].shiftSJ[iex][0]=tempTrChim[i1].shiftSJ[iex1][0];
            tempTrChim[i1].shiftSJ[iex][1]=tempTrChim[i1].shiftSJ[iex1][1];
        };
        tempTrChim[i1].nExons=tempTrChim[i1].nExons-segEx[i1]-1;
    };

    *peTrOut1=tempTrChim[0];
    *peTrOut2=tempTrChim[1];
    return;
};

