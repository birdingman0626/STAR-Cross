#include "SpliceGraph.h"
#define macro_CompareScore(score1,scoreMax,dirInd,dirIndMax)	if(score1>scoreMax){dirIndMax=dirInd;scoreMax=score1;}
using namespace std;
SpliceGraph::typeAlignScore SpliceGraph::swScoreSpliced
                            (const char *readSeq, const uint32 readLen, const SuperTranscript &superTr, vector<array<uint32,2>> &cigar)
{
    typeAlignScore scoreMaxGlobal = swFillMatrix(readSeq, readLen, superTr);
    swTraceback(readSeq, readLen, superTr, cigar);
    return scoreMaxGlobal;
};

SpliceGraph::typeAlignScore SpliceGraph::swFillMatrix(const char *readSeq, const uint32 readLen, const SuperTranscript &superTr)
{
    
    uint32 superTrLen = superTr.length;

    typeAlignScore scoreMaxGlobal = 0;
    
    int32 iDonor=0;
    int32 iAcceptor=0;
    bool sjYes=superTr.sjC.size() > 0;
    
    typeAlignScore *scoreColumn, *scoreColumnPrev;
    uint32 iTwoColumn = 0;
    scoreColumn = scoreTwoColumns[iTwoColumn];
    for(uint32 ii = 0; ii <= readLen; ii++){
        scoreColumn[ii] = 0;
    };
    
	uint32 matIndex=0;
    
    for(uint32 col=0; col<superTrLen; col++) {
        scoreColumnPrev = scoreColumn;
        iTwoColumn = iTwoColumn==0 ? 1 : 0;
        scoreColumn = scoreTwoColumns[iTwoColumn];
        
        uint32 sjN=0;
        if (sjYes) {
            while (iAcceptor < (int32) superTr.sjC.size() && col==superTr.sjC[iAcceptor][1]) {
                sjDindex[sjN]=superTr.sjC[iAcceptor][2];
                ++sjN;
                ++iAcceptor;
            };
            
            if (iDonor < (int32) superTr.sjDonor.size() && col==superTr.sjDonor[iDonor]) {
                scoreColumn=scoringMatrix[iDonor];
                ++iDonor;
            };
        };
        
        scoreColumn[0] = 0;
        for(uint64 row = 1; row <= readLen; row++) {
			
			uint8 dirIndMax = 0 ;
			typeAlignScore scoreMax = 0;
			typeAlignScore score1;
			
			score1 = scoreColumn[row-1] + gapPenalty;
			macro_CompareScore(score1,scoreMax,1,dirIndMax);
			
			score1 = scoreColumnPrev[row] + gapPenalty;
			macro_CompareScore(score1,scoreMax,2,dirIndMax);
			
			score1 = scoreColumnPrev[row-1] + (readSeq[row-1] == superTr.seqP[col] ? matchScore : misMatchPenalty);
			macro_CompareScore(score1,scoreMax,3,dirIndMax);
			
            for(uint32 ii = 0; ii < sjN; ii++) {
                score1 = scoringMatrix[sjDindex[ii]][row] + gapPenalty;
				macro_CompareScore(score1,scoreMax,4+ii*2,dirIndMax);
				
                score1 = scoringMatrix[sjDindex[ii]][row - 1] + (readSeq[row - 1] == superTr.seqP[col] ? matchScore : misMatchPenalty);
				macro_CompareScore(score1,scoreMax,5+ii*2,dirIndMax);				
            };
			
			directionMatrix[matIndex]=dirIndMax;
            ++matIndex;

            scoreColumn[row] = scoreMax;
            if(scoreMaxGlobal < scoreMax) {
                scoreMaxGlobal = scoreMax;
                alignInfo.aEnd[0] = row;                
                alignInfo.aEnd[1] = col;
            };
        };
    };
    alignInfo.aEnd[0]--;
    return scoreMaxGlobal;
};

void SpliceGraph::swTraceback(const char *readSeq, const uint32 readLen, const SuperTranscript &superTr, vector<array<uint32,2>> &cigar)
{
    
    cigar.clear();
    cigar.reserve(readLen);
    int32 row = alignInfo.aEnd[0];
    int32 col = alignInfo.aEnd[1];
    
    alignInfo.nMap=0;
    alignInfo.nMM=0;
    alignInfo.nI=0;
    alignInfo.nD=0;
    alignInfo.nSJ=0;
    int32 iAcceptor=superTr.sjC.size()-1;
    
    if (row!=(int32)readLen-1)
        cigar.push_back({BAM_CIGAR_S, readLen-1-row}); 
    
    uint32 cigarOp=0, cigarLen=0, cigarOpPrev=(uint32)-1;
    uint32 sjGap=0;
    while(col >= 0 && row >= 0) {
        uint32 dir1= (uint32) directionMatrix[row+col*readLen];
        
        if (dir1==0)
            break;
        
        switch (dir1) 
        {
            case 1:
                --row;
                alignInfo.nI++;
                cigarOp=BAM_CIGAR_I;
                break;
            case 2:
                --col;
                alignInfo.nD++;
                cigarOp=BAM_CIGAR_D;
                break;
            case 3:
                alignInfo.nMap++;
                alignInfo.nMM += (uint32)(readSeq[row]!=superTr.seqP[col]);
                cigarOp=BAM_CIGAR_M;
                --row;
                --col;                  
                break;
            default:
                alignInfo.nSJ++;
                while (iAcceptor+1!=0 && col <= (int32)superTr.sjC[iAcceptor][1]) {
                    --iAcceptor;
                };
                
                if ((dir1-4)%2 == 1) {
                    alignInfo.nMap++;
                    alignInfo.nMM+=(uint32)(readSeq[row]!=superTr.seqP[col]);
                    --row;
                    cigarOp=BAM_CIGAR_M;
                } else {
                    alignInfo.nD++;
                    cigarOp=BAM_CIGAR_D;
                };
                
                sjGap=col;
                col=superTr.sjDonor[ superTr.sjC[iAcceptor+1+(dir1-4)/2][2] ];
                sjGap=sjGap-col-1;
        };
        
        if (cigarOp!=cigarOpPrev) {
            if (cigarLen>0)
                cigar.push_back({cigarOpPrev, cigarLen});
            cigarLen=0;
            cigarOpPrev=cigarOp;
        };
        ++cigarLen;
        if (sjGap>0) {
            cigar.push_back({cigarOp, cigarLen});
            cigar.push_back({BAM_CIGAR_N, sjGap});
            cigarLen=0;
            cigarOpPrev=(uint32)-1;
            sjGap=0;
        };
    };
    
    if (cigarLen>0)
        cigar.push_back({cigarOp, cigarLen});
        
    ++row;
    ++col;
    alignInfo.aStart[0]=row;
    alignInfo.aStart[1]=col;        
    if (row>0)
        cigar.push_back({BAM_CIGAR_S, (uint32)row}); 
        
    std::reverse(cigar.begin(), cigar.end());
};
