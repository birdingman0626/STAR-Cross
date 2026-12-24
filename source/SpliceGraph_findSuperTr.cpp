#include "SpliceGraph.h"
#include "sjAlignSplit.h"
#include "ReadAlign.h"
using namespace std;
void SpliceGraph::findSuperTr(const char *readSeq, const char *readSeqRevCompl, const uint32 readLen, const string &readName, Genome &mapGen)
{
		
	float seedCoverageThreshold = 0.02f;
	float seedCoverageMinToMax = 0.5;
	uint32 seedMultMax = P.seed.multimapNmax;
    uint32 seedSpacing = 1;
	uint32 seedLen=mapGen.pGe.gSAindexNbases;
    
    vector<uint32> seedSuperTr;
	seedSuperTr.reserve(seedMultMax);
    memset(superTrSeedCount,0,sizeof(superTrSeedCount[0])*2*superTrome.N);
    
    for (uint32 iseed=0; iseed+seedLen<=readLen; iseed+=seedSpacing) {//loop through seeds that fit in the read: past its end the buffer holds stale bytes
        uint64 ind1=0;
        for (uint32 ii=iseed; ii<iseed+seedLen; ii++) {
            uint64 b=(uint64) readSeq[ii];
            if (b>3) {
                continue;
            } else {
                ind1 <<= 2;
                ind1 += b;
            };
        };
        uint64 iSA1=mapGen.SAi[mapGen.genomeSAindexStart[seedLen-1]+ind1];
        if ( (iSA1 & mapGen.SAiMarkAbsentMaskC) != 0) {
            continue;
        };
        uint64 iSA2;
        if (mapGen.genomeSAindexStart[seedLen-1]+ind1+1 < mapGen.genomeSAindexStart[seedLen]) {
            iSA2=((mapGen.SAi[mapGen.genomeSAindexStart[seedLen-1]+ind1+1] & mapGen.SAiMarkNmask) & mapGen.SAiMarkAbsentMask) - 1;
        } else {
            iSA2=mapGen.nSA-1;
        };

		if (iSA2-iSA1>=seedMultMax)
			continue;
		
		seedSuperTr.clear();
		seedSuperTr.resize(iSA2-iSA1+1);
        for (uint64 isa=iSA1;isa<=iSA2;isa++) {
            uint64 a1 = mapGen.SA[isa];
            uint64 aStr = a1 >> mapGen.GstrandBit;
            a1 = a1 & mapGen.GstrandMask;
            if (aStr==1)
                a1 = mapGen.nGenome - (seedLen+a1);
            
            if (a1>=mapGen.sjGstart) {
                uint64 a1D, aLengthD, a1A, aLengthA, sj1;
                if ( sjAlignSplit(a1, seedLen, mapGen, a1D, aLengthD, a1A, aLengthA, sj1) ) {
                    a1=a1D;
                } else {
                    continue;
                };
            };
            
            seedSuperTr[isa-iSA1]=(uint32)(aStr*superTrome.N  + mapGen.chrBin[a1 >> mapGen.pGe.gChrBinNbits]);
        };
		
		sort(seedSuperTr.begin(),seedSuperTr.end());
		uint32 su1prev=(uint32)-1;
		for (auto &su1 : seedSuperTr) {
			if (su1!=su1prev) {
				superTrSeedCount[su1]++;
				su1prev=su1;
			};
		};
			
    };
	
    typeSuperTrSeedCount countMax=0;
    for (uint32 ii=0; ii<2*superTrome.N; ii++) {
        countMax=max(superTrSeedCount[ii], countMax);
    };
    
    if (countMax<readLen*seedCoverageThreshold/seedSpacing)
        return;
    
    uint32 nSuperTr=0;
    uint32 maxMaxScore=0;
    for (uint32 ii=0; ii<superTrome.N; ii++) {
				
        uint32 sutr1=ii%superTrome.N;
        uint32 str1=ii/superTrome.N;
		
		if (superTrSeedCount[ii] < readLen*seedCoverageThreshold/seedSpacing || superTrSeedCount[ii]<countMax*seedCoverageMinToMax) {
			continue;
        };

		if (readLen>=100000 || superTrome.superTrs[sutr1].length*readLen>=1000000000) {
			continue;		
        };
                
        RA->trAll[nSuperTr]=RA->trArrayPointer+nSuperTr;
        RA->nWinTr[nSuperTr]=1;
        Transcript &trA = *RA->trAll[nSuperTr][0];
        trA=*RA->trInit;
        trA.Chr=sutr1;
        trA.Str=str1;
        
		uint32 swScore = 0;
        swScore = swScoreSpliced((str1==0 ? readSeq : readSeqRevCompl), readLen, superTrome.superTrs[sutr1], trA.cigar);
        
		cout << readName <<'\t'<< sutr1 <<'\t'<< str1 <<'\t'<< superTrome.superTrs[sutr1].length <<'\t'<< readLen <<'\t'<< float(superTrSeedCount[ii])/readLen*seedSpacing <<'\t'<<  
				float(superTrSeedCount[ii])/countMax <<'\t'<<
                swScore <<'\t'<< float(swScore)/readLen <<'\t'<< alignInfo.aStart[0] <<'\t'<< alignInfo.aEnd[0] <<'\t'<< alignInfo.aStart[1] <<'\t'<< alignInfo.aEnd[1] << endl;
        
        trA.maxScore=swScore;
        trA.nMatch=swScore;
        trA.nExons=0;
        trA.gStart=mapGen.chrStart[trA.Chr]+alignInfo.aStart[1];
        trA.nMM=alignInfo.nMM;
        trA.lIns=alignInfo.nI;
        trA.lDel=alignInfo.nD;
        trA.rLength=alignInfo.nMap;

        if (swScore>maxMaxScore) {
            maxMaxScore=swScore;
            RA->trBest=&trA;
        };
        nSuperTr++;
    };
    RA->nW=nSuperTr;
    return;
};

