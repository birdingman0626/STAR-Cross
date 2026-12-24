#include "sjdbPrepare.h"
#include "streamFuns.h"
#include "ErrorWarning.h"
#include "serviceFuns.cpp"
#include "uninitArray.h"
using namespace std;

namespace {
struct JunctionArrays {
    uint64 *sjdbS, *sjdbE;
    uint8 *sjdbMotif, *sjdbShiftLeft, *sjdbShiftRight;
};

uint8 junctionMotif(const char *G, uint64 sjS, uint64 sjE) {
    if ( G[sjS]==2 && G[sjS+1]==3 && G[sjE-1]==0 && G[sjE]==2) {
        return 1;
    } else if ( G[sjS]==1 && G[sjS+1]==3 && G[sjE-1]==0 && G[sjE]==1) {
        return 2;
    } else if ( G[sjS]==2 && G[sjS+1]==1 && G[sjE-1]==0 && G[sjE]==2) {
        return 3;
    } else if ( G[sjS]==1 && G[sjS+1]==3 && G[sjE-1]==2 && G[sjE]==1) {
        return 4;
    } else if ( G[sjS]==0 && G[sjS+1]==3 && G[sjE-1]==0 && G[sjE]==1) {
        return 5;
    } else if ( G[sjS]==2 && G[sjS+1]==3 && G[sjE-1]==0 && G[sjE]==3) {
        return 6;
    } else {
        return 0;
    };
}

void locateJunctions(SjdbClass &sjdbLoci, Parameters &P, uint64 nGenomeReal, Genome &mapGen, const JunctionArrays &sj) {
    char *G=mapGen.G;
    uint64 *sjdbS=sj.sjdbS, *sjdbE=sj.sjdbE;
    uint8 *sjdbMotif=sj.sjdbMotif, *sjdbShiftLeft=sj.sjdbShiftLeft, *sjdbShiftRight=sj.sjdbShiftRight;

    string chrOld="";
    uint64 iChr=0;
    for (uint64 ii=0;ii<sjdbLoci.chr.size();ii++) {
        if (chrOld!=sjdbLoci.chr.at(ii)) {
            for (iChr=0;iChr<mapGen.nChrReal;iChr++) {
                if (sjdbLoci.chr.at(ii)==mapGen.chrName[iChr]) break;
            };
            if (iChr>=mapGen.nChrReal) {
                ostringstream errOut;
                errOut << "EXITING because of FATAL error, the sjdb chromosome " << sjdbLoci.chr.at(ii) << " is not found among the genomic chromosomes\n";
                errOut << "SOLUTION: fix your file(s) --sjdbFileChrStartEnd or --sjdbGTFfile, offending junction:" <<sjdbLoci.chr.at(ii)<<"\t"<<sjdbLoci.start.at(ii)<<"\t"<<sjdbLoci.end.at(ii)<<"\n";
                exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
            };
            chrOld=sjdbLoci.chr.at(ii);
        };

        sjdbS[ii] = sjdbLoci.start.at(ii) + mapGen.chrStart[iChr] - 1;
        sjdbE[ii] = sjdbLoci.end.at(ii)   + mapGen.chrStart[iChr] - 1;

        sjdbMotif[ii]=junctionMotif(G, sjdbS[ii], sjdbE[ii]);
        uint64 jjL=0,jjR=0;
        while ( jjL <= sjdbS[ii]-1 && G[sjdbS[ii]-1-jjL]==G[sjdbE[ii]-jjL] && G[sjdbS[ii]-1-jjL]<4 && jjL<255) {
            jjL++;
        };
        sjdbShiftLeft[ii]=jjL;

        while ( sjdbS[ii]+jjR < nGenomeReal && G[sjdbS[ii]+jjR]==G[sjdbE[ii]+1+jjR] && G[sjdbS[ii]+jjR]<4 && jjR<255) {
            jjR++;
        };
        sjdbShiftRight[ii]=jjR;


        if (jjR==255 || jjL==255) {
            P.inOut->logMain << "WARNING: long repeat for junction # " << ii+1 <<" : " \
                    << sjdbLoci.chr.at(ii) <<" "<<sjdbS[ii] - mapGen.chrStart[iChr] + 1 <<" "<< sjdbE[ii] - mapGen.chrStart[iChr] + 1 \
                    << "; left shift = "<< (int) sjdbShiftLeft[ii] <<"; right shift = "<< (int) sjdbShiftRight[ii] <<"\n";
        };

        sjdbS[ii]-=sjdbShiftLeft[ii];
        sjdbE[ii]-=sjdbShiftLeft[ii];
    };
}

void sortJunctionsByStrand(SjdbClass &sjdbLoci, uint64 nGenomeReal, const JunctionArrays &sj, uint64 *sjdbSort) {
    for (uint64 ii=0;ii<sjdbLoci.chr.size();ii++) {
        uint64 shift1=0;
        switch (sjdbLoci.str.at(ii)) {
            case '+':
                shift1=0;
                break;
            case '-':
                shift1=nGenomeReal;
                break;
            default:
                shift1=2*nGenomeReal;
        };
        sjdbSort[ii*3]=sj.sjdbS[ii]+shift1;
        sjdbSort[ii*3+1]=sj.sjdbE[ii]+shift1;
        sjdbSort[ii*3+2]=ii;
    };

    qsort((void *) sjdbSort, sjdbLoci.chr.size(), sizeof(uint64)*3, funCompareUint2);
}

uint64 collapseSameStrandDuplicates(SjdbClass &sjdbLoci, const JunctionArrays &sj, const uint64 *sjdbSort, uint64 *I) {
    const uint64 *sjdbS=sj.sjdbS, *sjdbE=sj.sjdbE;
    const uint8 *sjdbMotif=sj.sjdbMotif, *sjdbShiftLeft=sj.sjdbShiftLeft;
    uint64 nsj=0;
    for (uint64 ii=0;ii<sjdbLoci.chr.size();ii++) {
        uint64 isj=sjdbSort[ii*3+2];

        uint64 isj0=0;
        if (nsj>0)
        {
            isj0=I[nsj-1];
        };

        if (nsj==0 || sjdbS[isj]!=sjdbS[isj0] || sjdbE[isj]!=sjdbE[isj0])
        {
            I[nsj++]=isj;
        } else if (sjdbLoci.priority.at(isj)<sjdbLoci.priority.at(isj0))
        {
        } else if (sjdbLoci.priority.at(isj)>sjdbLoci.priority.at(isj0))
        {
            I[nsj-1]=isj;
        } else if ( (sjdbMotif[isj]>0 && sjdbMotif[isj0]==0) \
              || ( ((sjdbMotif[isj]>0) == (sjdbMotif[isj0]>0)) && sjdbShiftLeft[isj]<sjdbShiftLeft[isj0]) ) {
            I[nsj-1]=isj;
        };
    };
    return nsj;
}

void recordGenomeJunctions(SjdbClass &sjdbLoci, Genome &mapGen, const JunctionArrays &sj, uint64 *sjdbSort, const uint64 *I, uint64 nsj) {
    const uint64 *sjdbS=sj.sjdbS, *sjdbE=sj.sjdbE;
    const uint8 *sjdbMotif=sj.sjdbMotif, *sjdbShiftLeft=sj.sjdbShiftLeft, *sjdbShiftRight=sj.sjdbShiftRight;

    for (uint64 ii=0;ii<nsj;ii++) {
        sjdbSort[ii*3]  =sjdbS[I[ii]] + (sjdbMotif[I[ii]]==0 ? 0 : sjdbShiftLeft[I[ii]]);
        sjdbSort[ii*3+1]=sjdbE[I[ii]] + (sjdbMotif[I[ii]]==0 ? 0 : sjdbShiftLeft[I[ii]]);
        sjdbSort[ii*3+2]=I[ii];
    };

    qsort((void *) sjdbSort, nsj, sizeof(uint64)*3, funCompareUint2);

    mapGen.allocateJunctionAnnotations(nsj);

    uint64 nsj1=0;
    for (uint64 ii=0;ii<nsj;ii++) {
        uint64 isj=sjdbSort[ii*3+2];

        if ( nsj1>0 && mapGen.sjdbStart[nsj1-1]==sjdbSort[ii*3] && mapGen.sjdbEnd[nsj1-1]==sjdbSort[ii*3+1] ) {
            uint64 isj0=sjdbSort[(ii-1)*3+2];

            if (sjdbLoci.priority.at(isj)<sjdbLoci.priority.at(isj0))
            {
                continue;
            } else if (sjdbLoci.priority.at(isj)>sjdbLoci.priority.at(isj0))
            {
                nsj1--;
            } else if (mapGen.sjdbStrand[nsj1-1]>0 && sjdbLoci.str.at(isj)=='.')
            {
                continue;
            } else if (mapGen.sjdbStrand[nsj1-1]==0 && sjdbLoci.str.at(isj)!='.')
            {
                nsj1--;
            } else if (mapGen.sjdbMotif[nsj1-1]==0 && sjdbMotif[isj]==0)
            {
                mapGen.sjdbStrand[nsj1-1]=0;
                continue;
            } else if ( (mapGen.sjdbMotif[nsj1-1]>0 && sjdbMotif[isj]==0) ||(mapGen.sjdbMotif[nsj1-1]%2 == (2-mapGen.sjdbStrand[nsj1-1])) ){
                continue;
            } else {
                nsj1--;
            };
        };

        mapGen.sjdbStart[nsj1]=sjdbSort[ii*3];
        mapGen.sjdbEnd[nsj1]=sjdbSort[ii*3+1];
        mapGen.sjdbMotif[nsj1]=sjdbMotif[isj];
        mapGen.sjdbShiftLeft[nsj1]=sjdbShiftLeft[isj];
        mapGen.sjdbShiftRight[nsj1]=sjdbShiftRight[isj];
        if (sjdbLoci.str.at(isj)=='+') {
            mapGen.sjdbStrand[nsj1]=1;
        } else if (sjdbLoci.str.at(isj)=='-') {
            mapGen.sjdbStrand[nsj1]=2;
        } else {
            if (mapGen.sjdbMotif[nsj1]==0) {
                mapGen.sjdbStrand[nsj1]=0;
            } else {
                mapGen.sjdbStrand[nsj1]=2-mapGen.sjdbMotif[nsj1]%2;
            };
        };
        nsj1++;
    };
    mapGen.sjdbN=nsj1;
}

void writeJunctionSequences(Parameters &P, const string &outDir, Genome &mapGen, char *Gsj) {
    char *G=mapGen.G;
    ofstream sjdbInfo = ofstrOpenOwnedText(outDir+"/sjdbInfo.txt", ERROR_OUT, P);
    ofstream sjdbList = ofstrOpenOwnedText(outDir+"/sjdbList.out.tab", ERROR_OUT, P);
    char strandChar[3]={'.','+','-'};
    sjdbInfo << mapGen.sjdbN <<"\t"<< mapGen.sjdbOverhang <<"\n";
    uint64 sjGstart=0;

    for (uint64 ii=0;ii<mapGen.sjdbN;ii++)
    {
        mapGen.sjDstart[ii]   = mapGen.sjdbStart[ii]  - mapGen.sjdbOverhang;
        mapGen.sjAstart[ii]   = mapGen.sjdbEnd[ii] + 1;
        if (mapGen.sjdbMotif[ii]==0) {
            mapGen.sjDstart[ii] += mapGen.sjdbShiftLeft[ii];
            mapGen.sjAstart[ii] += mapGen.sjdbShiftLeft[ii];
        };
        memcpy(Gsj+sjGstart,G+mapGen.sjDstart[ii],mapGen.sjdbOverhang);
        memcpy(Gsj+sjGstart+mapGen.sjdbOverhang,G+mapGen.sjAstart[ii],mapGen.sjdbOverhang);
        sjGstart += mapGen.sjdbLength;
        Gsj[sjGstart-1]=GENOME_spacingChar;
        sjdbInfo << mapGen.sjdbStart[ii] <<"\t"<< mapGen.sjdbEnd[ii] <<"\t"<<(int) mapGen.sjdbMotif[ii] <<"\t"<<(int) mapGen.sjdbShiftLeft[ii] <<"\t"<<(int) mapGen.sjdbShiftRight[ii]<<"\t"<<(int) mapGen.sjdbStrand[ii] <<"\n";
        uint64 chr1=mapGen.chrBin[ mapGen.sjdbStart[ii] >> P.pGe.gChrBinNbits];
        sjdbList << mapGen.chrName[chr1]<< "\t" << mapGen.sjdbStart[ii]-mapGen.chrStart[chr1] + 1 + (mapGen.sjdbMotif[ii]>0 ? 0:mapGen.sjdbShiftLeft[ii]) \
                                    << "\t"<<  mapGen.sjdbEnd[ii]-mapGen.chrStart[chr1] + 1 + (mapGen.sjdbMotif[ii]>0 ? 0:mapGen.sjdbShiftLeft[ii]) \
                                    << "\t"<< strandChar[mapGen.sjdbStrand[ii]]<<"\n";
    };
    ofstrClose(sjdbInfo, outDir+"/sjdbInfo.txt", ERROR_OUT, P);
    ofstrClose(sjdbList, outDir+"/sjdbList.out.tab", ERROR_OUT, P);
}
}

void sjdbPrepare (SjdbClass &sjdbLoci, Parameters &P, uint64 nGenomeReal, string outDir, Genome &mapGen, char *Gsj) {

    auto startStorage=makeUninitArray<uint64>(sjdbLoci.chr.size());
    auto endStorage=makeUninitArray<uint64>(sjdbLoci.chr.size());

    auto motifStorage=makeUninitArray<uint8>(sjdbLoci.chr.size());
    auto leftStorage=makeUninitArray<uint8>(sjdbLoci.chr.size());
    auto rightStorage=makeUninitArray<uint8>(sjdbLoci.chr.size());

    const JunctionArrays sj{startStorage.get(), endStorage.get(), motifStorage.get(), leftStorage.get(), rightStorage.get()};

    locateJunctions(sjdbLoci, P, nGenomeReal, mapGen, sj);

    auto sortStorage=makeUninitArray<uint64>(sjdbLoci.chr.size()*3);
    uint64 *sjdbSort=sortStorage.get();
    sortJunctionsByStrand(sjdbLoci, nGenomeReal, sj, sjdbSort);

    auto indexStorage=makeUninitArray<uint64>(sjdbLoci.chr.size());
    uint64 *I=indexStorage.get();
    uint64 nsj=collapseSameStrandDuplicates(sjdbLoci, sj, sjdbSort, I);

    recordGenomeJunctions(sjdbLoci, mapGen, sj, sjdbSort, I, nsj);
    mapGen.allocateJunctionCoordinates(mapGen.sjdbN);

    writeJunctionSequences(P, outDir, mapGen, Gsj);
};
