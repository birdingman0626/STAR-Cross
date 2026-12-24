#include "IncludeDefine.h"
#include "Parameters.h"
#include "Transcript.h"
#include "ReadAlign.h"
#include "ErrorWarning.h"
#include <random>
using namespace std;
void ReadAlign::multMapSelect() {

    nTr=0;
    if (nW==0) {
        return;
    };

    maxScore=-10*Lread;
    for (uint64 iW=0; iW<nW; iW++) {
        if (maxScore < trAll[iW][0]->maxScore) maxScore = trAll[iW][0]->maxScore;
    };

    if (maxScore!=trBest->maxScore) {
        ostringstream errOut;
        errOut  << "BUG: maxScore!=trBest->maxScore in multMapSelect";
        exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_BUG, P);
    };

    for (uint64 iW=0; iW<nW; iW++) {
        for (uint64 iTr=0; iTr<nWinTr[iW]; iTr++) {
            if ( (trAll[iW][iTr]->maxScore + P.alignFilter.multimapScoreRange) >= maxScore  ) {
                if (nTr==MAX_N_MULTMAP) {
                    ostringstream errOut;
                    errOut  << "EXITING: Fatal ERROR: number of alignments exceeds MAX_N_MULTMAP, increase it and re-compile STAR";
                    exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
                };

                trMult[nTr]=trAll[iW][iTr];
                trMult[nTr]->Chr = trAll[iW][0]->Chr;
                trMult[nTr]->Str = trAll[iW][0]->Str;
                trMult[nTr]->roStr = trAll[iW][0]->roStr;

                nTr++;
            };
        };
    };

    if (nTr > P.alignFilter.multimapMax || nTr==0){
        return;
    };

    for (uint64 iTr=0; iTr<nTr; iTr++) {
        trMult[iTr]->roStart = trMult[iTr]->roStr==0 ? trMult[iTr]->rStart : Lread - trMult[iTr]->rStart - trMult[iTr]->rLength;
        trMult[iTr]->cStart=trMult[iTr]->gStart - mapGen.chrStart[trMult[iTr]->Chr];
    };


    if (nTr==1){
        trMult[0]->primaryFlag=true;
    } else {
        int nbest=0;
        if (P.outMultimapperOrder.random || P.output.maxAlignments != (uint64) -1) {
            for (uint64 itr=0; itr<nTr; itr++) {
                if ( trMult[itr]->maxScore == maxScore ) {
                    swap(trMult[itr],trMult[nbest]);
                    ++nbest;
                };
            };
        };
        
        if (P.outMultimapperOrder.random) {
            for (int itr=nbest-1; itr>=1; itr--) {
                int rand1=int (rngUniformReal0to1(rngMultOrder)*itr+0.5);
                swap(trMult[itr],trMult[rand1]);
            };
            for (int itr=nTr-nbest-1; itr>=1; itr--) {
                int rand1=int (rngUniformReal0to1(rngMultOrder)*itr+0.5);
                swap(trMult[nbest+itr],trMult[nbest+rand1]);
            };
        };

        if ( P.outSAMprimaryFlag=="AllBestScore" ) {
            for (uint64 itr=0; itr<nTr; itr++)
            {
                if ( trMult[itr]->maxScore == maxScore ) trMult[itr]->primaryFlag=true;
            };
        } else if (P.outMultimapperOrder.random || P.output.maxAlignments != (uint64) -1) {
            trMult[0]->primaryFlag=true;
        } else {
            trBest->primaryFlag=true;
        };
    };
    
};
