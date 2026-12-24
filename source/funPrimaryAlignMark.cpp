#include "funPrimaryAlignMark.h"
using namespace std;
void funPrimaryAlignMark(Transcript **trMult, uint64 nTr, 
                         Parameters &P, int maxScore, std::uniform_real_distribution<double> rngUniformReal0to1, std::mt19937 rngMultOrder)
{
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
            trMult[0]->primaryFlag=true;
        };
    };
};

