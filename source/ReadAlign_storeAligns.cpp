#include "IncludeDefine.h"
#include "Parameters.h"
#include "Transcript.h"
#include "ReadAlign.h"
#include "ErrorWarning.h"
using namespace std;
void ReadAlign::storeAligns (uint64 iDir, uint64 Shift, uint64 Nrep, uint64 L, uint64 indStartEnd[2], uint64 iFrag) {

    #ifdef OFF_BEFORE_STORE
        #warning OFF_BEFORE_STORE
        return;
    #endif

    if ( Nrep > P.seed.multimapNmax) {
        if ( Nrep < seedStats.multNmin || seedStats.multNmin==0 ) {seedStats.multNmin=Nrep; seedStats.multNminL=L;};
        return;
    };

    nUM[ Nrep==1 ? 0:1] += Nrep;
    nA += Nrep;

    uint64 rStart=iDir==0 ? Shift : Shift+1-L;

  #define OPTIM_STOREaligns_SIMPLE
  #ifdef OPTIM_STOREaligns_SIMPLE
    int iP;
    for (iP=nP-1; iP>=0; iP--) {
        if ( PC[iP][0]<=rStart ) {
            if ( (PC[iP][PC_rStart]==rStart) && PC[iP][PC_Length]<L ) continue;
            if ( (PC[iP][PC_rStart]==rStart) && PC[iP][PC_Length]==L) return;
            break;
        };
    };

    iP=iP+1;
    for (int ii=nP-1;ii>=iP;ii--) {
        for (int jj=0;jj<PC_SIZE;jj++) PC[ii+1][jj]=PC[ii][jj];
    };

    nP++;
    if (nP > P.seed.perReadNmax) {
        ostringstream errOut;
        errOut <<"EXITING because of FATAL error: too many pieces pere read\n" ;
        errOut <<"SOLUTION: increase input parameter --seedPerReadNmax";
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_RUNTIME, P);
    };
  #else

    int iP2=-1,iP1;
    int nRemove=0;
    for (iP1=0; iP1<nP; iP1++) {
        if ( (PC[iP1][PC_rStart]==rStart) && PC[iP1][PC_Length]==L) return;
        if ( rStart >= PC[iP1][PC_rStart] ) {
            if ( rStart+L <= PC[iP1][PC_rStart]+PC[iP1][PC_Length] ) {
                if ( (PC[iP1][PC_Nrep]==Nrep)) {
                    if (nRemove>0) {
                        ostringstream errOut;
                        errOut << "BUG: nRemove="<<nRemove<<" iRead="<<iRead;
                        exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_BUG, P);
                    };
                    return;
                };
            };
        };

        if ( rStart <= PC[iP1][PC_rStart] )  {
            if ( rStart+L >= PC[iP1][PC_rStart]+PC[iP1][PC_Length] ) {
                if ( (PC[iP1][PC_Nrep]==Nrep)) {
                    PC[iP1][PC_Dir]=-1;
                    ++nRemove;
                };
            };
        };

        if ( iP2==-1 && ( rStart < PC[iP1][PC_rStart] || (rStart == PC[iP1][PC_rStart] && L>PC[iP1][PC_Length]) ) ) {
            iP2=iP1;
        };

    };

    if (iP2==-1 && iP1==nP) iP2=nP;
    if (iP2==-1) {
        ostringstream errOut;
        errOut << "BUG: iP2=-1 iRead="<<iRead;
        exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_BUG, P);
    };

    int iP=iP2;

    if (nRemove==0) {
        if (nP == P.seed.perReadNmax) {
            ostringstream errOut;
            errOut <<"EXITING because of FATAL error: too many pieces pere read\n" ;
            errOut <<"SOLUTION: increase input parameter --seedPerReadNmax";
            exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_RUNTIME, P);
        };
        for (int ii=nP-1;ii>=iP;ii--) {
            for (int jj=0;jj<PC_SIZE;jj++) PC[ii+1][jj]=PC[ii][jj];
        };
        ++nP;
    } else {
        int iP3=0;
        for (int ii=0; ii<nP; ii++) {
            if (ii==iP) {
                iP=iP3;
                ++iP3;
            };
            if ( PC[ii][PC_Dir] != -1) {
                if (ii!=iP3) {
                    for (int jj=0;jj<PC_SIZE;jj++) PC[iP3][jj]=PC[ii][jj];
                };
                ++iP3;
            };
        };
        nP-=nRemove-1;
    };
  #endif

    PC[iP][PC_rStart]=rStart;
    PC[iP][PC_Length]=L;
    PC[iP][PC_Dir]    = iDir;
    PC[iP][PC_Nrep]   = Nrep;
    PC[iP][PC_SAstart]= indStartEnd[0];
    PC[iP][PC_SAend]  = indStartEnd[1];
    PC[iP][PC_iFrag]  = iFrag;

    if (L<seedStats.storedLmin) L=seedStats.storedLmin;

    if (Nrep==1) {
        if (L>seedStats.uniqLmax) {
            seedStats.uniqLmax=L;
            seedStats.uniqLmaxInd=nP-1;
        };
    } else {
        if ( Nrep < seedStats.multNmin || seedStats.multNmin==0 ) {seedStats.multNmin=Nrep; seedStats.multNminL=L;};
        if ( L > seedStats.multLmax ) {seedStats.multLmax=L;seedStats.multLmaxN=Nrep;};
        if ( Nrep > seedStats.multNmax ) {seedStats.multNmax=Nrep; seedStats.multNmaxL=L;};
    };
};
