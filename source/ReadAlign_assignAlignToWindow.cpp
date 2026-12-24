#include "IncludeDefine.h"
#include "Parameters.h"
#include "ReadAlign.h"
#include "ErrorWarning.h"
using namespace std;
void ReadAlign::assignAlignToWindow(uint64 a1, uint64 aLength, uint64 aStr, uint64 aNrep, uint64 aFrag, uint64 aRstart, bool aAnchor, uint64 sjA) {

    uint64 iW=winBin[aStr][a1>>P.win.binNbits];

    if (iW==uintWinBinMax || (!aAnchor && aLength < WALrec[iW]) ) return;

    {
        uint64 iA;
        for (iA=0; iA<nWA[iW]; iA++) {
            if (aFrag==WA[iW][iA][WA_iFrag] && WA[iW][iA][WA_sjA]==sjA \
                && a1+WA[iW][iA][WA_rStart]==WA[iW][iA][WA_gStart]+aRstart \
                && ( (aRstart>=WA[iW][iA][WA_rStart] && aRstart<WA[iW][iA][WA_rStart]+WA[iW][iA][WA_Length]) \
                  || (aRstart+aLength>=WA[iW][iA][WA_rStart] && aRstart+aLength<WA[iW][iA][WA_rStart]+WA[iW][iA][WA_Length]) ) ) {
                break;
            };
        };
        if (iA<nWA[iW]) {
            if (aLength>WA[iW][iA][WA_Length]) {

                uint64 iA0;
                for (iA0=0;iA0<nWA[iW];iA0++)
                {
                    if (iA0!=iA && aRstart<WA[iW][iA0][WA_rStart])
                    {
                        break;
                    };
                };

                if (iA0>iA)
                {
                    --iA0;
                };

                if (iA0<iA) {
                    for (uint64 iA1=iA;iA1>iA0;iA1--) {
                        for (uint64 ii=0;ii<WA_SIZE;ii++) {
                                WA[iW][iA1][ii]=WA[iW][iA1-1][ii];
                        };
                    };
                } else if (iA0>iA) {
                    for (uint64 iA1=iA;iA1<iA0;iA1++) {
                        for (uint64 ii=0;ii<WA_SIZE;ii++) {
                                WA[iW][iA1][ii]=WA[iW][iA1+1][ii];
                        };
                    };
                };


                WA[iW][iA0][WA_rStart]=aRstart;
                WA[iW][iA0][WA_Length]=aLength;
                WA[iW][iA0][WA_gStart]=a1;
                WA[iW][iA0][WA_Nrep]=aNrep;
                WA[iW][iA0][WA_Anchor]=int(aAnchor);
                WA[iW][iA0][WA_iFrag]=aFrag;
                WA[iW][iA0][WA_sjA]=sjA;

            };
            return;
        };
    };

    if (nWA[iW]==P.seed.perWindowNmax) {

        WALrec[iW]=Lread+1;
        for (uint64 iA=0; iA<nWA[iW]; iA++) {
            if (WA[iW][iA][WA_Anchor]!=1) WALrec[iW]=min(WALrec[iW],WA[iW][iA][WA_Length]);
        };


        if (WALrec[iW]==Lread+1) {
            mapMarker=MARKER_TOO_MANY_ANCHORS_PER_WINDOW;
            nW=0;
            return;
        };


        if (!aAnchor && aLength < WALrec[iW]) return;

        uint64 iA1=0;
        for (uint64 iA=0; iA<nWA[iW]; iA++) {
            if ( WA[iW][iA][WA_Anchor]==1 || WA[iW][iA][WA_Length] > WALrec[iW] ) {
                for (uint64 ii=0; ii<WA_SIZE; ii++) WA[iW][iA1][ii]=WA[iW][iA][ii];
                iA1++;
            };
        };

        nWA[iW]=iA1;

        if (!aAnchor && aLength <= WALrec[iW]) {
            nWAP[iW]=0;
        };

    };

    if ( aAnchor || aLength > WALrec[iW] ) {
        if (nWA[iW]>=P.seed.perWindowNmax) {
            exitWithError("BUG: iA>=P.seedPerWindowNmax in stitchPieces, exiting",std::cerr, P.inOut->logMain, EXIT_CODE_BUG, P);
        };

        uint64 iA;
        for (iA=0;iA<nWA[iW];iA++) {
            if (aRstart<WA[iW][iA][WA_rStart]) break;
        };
        for (uint64 iA1=nWA[iW];iA1>iA;iA1--) {
            for (uint64 ii=0;ii<WA_SIZE;ii++) {
                    WA[iW][iA1][ii]=WA[iW][iA1-1][ii];
            };
        };

        WA[iW][iA][WA_rStart]=aRstart;
        WA[iW][iA][WA_Length]=aLength;
        WA[iW][iA][WA_gStart]=a1;
        WA[iW][iA][WA_Nrep]=aNrep;
        WA[iW][iA][WA_Anchor]=int(aAnchor);
        WA[iW][iA][WA_iFrag]=aFrag;
        WA[iW][iA][WA_sjA]=sjA;

        nWA[iW]++;
        nWAP[iW]++;
        if (aAnchor && WlastAnchor[iW]<iA) WlastAnchor[iW]=iA;
    };
};
