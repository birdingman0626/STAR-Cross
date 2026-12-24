#include "IncludeDefine.h"
#include "Parameters.h"
#include "ReadAlign.h"
#include "SequenceFuns.h"
using namespace std;
int ReadAlign::createExtendWindowsWithAlign(uint64 a1, uint64 aStr) {


    uint64 aBin = (a1 >> P.win.binNbits);
    uint64 iBinLeft=aBin, iBinRight=aBin;
    auto &wB=winBin[aStr];
    uint64 iBin=(uint64) -1, iWin=(uint64) -1, iWinRight=(uint64) -1;


    if (wB[aBin]==uintWinBinMax) {

        bool flagMergeLeft=false;
        if (aBin>0) {
            for (iBin=aBin-1;  iBin >= ( aBin>P.win.anchorDistNbins ? aBin-P.win.anchorDistNbins : 0);  --iBin) {
                if (wB[iBin]<uintWinBinMax) {
                    flagMergeLeft=true;
                    break;
                };
                if (iBin==0) break;
            };
            flagMergeLeft = flagMergeLeft && (mapGen.chrBin[iBin>>P.win.binChrNbits]==mapGen.chrBin[aBin>>P.win.binChrNbits]);
            if (flagMergeLeft) {
                iWin=wB[iBin];
                iBinLeft=WC[iWin][WC_gStart];
                for (uint64 ii=iBin+1; ii<=aBin; ii++) {
                    wB.set(ii, iWin);
                };
            };
        };

        bool flagMergeRight=false;
        if (aBin+1<P.win.binN) {
            for (iBin=aBin+1;  iBin<min(aBin+P.win.anchorDistNbins+1,P.win.binN);  ++iBin) {
                if (wB[iBin]<uintWinBinMax) {
                    flagMergeRight=true;
                    break;
                };
            };

            flagMergeRight = flagMergeRight && (mapGen.chrBin[iBin>>P.win.binChrNbits]==mapGen.chrBin[aBin>>P.win.binChrNbits]);
            if (flagMergeRight) {
                while (wB[iBin]==wB[iBin+1]) ++iBin;
                iBinRight=iBin;
                iWinRight=wB[iBin];
                if (!flagMergeLeft) iWin=wB[iBin];
                for (uint64 ii=aBin; ii<=iBin; ii++) {
                    wB.set(ii, iWin);
                };
            };
        };


        if (!flagMergeLeft && !flagMergeRight) {
            wB.set(aBin, (uintWinBin)nW);
            iWin=nW;
            WC[iWin][WC_Chr]=mapGen.chrBin[aBin >> P.win.binChrNbits];
            WC[iWin][WC_Str]=aStr;
            WC[iWin][WC_gEnd]=WC[iWin][WC_gStart]=aBin;
            ++nW;
            if (nW>=P.align.windowsPerReadNmax) {
                nW=P.align.windowsPerReadNmax-1;
                return EXIT_createExtendWindowsWithAlign_TOO_MANY_WINDOWS;
            };
        } else {
            WC[iWin][WC_gStart]=iBinLeft;
            WC[iWin][WC_gEnd]=iBinRight;
            if (flagMergeLeft && flagMergeRight) {
                WC[iWinRight][WC_gStart]=1;
                WC[iWinRight][WC_gEnd]=0;
            };
        };
    };
    return 0;
};

