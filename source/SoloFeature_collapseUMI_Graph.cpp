#include "SoloFeature.h"
#include "streamFuns.h"
#include "TimeFunctions.h"
#include "serviceFuns.cpp"
#include <unordered_map>
#include "SoloCommon.h"
#include <bitset>
#include "UMIgraph.h"
using namespace std;
#define def_MarkNoColor  (uint32) -1

void collapseUMIwith1MMlowHalf(uint32 *umiArr, uint32 umiArrayStride, uint32 umiMaskLow, uint32 nU0, uint32 &nU1, uint32 &nU2, uint32 &nC, vector<array<uint32,2>> &vC);


uint32 SoloFeature::umiArrayCorrect_Graph(const uint32 nU0, uintUMI *umiArr, const bool readInfoRec, const bool nUMIyes, unordered_map <uintUMI,uintUMI> &umiCorr)
{
    uint32 nU1 = nU0;
    uint32 nU2 = nU0;
    uint32 graphN = 0;
    vector<array<uint32,2>> graphConn;
    vector<uint32> graphComp;
    
    for (uint64 iu=0; iu<nU0*umiArrayStride; iu+=umiArrayStride)
        umiArr[iu+2]=def_MarkNoColor;

    qsort(umiArr, nU0, umiArrayStride*sizeof(uint32), funCompareNumbers<uint32>);
    collapseUMIwith1MMlowHalf(umiArr, umiArrayStride, pSolo.umiMaskLow, nU0, nU1, nU2, graphN, graphConn);

    for (uint32 iu=0; iu<umiArrayStride*nU0; iu+=umiArrayStride) {
        pSolo.umiSwapHalves(umiArr[iu]);
    };
    qsort(umiArr, nU0, umiArrayStride*sizeof(uint32), funCompareNumbers<uint32>);
    collapseUMIwith1MMlowHalf(umiArr, umiArrayStride, pSolo.umiMaskLow, nU0, nU1, nU2, graphN, graphConn);

    uint32 nConnComp=graphNumberOfConnectedComponents(graphN, graphConn, graphComp);
    nU1 += nConnComp;    
    
    if (readInfoRec) {
        for (uint32 ii=0; ii<graphComp.size(); ii++) {
            if (graphComp[ii]==(uint32)-1)
                graphComp[ii]=ii;
        };

        const uint32 bitTopMask=~(1<<31);
        vector<array<uint32,2>> umiBest(graphN,{0,0});
        unordered_map<uintUMI,uint32> umiCorrColor;
        for (uint32 iu=0; iu<umiArrayStride*nU0; iu+=umiArrayStride) {
            pSolo.umiSwapHalves(umiArr[iu]);
            if (umiArr[iu+2]==def_MarkNoColor)
                continue;
            uint32 color1=graphComp[umiArr[iu+2]];
            uint32 count1=umiArr[iu+1] & bitTopMask;
            if (umiBest[color1][0] < count1) {
                umiBest[color1][0] = count1;
                umiBest[color1][1] = umiArr[iu];
            };              
            umiCorrColor[umiArr[iu]] = color1;
        };

        for (uint32 iu=0; iu<umiArrayStride*nU0; iu+=umiArrayStride) {
            auto umi = umiArr[iu+0];
            if ( umiCorrColor.count(umi)>0 )
                umiCorr[umi]=umiBest[umiCorrColor[umi]][1];
        };
    };
    
    if (nUMIyes) {
        return nU1;
    } else {
        return 0;
    };
    
};

static inline void process1MMpair(uint32 *umiArr, uint32 iu, uint32 iuu,
                                   uint32 &nU1, uint32 &nU2, uint32 &nC,
                                   vector<array<uint32,2>> &vC)
{
    const uint32 bitTop=1u<<31;
    const uint32 bitTopMask=~bitTop;

    if ( umiArr[iu+2] == def_MarkNoColor && umiArr[iuu+2] == def_MarkNoColor ) {
        umiArr[iu+2] = nC;
        umiArr[iuu+2] = nC;
        ++nC;
        nU1 -= 2;
    } else if ( umiArr[iu+2] == def_MarkNoColor ) {
        umiArr[iu+2] = umiArr[iuu+2];
        --nU1;
    } else if ( umiArr[iuu+2] == def_MarkNoColor ) {
        umiArr[iuu+2] = umiArr[iu+2];
        --nU1;
    } else {
        if (umiArr[iuu+2] != umiArr[iu+2]) {
            vC.push_back({umiArr[iu+2],umiArr[iuu+2]});
        };
    };

    if ( (umiArr[iuu+1] & bitTop) == 0 && (umiArr[iu+1] & bitTopMask)>(2*(umiArr[iuu+1] & bitTopMask)-1) ) {
        umiArr[iuu+1] |= bitTop;
        --nU2;
    } else if ( (umiArr[iu+1] & bitTop) == 0 && (umiArr[iuu+1] & bitTopMask)>(2*(umiArr[iu+1] & bitTopMask)-1) ) {
        umiArr[iu+1] |= bitTop;
        --nU2;
    };
}

void collapseUMIwith1MMlowHalf(uint32 *umiArr, uint32 umiArrayStride, uint32 umiMaskLow, uint32 nU0, uint32 &nU1, uint32 &nU2, uint32 &nC, vector<array<uint32,2>> &vC)
{
    for (uint32 iu=0; iu<umiArrayStride*nU0; iu+=umiArrayStride) {
        uint32 iuu=iu+umiArrayStride;
        for (; iuu<umiArrayStride*nU0; iuu+=umiArrayStride) {

            uint32 uuXor=umiArr[iu] ^ umiArr[iuu];

            if ( uuXor > umiMaskLow)
                break;

            if (uuXor >> (__builtin_ctz(uuXor)/2)*2 > 3)
                continue;

            process1MMpair(umiArr, iu, iuu, nU1, nU2, nC, vC);
        };
    };
};



