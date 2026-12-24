#include "SoloFeature.h"
#include "streamFuns.h"
#include "TimeFunctions.h"
#include "serviceFuns.cpp"
#include <unordered_map>
#include "SoloCommon.h"
#include "DirectionalUMI.h"
#include "SoloEM.h"
using namespace std;
inline int funCompareSolo1 (const void *a, const void *b);
inline int funCompare_uint32_1_2_0 (const void *a, const void *b);

void SoloFeature::collapseUMIall() 
{
    vector<uint32> umiArray(nReadPerCBmax*umiArrayStride);
    vector<uint32> gID(min(2*featuresNumber,nReadPerCBmax)+1);
    vector<uint32> gReadS(min(2*featuresNumber,nReadPerCBmax)+1);

    for (uint32 icb=0; icb<nCB; icb++) {
        
        collapseUMIperCB(icb, umiArray, gID, gReadS);
        
        readFeatSum->stats.V[readFeatSum->stats.yesUMIs] += nUMIperCB[icb];
        if (nGenePerCB[icb]>0)
            ++readFeatSum->stats.V[readFeatSum->stats.yesCellBarcodes];
        
        readFeatSum->stats.V[readFeatSum->stats.yesWLmatch] += nReadPerCBtotal[icb];        
        readFeatSum->stats.V[readFeatSum->stats.yessubWLmatch_UniqueFeature ] += nReadPerCBunique[icb];        
    };
};

void SoloFeature::collapseUMIperCB(uint32 iCB, vector<uint32> &umiArray, vector<uint32> &gID,  vector<uint32> &gReadS)
{
    uint32 *rGU=rCBp[iCB];
    uint32 rN=nReadPerCB[iCB];

    qsort(rGU,rN,rguStride*sizeof(uint32),funCompareNumbers<uint32>);

    uint32 nGenes = 0, nGenesMult = 0;
    groupReadsByGene(rGU, rN, gID, gReadS, nGenes, nGenesMult);

    //UMI -> gene -> read count. Note: lookups below with [] insert entries; the multigene step checks which UMIs are present.
    UmiGeneCounts umiGeneMapCount, umiGeneMapCount0;
    filterMultiGeneUMIs(rGU, gReadS[nGenes], umiGeneMapCount);

    vector<unordered_map <uintUMI,uintUMI>> umiCorrected(nGenes);

    if (countCellGeneUMI.size() < countCellGeneUMIindex[iCB] + (uint64_t)nGenes*countMatStride)
        countCellGeneUMI.resize((countCellGeneUMI.size() + (uint64_t)nGenes*countMatStride)*2);

    nGenePerCB[iCB]=0;
    nUMIperCB[iCB]=0;
    countCellGeneUMIindex[iCB+1]=countCellGeneUMIindex[iCB];

    for (uint32 iG=0; iG<nGenes; iG++)
        collapseGeneUMIs(iCB, iG, rGU, gID, gReadS, umiArray, umiGeneMapCount, umiGeneMapCount0, umiCorrected[iG]);

    if (pSolo.umiFiltering.MultiGeneUMI_CR)
        countMultiGeneUMI_CR(iCB, nGenes, rGU, gID, gReadS, umiGeneMapCount, umiGeneMapCount0, umiCorrected);

    if (pSolo.multiMap.yes.multi)
        countMatMult.i[iCB+1] = countMatMult.i[iCB];

    if (nGenesMult>0)
        collapseMultiGeneReads(iCB, rGU, gReadS, nGenes, nGenesMult, umiGeneMapCount);
};

void SoloFeature::groupReadsByGene(uint32 *rGU, uint32 rN, vector<uint32> &gID, vector<uint32> &gReadS, uint32 &nGenes, uint32 &nGenesMult)
{
    uint32 gid1 = (uint32) -1;
    nGenes = 0;
    nGenesMult = 0;
    for (uint32 iR=0; iR<rN*rguStride; iR+=rguStride) {
        if (rGU[iR+rguG]!=gid1) {
            gReadS[nGenes]=iR;
            gid1=rGU[iR+rguG];
            gID[nGenes]=gid1;

            ++nGenes;
            if (pSolo.multiMap.yes.multi && (gid1 & geneMultMark) )
                ++nGenesMult;
        };
    };
    gReadS[nGenes]=rguStride*rN;
    nGenes -= nGenesMult;
}

void SoloFeature::filterMultiGeneUMIs(const uint32 *rGU, uint32 uniqueEnd, UmiGeneCounts &umiGeneMapCount)
{
    if (pSolo.umiFiltering.MultiGeneUMI) {
        for (uint32 iR=0; iR<uniqueEnd; iR+=rguStride) {
            umiGeneMapCount[rGU[iR+1]][rGU[iR]]++;
        };

        for (auto &iu : umiGeneMapCount) {
            if (iu.second.size()==1)
                continue;
            uint32 maxu=0;
            for (const auto &ig : iu.second) {
                if (maxu<ig.second)
                    maxu=ig.second;
            };
            if (maxu==1)
                maxu=2;
            for (auto &ig : iu.second) {
                if (maxu>ig.second)
                    ig.second=0;
            };
        };
    };

    if (pSolo.umiFiltering.MultiGeneUMI_All) {
        for (uint32 iR=0; iR<uniqueEnd; iR+=rguStride) {
            umiGeneMapCount[rGU[iR+1]][rGU[iR]]++;
        };

        for (auto &iu : umiGeneMapCount) {
            if (iu.second.size()>1) {
                for (auto &ig : iu.second)
                    ig.second=0;
            };
        };
    };
}

void SoloFeature::collapseGeneUMIs(uint32 iCB, uint32 iG, uint32 *rGU, const vector<uint32> &gID, const vector<uint32> &gReadS, vector<uint32> &umiArray,
                                   UmiGeneCounts &umiGeneMapCount, UmiGeneCounts &umiGeneMapCount0, unordered_map<uintUMI,uintUMI> &umiCorrected)
{
    uint32 *rGU1=rGU+gReadS[iG];

    uint32 nR0 = (gReadS[iG+1]-gReadS[iG])/rguStride;
    if (nR0==0)
        return;

    qsort(rGU1, nR0, rguStride*sizeof(uint32), funCompareTypeShift<uint32,rguU>);

    uint32 iR1=0-umiArrayStride;
    uint32 u1=(uint32) -1;
    for (uint32 iR=rguU; iR<gReadS[iG+1]-gReadS[iG]; iR+=rguStride) {
        if ((pSolo.umiFiltering.MultiGeneUMI || pSolo.umiFiltering.MultiGeneUMI_All) && umiGeneMapCount[rGU1[iR]][gID[iG]]==0) {
            if ( pSolo.umiDedup.typeMain != UMIdedup::typeI::NoDedup)
                rGU1[iR] = (uintUMI) -1;
            continue;
        };

        if (rGU1[iR]!=u1) {
            iR1 += umiArrayStride;
            u1=rGU1[iR];
            umiArray[iR1]=u1;
            umiArray[iR1+1]=0;
        };
        umiArray[iR1+1]++;
    };

    uint32 nU0 = (iR1+umiArrayStride)/umiArrayStride;

    if (pSolo.umiFiltering.MultiGeneUMI_CR) {
        if (nU0==0)
            return;

        for (uint64 iu=0; iu<nU0*umiArrayStride; iu+=umiArrayStride) {
            umiGeneMapCount0[umiArray[iu+0]][iG]+=umiArray[iu+1];
        };

        umiArrayCorrect_CR(nU0, umiArray.data(), readInfo.size()>0, false, umiCorrected);

        for (uint64 iu=0; iu<nU0*umiArrayStride; iu+=umiArrayStride) {
            umiGeneMapCount[umiArray[iu+2]][iG]+=umiArray[iu+1];
        };

        return;
    };

    const uint64 rec=countCellGeneUMIindex[iCB+1];
    if (pSolo.umiDedup.yes.NoDedup)
        countCellGeneUMI[rec + pSolo.umiDedup.countInd.NoDedup] = nR0;

    if (nU0>0) {
        const bool recordInfo = readInfo.size()>0;
        if (pSolo.umiDedup.yes.Exact)
            countCellGeneUMI[rec + pSolo.umiDedup.countInd.Exact] = nU0;

        if (pSolo.umiDedup.yes.CR)
            countCellGeneUMI[rec + pSolo.umiDedup.countInd.CR] =
                umiArrayCorrect_CR(nU0, umiArray.data(), recordInfo && pSolo.umiDedup.typeMain==UMIdedup::typeI::CR, true, umiCorrected);

        if (pSolo.umiDedup.yes.Directional)
            countCellGeneUMI[rec + pSolo.umiDedup.countInd.Directional] =
                umiArrayCorrect_Directional(nU0, umiArray.data(), recordInfo && pSolo.umiDedup.typeMain==UMIdedup::typeI::Directional, true, umiCorrected, 0);

        if (pSolo.umiDedup.yes.Directional_UMItools)
            countCellGeneUMI[rec + pSolo.umiDedup.countInd.Directional_UMItools] =
                umiArrayCorrect_Directional(nU0, umiArray.data(), recordInfo && pSolo.umiDedup.typeMain==UMIdedup::typeI::Directional_UMItools, true, umiCorrected, -1);

        //this changes umiArray, so it should be last call
        if (pSolo.umiDedup.yes.All)
            countCellGeneUMI[rec + pSolo.umiDedup.countInd.All] =
                umiArrayCorrect_Graph(nU0, umiArray.data(), recordInfo && pSolo.umiDedup.typeMain==UMIdedup::typeI::All, true, umiCorrected);
    };

    {
        uint32 totcount=0;
        for (uint32 ii=countCellGeneUMIindex[iCB+1]+1; ii<countCellGeneUMIindex[iCB+1]+countMatStride; ii++) {
            totcount += countCellGeneUMI[ii];
        };
        if (totcount>0) {
            countCellGeneUMI[countCellGeneUMIindex[iCB+1] + 0] = gID[iG];
            nGenePerCB[iCB]++;
            nUMIperCB[iCB] += countCellGeneUMI[countCellGeneUMIindex[iCB+1] + pSolo.umiDedup.countInd.main];
            countCellGeneUMIindex[iCB+1] = countCellGeneUMIindex[iCB+1] + countMatStride;
        };
    };

    if (readInfo.size()>0) {
        for (uint32 iR=0; iR<gReadS[iG+1]-gReadS[iG]; iR+=rguStride) {
            uint64 iread1 = rGU1[iR+rguR];
            readInfo[iread1].cb = indCB[iCB] ;
            uint32 umi=rGU1[iR+rguU];

            if (umiCorrected.count(umi)>0)
                umi=umiCorrected[umi];
            readInfo[iread1].umi=umi;
        };
    };
}

void SoloFeature::countMultiGeneUMI_CR(uint32 iCB, uint32 nGenes, uint32 *rGU, const vector<uint32> &gID, const vector<uint32> &gReadS,
                                       UmiGeneCounts &umiGeneMapCount, UmiGeneCounts &umiGeneMapCount0, vector<unordered_map<uintUMI,uintUMI>> &umiCorrected)
{
    vector<uint32> geneCounts(nGenes,0);

    vector<unordered_set<uintUMI>> geneUmiHash;
    if (readInfo.size()>0)
        geneUmiHash.resize(nGenes);

    for (const auto &iu: umiGeneMapCount) {
        uint32 maxu=0, maxg=(uint32) -1;
        for (const auto &ig : iu.second) {
            if (ig.second>maxu) {
                maxu=ig.second;
                maxg=ig.first;
            } else if (ig.second==maxu) {
                maxg=(uint32) -1;
            };
        };

        if ( maxg+1==0 )
            continue;

        for (const auto &ig : umiGeneMapCount0[iu.first]) {
            if (ig.second>umiGeneMapCount0[iu.first][maxg]) {
                maxg=(uint32) -1;
                break;
            };
        };

        if ( maxg+1!=0) {
            geneCounts[maxg]++;
            if (readInfo.size()>0)
                geneUmiHash[maxg].insert(iu.first);
        };
    };

    for (uint32 ig=0; ig<nGenes; ig++) {
        if (geneCounts[ig] == 0)
            continue;
        nGenePerCB[iCB]++;
        nUMIperCB[iCB] += geneCounts[ig];
        countCellGeneUMI[countCellGeneUMIindex[iCB+1] + 0] = gID[ig];
        countCellGeneUMI[countCellGeneUMIindex[iCB+1] + pSolo.umiDedup.countInd.CR] = geneCounts[ig];
        countCellGeneUMIindex[iCB+1] = countCellGeneUMIindex[iCB+1] + countMatStride;
    };

    if (readInfo.size()>0) {
        for (uint32 iG=0; iG<nGenes; iG++) {
            uint32 *rGU1=rGU+gReadS[iG];
            for (uint32 iR=0; iR<gReadS[iG+1]-gReadS[iG]; iR+=rguStride) {
                uint64 iread1 = rGU1[iR+rguR];
                readInfo[iread1].cb = indCB[iCB];
                uint32 umi=rGU1[iR+rguU];

                if (umiCorrected[iG].count(umi)>0)
                    umi=umiCorrected[iG][umi];

                if (geneUmiHash[iG].count(umi)>0) {
                    readInfo[iread1].umi=umi;
                } else {
                    readInfo[iread1].umi=(uintUMI) -1;
                };
            };
        };
    };
}

vector<vector<uint32>> SoloFeature::multiGeneUMIgenes(uint32 *rGUm, uint32 nRm, const UmiGeneCounts &umiGeneMapCount)
{
    std::vector<vector<uint32>> umiGenes;
    umiGenes.reserve(256);

    qsort(rGUm, nRm, rguStride*sizeof(uint32), funCompare_uint32_1_2_0);

    std::unordered_map<uint32, uint32> geneReadCount;
    uint32 nRumi=0;
    bool skipUMI=false;
    uintUMI umiPrev = (uintUMI)-1;
    uintRead readPrev = (uintRead)-1;
    for (uint32 iR=0; iR<nRm*rguStride; iR+=rguStride) {
        uintUMI umi1 = rGUm[iR+1];
        if (umi1!=umiPrev) {
            umiPrev = umi1;
            if (umiGeneMapCount.count(umi1)>0) {
                skipUMI = true;
            } else {
                skipUMI = false;
                geneReadCount.clear();
                nRumi=0;
                readPrev = (uintRead)-1;
            };
        };

        if (skipUMI)
            continue;

        uintRead read1 = rGUm[iR+2];
        if (read1 != readPrev) {
            ++nRumi;
            readPrev = read1;
        };

        uint32 g1 = rGUm[iR+0] ^ geneMultMark;
        geneReadCount[g1]++;

        if (iR == nRm*rguStride-rguStride || umi1 != rGUm[iR+1+rguStride]) {
            uint32 ng=0;
            for (const auto &gg: geneReadCount) {
                if (gg.second == nRumi)
                    ++ng;
            };
            vector<uint32> vg;
            vg.reserve(ng);
            for (const auto &gg: geneReadCount) {
                if (gg.second == nRumi)
                    vg.push_back(gg.first);
            };
            umiGenes.push_back(vg);
        };
    };
    return umiGenes;
}

vector<double> SoloFeature::uniqueGeneCounts(uint32 iCB, const std::map<uint32,uint32> &genesM, uint32 indDedup)
{
    vector<double> gEu(genesM.size(), 0);
    for (uint32 igm=countCellGeneUMIindex[iCB]; igm<countCellGeneUMIindex[iCB+1]; igm+=countMatStride) {
        auto g1 = genesM.find(countCellGeneUMI[igm]);
        if (g1!=genesM.end())
            gEu[g1->second]=(double)countCellGeneUMI[igm+1+indDedup];
    };
    return gEu;
}

void SoloFeature::collapseMultiGeneReads(uint32 iCB, uint32 *rGU, const vector<uint32> &gReadS, uint32 nGenes, uint32 nGenesMult, const UmiGeneCounts &umiGeneMapCount)
{
    if (readInfo.size()>0) {
        for (uint32 iR=gReadS[nGenes]; iR<gReadS[nGenes+nGenesMult]; iR+=rguStride) {
            uint64 iread1 = rGU[iR+rguR];
            readInfo[iread1].cb = indCB[iCB];
            readInfo[iread1].umi = rGU[iR+rguU];
        };
    };

    std::vector<vector<uint32>> umiGenes = multiGeneUMIgenes(rGU + gReadS[nGenes], ( gReadS[nGenes+nGenesMult] - gReadS[nGenes] ) / rguStride, umiGeneMapCount);

    std::map<uint32,uint32> genesM;
    {
        uint32 ng = 0;
        for (auto &uu: umiGenes) {
            for (auto &gg: uu) {
                if (genesM.count(gg) == 0) {
                    genesM[gg]=ng;
                    ++ng;
                };
                gg = genesM[gg];
            };
        };
    };

    vector<double> gEuniform(genesM.size(), 0);
    for (auto &ug: umiGenes) {
        for (auto &gg: ug) {
            gEuniform[gg] += 1.0 / double(ug.size());
        };
    };

    const uint32 nDedup=pSolo.umiDedup.yes.N;
    vector<vector<double>> gErescue(nDedup), gEpropUnique(nDedup), gEem(nDedup);
    for (uint32 indDedup=0; indDedup < nDedup; indDedup++) {
        if (pSolo.multiMap.yes.Rescue)
            gErescue[indDedup] = multiGeneRescue(umiGenes, gEuniform, uniqueGeneCounts(iCB, genesM, indDedup));
        if (pSolo.multiMap.yes.PropUnique)
            gEpropUnique[indDedup] = multiGenePropUnique(umiGenes, uniqueGeneCounts(iCB, genesM, indDedup));
        if (pSolo.multiMap.yes.EM)
            gEem[indDedup] = multiGeneEM(umiGenes, gEuniform, uniqueGeneCounts(iCB, genesM, indDedup));
    };

    {
        if (countMatMult.m.size() < countMatMult.i[iCB+1] + genesM.size()*countMatMult.s*nDedup + 100)
            countMatMult.m.resize((countMatMult.i[iCB+1] + genesM.size()*countMatMult.s*nDedup + 100)*2);

        for (const auto &gm: genesM) {
            countMatMult.m[countMatMult.i[iCB+1] + 0] = gm.first;

            for (uint32 indDedup=0; indDedup < nDedup; indDedup++) {
                uint32 ind1 = countMatMult.i[iCB+1] + indDedup;

                if (pSolo.multiMap.yes.Uniform)
                    countMatMult.m[ind1 + pSolo.multiMap.countInd.Uniform] = gEuniform[gm.second];

                if (pSolo.multiMap.yes.Rescue)
                    countMatMult.m[ind1 + pSolo.multiMap.countInd.Rescue] = gErescue[indDedup][gm.second];

                if (pSolo.multiMap.yes.PropUnique)
                    countMatMult.m[ind1 + pSolo.multiMap.countInd.PropUnique] = gEpropUnique[indDedup][gm.second];

                if (pSolo.multiMap.yes.EM)
                    countMatMult.m[ind1 + pSolo.multiMap.countInd.EM] = gEem[indDedup][gm.second];

                countMatMult.i[iCB+1] += countMatMult.s;
            };
        };
    };
}

vector<double> SoloFeature::multiGeneRescue(const vector<vector<uint32>> &umiGenes, const vector<double> &gEuniform, const vector<double> &gEu)
{
    vector<double> gE(gEu.size(), 0);
    for (auto &ug: umiGenes) {
        double norm1 = 0.0;
        for (auto &gg: ug)
            norm1 += gEuniform[gg]+gEu[gg];

        if (norm1==0.0)
            continue; //this should not happen since gEuniform is non-zero for all genes involved
        norm1 = 1.0 / norm1;

        for (auto &gg: ug) {
            gE[gg] += (gEuniform[gg]+gEu[gg])*norm1;
        };
    };
    return gE;
}

vector<double> SoloFeature::multiGenePropUnique(const vector<vector<uint32>> &umiGenes, const vector<double> &gEu)
{
    vector<double> gE(gEu.size(), 0);
    for (auto &ug: umiGenes) {
        double norm1 = 0.0;
        for (auto &gg: ug)
            norm1 += gEu[gg];

        if (norm1==0.0) {
            for (auto &gg: ug)
                gE[gg] += 1.0 / double(ug.size());
        } else {
            norm1 = 1.0 / norm1;
            for (auto &gg: ug)
                gE[gg] += gEu[gg]*norm1;
        };
    };
    return gE;
}

vector<double> SoloFeature::multiGeneEM(const vector<vector<uint32>> &umiGenes, const vector<double> &gEuniform, const vector<double> &gEu)
{
    vector<double> gEM1 = gEuniform;
    for (uint32 ii=0; ii<gEM1.size(); ii++)
        gEM1[ii] += gEu[ii];

    vector<double> gEM2(gEu.size(), 0);
    vector<double> gE;

    auto *gEM1p=&gEM1;
    auto *gEM2p=&gEM2;

    double maxAbsChange=1;
    uint32 iterI=0;
    while(true) {
        ++iterI;

        auto &gEMold=*gEM1p;
        auto &gEMnew=*gEM2p;

        std::copy(gEu.begin(), gEu.end(), gEMnew.begin());

        for (const auto &ug: umiGenes)
            soloEMDistribute(ug,gEMold,gEMnew);

        maxAbsChange=0.0;
        for (uint32 ii=0; ii<gEMnew.size(); ii++) {
            double change1 = abs(gEMnew[ii]-soloEMThreshold(gEMold[ii]));
            if (change1 > maxAbsChange)
                maxAbsChange = change1;
        };

        if (maxAbsChange < 0.01 || iterI>100) {
            gE = gEMnew;
            break;
        };

        swap(gEM1p, gEM2p);
    };

    for (uint32 ii=0; ii<gEM1.size(); ii++)
        gE[ii] -= gEu[ii];
    return gE;
}

inline int funCompareSolo1 (const void *a, const void *b) {
    uint32 *va= (uint32*) a;
    uint32 *vb= (uint32*) b;

    if (va[1]>vb[1]) {
        return 1;
    } else if (va[1]<vb[1]) {
        return -1;
    } else if (va[0]>vb[0]){
        return 1;
    } else if (va[0]<vb[0]){
        return -1;
    } else {
        return 0;
    };
};

inline int funCompare_uint32_1_2_0 (const void *a, const void *b) {
    uint32 *va= (uint32*) a;
    uint32 *vb= (uint32*) b;

    if (va[1]>vb[1]) {
        return 1;
    } else if (va[1]<vb[1]) {
        return -1;
    } else if (va[2]>vb[2]){
        return 1;
    } else if (va[2]<vb[2]){
        return -1;
    } else if (va[0]>vb[0]){
        return 1;
    } else if (va[0]<vb[0]){
        return -1;
    } else {
        return 0;
    };
};


uint32 SoloFeature::umiArrayCorrect_CR(const uint32 nU0, uintUMI *umiArr, const bool readInfoRec, const bool nUMIyes, unordered_map <uintUMI,uintUMI> &umiCorr)
{
    qsort(umiArr, nU0, umiArrayStride*sizeof(uint32), funCompareSolo1);
    
    for (uint64 iu=0; iu<nU0*umiArrayStride; iu+=umiArrayStride) {
        
        umiArr[iu+2] = umiArr[iu+0];
        for (uint64 iuu=(nU0-1)*umiArrayStride; iuu>iu; iuu-=umiArrayStride) {

            uint32 uuXor = umiArr[iu+0] ^ umiArr[iuu+0];

            if ( (uuXor >> (__builtin_ctz(uuXor)/2)*2) <= 3) {
                umiArr[iu+2]=umiArr[iuu+0];
                break;
            };
        };
    };
    
    if (readInfoRec) {
        for (uint64 iu=0; iu<nU0*umiArrayStride; iu+=umiArrayStride) {
            if (umiArr[iu+0] != umiArr[iu+2])
                umiCorr[umiArr[iu+0]]=umiArr[iu+2];
        };
    };
    
    if (!nUMIyes) {
        return 0;
    } else {
        unordered_set<uintUMI> umiC;
        for (uint64 iu=0; iu<nU0*umiArrayStride; iu+=umiArrayStride) {
            umiC.insert(umiArr[iu+2]);
        };
       return umiC.size();
    };
};

uint32 SoloFeature::umiArrayCorrect_Directional(const uint32 nU0, uintUMI *umiArr, const bool readInfoRec, const bool nUMIyes, unordered_map <uintUMI,uintUMI> &umiCorr, const int32 dirCountAdd)
{
    if (dirCountAdd==-1) {
        const auto groups=collapseDirectionalUMIs(umiArr,nU0,umiArrayStride);
        if (readInfoRec) for (uint64 iu=0;iu<uint64(nU0)*umiArrayStride;iu+=umiArrayStride)
            if (umiArr[iu]!=umiArr[iu+2]) umiCorr[umiArr[iu]]=umiArr[iu+2];
        return nUMIyes ? groups:0;
    }
    qsort(umiArr, nU0, umiArrayStride*sizeof(uint32), funCompareNumbersReverseShift<uint32, 1>);
    
    for (uint64 iu=0; iu<nU0*umiArrayStride; iu+=umiArrayStride)
        umiArr[iu+2] = umiArr[iu+0];

    uint32 nU1 = nU0;
    for (uint64 iu=umiArrayStride; iu<nU0*umiArrayStride; iu+=umiArrayStride) {
        
        for (uint64 iuu=0; iuu<iu; iuu+=umiArrayStride) {

            uint32 uuXor = umiArr[iu+0] ^ umiArr[iuu+0];

            if ( (uuXor >> (__builtin_ctz(uuXor)/2)*2) <= 3 && umiArr[iuu+1] >= (2*umiArr[iu+1]+dirCountAdd) ) {
                umiArr[iu+2]=umiArr[iuu+2];
                nU1--;
                break;
            };
        };
    };
    
    if (readInfoRec) {
        for (uint64 iu=0; iu<nU0*umiArrayStride; iu+=umiArrayStride) {
            if (umiArr[iu+0] != umiArr[iu+2])
                umiCorr[umiArr[iu+0]]=umiArr[iu+2];
        };
    };
    
    if (!nUMIyes) {
        return 0;
    } else {
        unordered_set<uintUMI> umiC;
        for (uint64 iu=0; iu<nU0*umiArrayStride; iu+=umiArrayStride) {
            umiC.insert(umiArr[iu+2]);
        };
        if (umiC.size()!=nU1)
            cout << nU1 <<" "<< umiC.size()<<endl;
        return umiC.size();
    };
};

