
#include "SoloFeature.h"
#include "streamFuns.h"
#include "TimeFunctions.h"
#include "SequenceFuns.h"
#include "SoloCommon.h"
#include "ErrorWarning.h"
#include <cmath>
#include <unordered_map>
#include <bitset>
#include "serviceFuns.cpp"
#include <math.h>
using namespace std;

namespace {

struct TranscriptDistProb {
    uint32 tr;
    double d;
};
using ClusterUMIs = unordered_map<uint64,vector<TranscriptDistProb>>;

void invalidTranscript3pInput(Parameters &P, const string &reason)
{
    exitWithError("EXITING because of fatal INPUT FILE error: invalid Transcript3p input: " + reason + "\n",
                  std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
};

void loadClusterCBs(Parameters &P, const ParametersSolo &pSolo, std::unordered_map<uint32,uint32> &clusterCBind, std::set<uint32> &clusterInd)
{
    ifstream clusterStream = ifstrOpenOwned(pSolo.clusterCBfile, ERROR_OUT, "SOLUTION: check the path and permissions of the cluster CB file: " + pSolo.clusterCBfile, P);
    string seq1;
    while (clusterStream >> seq1) {
        uint64 clusterIndex=0;
        if (!(clusterStream >> clusterIndex) || clusterIndex==0 || clusterIndex>numeric_limits<uint32>::max())
            invalidTranscript3pInput(P, "cluster indices must be positive uint32 values");
        const uint32 icl1=static_cast<uint32>(clusterIndex);
        uint64 cb1;
        if (convertNuclStrToInt64(seq1,cb1)) {
            auto cb1it=std::equal_range(pSolo.cbWL.begin(), pSolo.cbWL.end(), cb1);
            uint32 cb1ind=(uint32) (cb1it.first-pSolo.cbWL.begin());
            if (cb1it.first!=cb1it.second) {
                if (clusterCBind.count(cb1ind) && clusterCBind[cb1ind]!=icl1)
                    invalidTranscript3pInput(P, "one barcode is assigned to conflicting clusters");
                clusterCBind[cb1ind]=icl1;
                clusterInd.emplace(icl1);
            } else {
                P.inOut->logMain << "WARNING: cluster CB sequence not present in whitelist and is ignored: " << seq1 <<endl;
            };
        } else {
            P.inOut->logMain << "WARNING: cluster CB sequence contains non-ACGT base and is ignored: " << seq1 <<endl;
        };
    };
    if (clusterInd.empty()) invalidTranscript3pInput(P, "no cluster barcode matches the whitelist");
};

void distanceDistribution(Parameters &P, const Transcriptome &Trans, const vector<uint32> &trDistCount, const string &outputPrefix,
                          vector<double> &trDistFun, vector<double> &trDistFunTrFactor)
{
    int32 runAverN=50, runAverStart=0;
    for (int32 ii=0; ii<runAverStart; ii++)
        trDistFun[ii] = (double) trDistCount[ii];
    for (int32 ii=runAverStart; ii<(int32)trDistCount.size()-runAverN-1; ii++) {
        trDistFun[ii] = (double) std::accumulate(trDistCount.begin()+max(runAverStart,ii-runAverN), trDistCount.begin()+ii+runAverN+1, 0) / min(2*runAverN+1, ii-runAverStart+runAverN);
    };

    if (trDistFun.size()<=1001) invalidTranscript3pInput(P, "insufficient distance distribution range");
    uint32 imax=1000;
    while (imax+1<trDistFun.size() && trDistFun[imax+1]>trDistFun[imax])
        imax++;
    P.inOut->logMain << "SoloQuant: distance distribution past maximum = " << imax <<endl;

    while (imax+1<trDistFun.size() && trDistFun[imax+1]<trDistFun[imax])
        imax++;
    P.inOut->logMain << "SoloQuant: distance distribution cutoff = " << imax <<endl;

    trDistFun.resize(imax);

    double norm1 = std::accumulate(trDistFun.begin(), trDistFun.end(), 0.0);
    if (!std::isfinite(norm1) || norm1<=0) invalidTranscript3pInput(P, "no usable uniquely mapped reads for the distance distribution");

    ofstream streamTrDistFun = ofstrOpenOwned(outputPrefix+"transcriptEndDistanceDistribution.txt",ERROR_OUT, P);
    for (auto & ff : trDistFun) {
        ff = ff/norm1;
        streamTrDistFun << ff <<'\n';
    };
    ofstrClose(streamTrDistFun, outputPrefix+"transcriptEndDistanceDistribution.txt", ERROR_OUT, P);

    vector<double> trDistFunCum(trDistFun);
    std::partial_sum(trDistFun.begin(), trDistFun.end(), trDistFunCum.begin());
    for (uint32 ii=0; ii<Trans.nTr; ii++)
        if (Trans.trLen[ii]<trDistFunCum.size())
            trDistFunTrFactor[ii]=-std::log(trDistFunCum[Trans.trLen[ii]-1]);

    for (auto & ff : trDistFun)
        ff = std::log(ff);
};

void addReadToUMI(ClusterUMIs &clusterUMIs, uint64 umi, vector<TranscriptDistProb> &tD)
{
    std::sort(tD.begin(), tD.end(), [](const TranscriptDistProb &t1, const TranscriptDistProb &t2) {
                                            return (t1.tr<t2.tr);
                                      }
             );

    if (clusterUMIs.count(umi)==0) {
        clusterUMIs[umi]=tD;
        return;
    };

    auto &tDold=clusterUMIs[umi];
    uint32 inew=0;
    vector<TranscriptDistProb> tD1;
    tD1.reserve(tDold.size());

    for (uint32 iold=0; iold<tDold.size(); iold++) {
        while (inew < tD.size() && tDold[iold].tr>tD[inew].tr)
            ++inew;

        if (inew == tD.size() )
            break;

        if (tDold[iold].tr == tD[inew].tr) {
            tD1.push_back({  tD[inew].tr, tDold[iold].d + tD[inew].d  });
        };
    };
    tDold=tD1;
};

void readClusterUMIs(Parameters &P, SoloReadFeature *const *readFeatAll, std::unordered_map<uint32,uint32> &clusterCBind,
                     const vector<double> &trDistFun, const vector<double> &trDistFunTrFactor, map<uint32, ClusterUMIs> &mapTrDist)
{
    for (int iThread=0; iThread<P.runThreadN; iThread++) {
        fstream *streamReads = readFeatAll[iThread]->streamReads;
        streamReads->flush();
        streamReads->seekg(0,ios::beg);

        string line1;
        while (std::getline(*streamReads, line1)) {
            stringstream lineStream(line1);
            uint32 cb, cbCl, nTr;
            uint64 umi;
            lineStream >> cb >> umi >> nTr;

            if (clusterCBind.count(cb)==0)
                continue;

            umi += (((uint64)cb)<<32);

            cbCl=clusterCBind[cb];

            vector<TranscriptDistProb> tD;
            tD.reserve(nTr);
            for (uint32 ii=0; ii<nTr; ii++) {
                uint32 tr1,d1;
                lineStream >> tr1 >> d1;
                if (d1>=trDistFun.size())
                    continue;

                tD.push_back( {tr1, trDistFun[d1] + trDistFunTrFactor[tr1]} );
            };

            if (tD.size()==0)
                continue;

            addReadToUMI(mapTrDist[cbCl], umi, tD);
        };
    };
};

vector<double> clusterExpressionEM(Parameters &P, const Transcriptome &Trans, uint32 clusterIndex, ClusterUMIs &clTrDist,
                                   const vector<double> &trDistFunTrFactor, time_t rawTime)
{
    vector<double> trUnique(Trans.nTr,0), trInitial(Trans.nTr,0);
    uint64 nUMItot=0, nUMI0=0, nUMI1=0;

    {
        auto clTrDist1=clTrDist.begin();
        while ( clTrDist1!=clTrDist.end() ) {
            auto &trDist=clTrDist1->second;

            if (trDist.size()==0) {
                clTrDist1=clTrDist.erase(clTrDist1);
                nUMI0++;
                continue;
            } else if (trDist.size()==1) {
                trUnique[trDist[0].tr]++;
                trInitial[trDist[0].tr] += 1.0;
                clTrDist1=clTrDist.erase(clTrDist1);
                nUMI1++;
                nUMItot++;
                continue;
            };

            double max1= std::max_element(trDist.begin(), trDist.end(), [](const TranscriptDistProb &t1, const TranscriptDistProb &t2) {
                                                                               return (t1.d<t2.d);
                                                                             }) -> d;
            for (auto & tt : trDist) {
                trInitial[tt.tr] += 1.0/trDist.size();
                tt.d =std::exp(tt.d-max1);//from sum(log(prob)) to product(prob), dividing by the max element to avoid underflow
            };

            nUMItot++;
            clTrDist1++;
        };
        P.inOut->logMain << timeMonthDayTime(rawTime) << " ... Transcript3p counting: cluster " << clusterIndex <<" nUMItot="<<nUMItot<<" nUMI0="<<nUMI0<<" nUMI1="<<nUMI1 <<endl;
    };

    vector<double> thOldNew[2];
    thOldNew[0]=trInitial;
    thOldNew[1].resize(Trans.nTr,0);

    auto *thOldP = &thOldNew[0];
    auto *thNewP = &thOldNew[1];

    vector<bool> trConverged(trInitial.size(), false);

    for (uint32 iteration=0; iteration<10000; iteration++) {
        auto &thNew = *thNewP;
        auto &thOld = *thOldP;

        std::copy(trUnique.begin(), trUnique.end(), thNew.begin());

        for (auto & clTrDist1: clTrDist) {
            auto &trDist=clTrDist1.second;

            double denom1=0.0;
            for  (auto & td : trDist) {
                denom1 += td.d * thOld[td.tr];
            };

            for  (auto & td : trDist) {
                if (!trConverged[td.tr])
                    thNew[td.tr] += td.d * thOld[td.tr] / denom1;
            };
        };

        double diffThresholdMax=1e-5;
        double diffThresholdOne=diffThresholdMax*0.1;
        double exprThreshold=1e-8*nUMItot;
        double diffMax=0, diffSum=0, aboveThrN=0, aboveThrExprSum=0, aboveThrOneN=0 ;
        for (uint32 itr=0; itr<thNew.size(); itr++) {
            if (trConverged[itr] || thOld[itr]==0)
                continue;

            double diff1 = std::abs(thNew[itr]-thOld[itr])/thOld[itr];
            diffSum += diff1;
            diffMax = max(diffMax,diff1);
            if (diff1 > diffThresholdMax) {
                aboveThrN++;
                aboveThrExprSum += thNew[itr];
            };

            if (thNew[itr]<exprThreshold) {
                trConverged[itr]=true;
                trUnique[itr]=0;
            };
            if (diff1<diffThresholdOne) {
                trConverged[itr]=true;
                trUnique[itr]=thNew[itr];
            } else {
                aboveThrOneN++;
            };
        };

        cout <<iteration <<" "<<diffMax<<" "<<diffSum<<" "<<aboveThrN<<" "<<aboveThrExprSum<<" "<<aboveThrOneN<<endl;

        if (diffMax<diffThresholdMax)
            break;
        swap(thNewP,thOldP);
    };

    auto &thOut=*thNewP;
    {
        double norm1=0;
        for (uint32 itr=0; itr<thOut.size(); itr++) {
             thOut[itr] *= std::exp(trDistFunTrFactor[itr]);
             norm1 += thOut[itr];
        };
        if (!std::isfinite(norm1) || norm1<=0) invalidTranscript3pInput(P, "cluster expression cannot be normalized");
        norm1=nUMItot/norm1;
        for (uint32 itr=0; itr<thOut.size(); itr++) {
             thOut[itr] *= norm1;
        };
    };
    return thOut;
};

void writeTranscriptMatrix(Parameters &P, const Transcriptome &Trans, const string &matrixFileName, const string &outputPrefix,
                           const map<uint32, vector<double>> &clusterExpression, const std::set<uint32> &clusterInd)
{
    {
        ofstream countMatrixStream = ofstrOpenOwned(matrixFileName,ERROR_OUT, P);
        countMatrixStream <<"%%MatrixMarket matrix coordinate real general\n%\n";

        uint32 nCellGeneEntries = 0;
        for (auto & ctpm : clusterExpression)
            for (auto & tt : ctpm.second)
                if (tt>0)
                    nCellGeneEntries++;

        countMatrixStream << Trans.nTr <<' '<< *std::max_element(clusterInd.begin(),clusterInd.end()) <<' '<< nCellGeneEntries << '\n';

        for (auto & ctpm : clusterExpression)
            for (auto itt=ctpm.second.begin(); itt!=ctpm.second.end(); itt++)
                if (*itt>0)
                    countMatrixStream << itt-ctpm.second.begin()+1  <<' '<<  ctpm.first  <<' '<< *itt << '\n';

        ofstrClose(countMatrixStream, matrixFileName, ERROR_OUT, P);
    };

    ofstream outStr = ofstrOpenOwned(outputPrefix+"/features.tsv",ERROR_OUT, P);
    for (uint32 ii=0; ii<Trans.nTr; ii++)
        outStr << Trans.trID[ii] <<"\t"<< Trans.trLen[ii] <<"\t"<< Trans.geName[Trans.trGene[ii]] << '\n';
    ofstrClose(outStr, outputPrefix+"/features.tsv", ERROR_OUT, P);
};

}

void SoloFeature::quantTranscript()
{
    time_t rawTime;

    if (pSolo.clusterCBfile=="-")
        return;

    std::unordered_map<uint32,uint32> clusterCBind;
    std::set<uint32> clusterInd;
    loadClusterCBs(P, pSolo, clusterCBind, clusterInd);

    auto &trDistCount=readFeatSum->transcriptDistCount;
    vector<double> trDistFun(trDistCount.size(),0.0);
    vector<double> trDistFunTrFactor(Trans.nTr,0.0);
    distanceDistribution(P, Trans, trDistCount, outputPrefix, trDistFun, trDistFunTrFactor);

    map<uint32, ClusterUMIs> mapTrDist;
    readClusterUMIs(P, readFeatAll, clusterCBind, trDistFun, trDistFunTrFactor, mapTrDist);

    time(&rawTime);
    P.inOut->logMain << timeMonthDayTime(rawTime) << " ... Transcript3p counting: finished input" <<endl;

    map<uint32, vector<double>> clusterExpression;
    for (auto & mapTrDist1 : mapTrDist) {
        clusterExpression[mapTrDist1.first]=clusterExpressionEM(P, Trans, mapTrDist1.first, mapTrDist1.second, trDistFunTrFactor, rawTime);

        time(&rawTime);
        P.inOut->logMain << timeMonthDayTime(rawTime) << " ... Transcript3p counting: finished cluster" << mapTrDist1.first <<endl;
    };

    writeTranscriptMatrix(P, Trans, outputPrefix+pSolo.outFileNames[3], outputPrefix, clusterExpression, clusterInd);

    time(&rawTime);
    P.inOut->logMain << timeMonthDayTime(rawTime) << " ... Transcript3p counting: finished transcript quantification" <<endl;
};
