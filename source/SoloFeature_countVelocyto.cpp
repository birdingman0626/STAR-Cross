#include "SoloTextIO.h"
#include "SoloFeature.h"
#include "streamFuns.h"
#include "TimeFunctions.h"
#include "SequenceFuns.h"
#include "SoloCommon.h"
#include <unordered_map>
#include <bitset>
#include <exception>
#include <memory>
#include <mutex>

#include "systemFunctions.h"
using namespace std;

namespace {
typedef vector<unordered_map<uintUMI,vector<trTypeStruct>>> CBumiTranscripts;

void intersectTranscripts(vector<trTypeStruct> &old, const vector<trTypeStruct> &trT)
{
    uint32 inew=0;
    vector<trTypeStruct> trT1;
    trT1.reserve(old.size());
    
    for (uint32 iold=0; iold<old.size(); iold++) {
        while (inew < trT.size() && old[iold].tr>trT[inew].tr)
            ++inew;
        
        if (inew == trT.size() )
            break;
        
        if (old[iold].tr == trT[inew].tr) {
            trT1.push_back({trT[inew].tr, (uint8)(old[iold].type | trT[inew].type)});
        };
    };
    old=trT1;
};

struct CBlocks {
    static constexpr uint32 n=4096;
    std::mutex m[n];
    std::mutex &of(uint32 iCB) {return m[iCB % n];};
};

//one thread's Velocyto records: transcripts of each read, intersected over the reads of each CB/UMI.
//The result does not depend on the order of the reads: a read lists each transcript at most once,
//so the intersection and the OR of the types are the same in any order.
void inputVelocytoRecords(fstream *streamReads, const vector<readInfoStruct> &geneReadInfo, const vector<uint32> &indCBwl,
                          vector<uint32> &nReadPerCB, CBumiTranscripts &cuTrTypes, CBlocks &cbLocks)
{
    streamReads->flush();
    streamReads->seekg(0,ios::beg);
    
    uint64 iread;
    while (readNumber(*streamReads, iread)) {
        uintCB cb=geneReadInfo[iread].cb;
        uintUMI umi=geneReadInfo[iread].umi;
        if (cb == (uintCB)-1 || umi == (uintUMI)-1) {
            streamReads->ignore((uint32)-1, '\n');
            continue;
        };

        uint32 iCB=indCBwl[cb];
        #pragma omp atomic
        nReadPerCB[iCB]++;

        bool emptyIntersection;
        {
            std::lock_guard<std::mutex> lock(cbLocks.of(iCB));
            auto umiTr=cuTrTypes[iCB].find(umi);
            emptyIntersection = umiTr!=cuTrTypes[iCB].end() && umiTr->second.empty();
        };
        if (emptyIntersection) {
            streamReads->ignore((uint32)-1, '\n');
            continue;
        };

        uint32 nTr=0;
        readNumber(*streamReads, nTr);
        vector<trTypeStruct> trT(nTr);
        for (auto & tt: trT) {
            uint32 ty=0;
            readNumber(*streamReads, tt.tr); readNumber(*streamReads, ty);
            tt.type=(uint8) ty;
        };

        std::lock_guard<std::mutex> lock(cbLocks.of(iCB));
        auto umiTr=cuTrTypes[iCB].try_emplace(umi, trT);
        if (umiTr.second)
            continue;

        intersectTranscripts(umiTr.first->second, trT);
    };        
};

int32 velocytoUMItype(const vector<trTypeStruct> &trs, const uint32 *trGene, uint32 &geneI)
{
    geneI=trGene[trs[0].tr];
    
    bool exonModel=false;
    bool intronModel=false;
    bool spanModel=true;
    bool mixedModel=false;
    
    for (auto &tt : trs) {
        if (trGene[tt.tr] != geneI) {
            geneI=(uint32)-1;
            break;
        };
        
        bitset<velocytoTypeGeneBits> gV (tt.type);
        
        mixedModel  |= ((gV.test(AlignVsTranscript::Intron) && gV.test(AlignVsTranscript::Concordant)) || gV.test(AlignVsTranscript::ExonIntron)) && !gV.test(AlignVsTranscript::ExonIntronSpan);
        spanModel   &= gV.test(AlignVsTranscript::ExonIntronSpan);
        exonModel   |= gV.test(AlignVsTranscript::Concordant) && !gV.test(AlignVsTranscript::Intron) && !gV.test(AlignVsTranscript::ExonIntron);
        intronModel |= gV.test(AlignVsTranscript::Intron) && !gV.test(AlignVsTranscript::ExonIntron) && !gV.test(AlignVsTranscript::Concordant);
    };
    
    if (geneI+1==0)
        return -1;
    
    if (exonModel && !intronModel && !mixedModel) {
        return 0;
    } else if ( spanModel ||
                ( (intronModel || mixedModel) && !exonModel)
              ) {
        return 1;
    } else {
        return 2;
    };
};
}

void SoloFeature::countVelocyto()
{
    time_t rawTime;

    nReadPerCB.resize(nCB);

    vector<unordered_map<uintUMI,vector<trTypeStruct>>> cuTrTypes (nCB);
    for (uint32 ii=0; ii<nCB; ii++)
        cuTrTypes[ii].reserve(readFeatSum->cbReadCount[ii] > 100 ? readFeatSum->cbReadCount[ii] : readFeatSum->cbReadCount[ii]/5);
    
    time(&rawTime);
    P.inOut->logMain << timeMonthDayTime(rawTime) << " ... Velocyto counting: allocated arrays" <<endl;
    
    {
        auto cbLocks=std::make_unique<CBlocks>();
        vector<std::exception_ptr> errors(P.runThreadN);
        #pragma omp parallel for schedule(dynamic,1) num_threads(P.runThreadN)
        for (int iThread=0; iThread<P.runThreadN; iThread++) {
            try {
                inputVelocytoRecords(readFeatAll[iThread]->streamReads, soloFeatAll[pSolo.featureInd[SoloFeatureTypes::Gene]]->readInfo, indCBwl,
                                     nReadPerCB, cuTrTypes, *cbLocks);
            } catch (...) {
                errors[iThread]=std::current_exception();
            };
        };
        for (auto &e: errors)
            if (e)
                std::rethrow_exception(e);
    };
    
    time(&rawTime);
    P.inOut->logMain << timeMonthDayTime(rawTime) << " ... Velocyto counting: finished input" <<endl;

    
    nUMIperCB.resize(nCB,0);
    nGenePerCB.resize(nCB,0);
       
    countMatStride=4;
    countCellGeneUMI.resize(nReadsMapped*countMatStride/5+16);
    countCellGeneUMIindex.resize(nCB+1);
    countCellGeneUMIindex[0]=0;
    
    for (uint32 iCB=0; iCB<nCB; iCB++) {
        map<uint32,array<uint32,3>> geneC;
        for (auto &umi : cuTrTypes[iCB]) {
            if (umi.second.empty())
                continue;
            uint32 geneI;
            int32 umiType=velocytoUMItype(umi.second, Trans.trGene, geneI);
            if (umiType<0)
                continue;
            geneC[geneI][umiType]++;
            
            nUMIperCB[iCB]++;
        };
        
        countCellGeneUMIindex[iCB+1] = countCellGeneUMIindex[iCB];        
        
        if (nUMIperCB[iCB]==0)
            continue;
        
        nGenePerCB[iCB]+=geneC.size();
        readFeatSum->stats.V[readFeatSum->stats.yesUMIs] += nUMIperCB[iCB];
        ++readFeatSum->stats.V[readFeatSum->stats.yesCellBarcodes];
        
        if (countCellGeneUMI.size() < countCellGeneUMIindex[iCB+1] + geneC.size()*countMatStride)
            countCellGeneUMI.resize(countCellGeneUMI.size()*2);        
        
        for (auto & gg : geneC) {
            countCellGeneUMI[countCellGeneUMIindex[iCB+1]+0]=gg.first;
            for (uint32 ii=0;ii<3;ii++)
                countCellGeneUMI[countCellGeneUMIindex[iCB+1]+1+ii]=gg.second[ii];
            countCellGeneUMIindex[iCB+1] += countMatStride;
        };
    };
    
    nReadPerCBtotal = nReadPerCB;
    nReadPerCBunique = nReadPerCB;
    
    time(&rawTime);
    P.inOut->logMain << timeMonthDayTime(rawTime) << " ... Velocyto counting: finished collapsing UMIs" <<endl;
    P.inOut->logMain << "RAM for solo feature "<< SoloFeatureTypes::Names[featureType] <<"\n"
                     <<  linuxProcMemory() << flush;   
};
