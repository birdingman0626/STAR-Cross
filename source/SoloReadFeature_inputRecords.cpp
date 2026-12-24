#include <cmath>
#include "SoloReadFeature.h"
#include "SoloCommon.h"
#include "SoloFeature.h"
#include "soloInputFeatureUMI.h"
#include "SoloTextIO.h"
#include "serviceFuns.cpp"
using namespace std;
struct SoloInputRecord {
    uint32 feature;
    uint64 umi, iread;
    int32 cbmatch;
    int64 cb;
    bool readIsCounted, featGood, noMMtoWLwithoutExact, noTooManyWLmatches;
};

void SoloReadFeature::inputRecords(SoloRecordSlots &slots, vector<uint32> &cbReadCountTotal, vector<readInfoStruct> &readInfo, SoloReadFlagClass &readFlagCounts,
                                   vector<uint32> &nReadPerCBunique1, vector<uint32> &nReadPerCBmulti1)
{   
    streamReads->flush();
    streamReads->clear();
    streamReads->seekg(0,std::ios::beg);

    SoloInputRecord r;
    r.cb=0;
    uint64 prevIread=(uint64)-1;
    vector<uint32> trIdDist;
    
    while (soloInputFeatureUMI(streamReads, featureType, readIndexYes, P.sjAll, r.iread, r.cbmatch, r.feature, r.umi, trIdDist, readFlagCounts)) {
        if (r.feature == (uint32)(-1) && !readIndexYes) {
            streamReads->ignore((uint32)-1, '\n');
            continue;
        };

        r.readIsCounted = false;
        r.featGood = ( r.feature != (uint32)(-1) );
        r.noMMtoWLwithoutExact = false;
        r.noTooManyWLmatches = false;

        if (r.cbmatch<=1) {
            if (!inputSingleCB(r, slots, cbReadCountTotal, readInfo))
                continue;
        } else {
            inputMultipleCB(r, slots, cbReadCountTotal, readInfo);
        };

        if ( slots.countOnly )
            continue;

        if ( !readIndexYes || r.iread != prevIread) {
            prevIread = r.iread;
            countInputRead(r, readFlagCounts, nReadPerCBunique1, nReadPerCBmulti1);
        };
    };
};

bool SoloReadFeature::inputSingleCB(SoloInputRecord &r, SoloRecordSlots &slots, vector<uint32> &cbReadCountTotal, vector<readInfoStruct> &readInfo)
{
    readNumber(*streamReads, r.cb);

    if ( pSolo.CBmatchWL.oneExact && r.cbmatch==1 && cbReadCountTotal[r.cb]==0) {
        r.noMMtoWLwithoutExact = true;

    } else {

        if (!pSolo.cbWLyes) {
            r.cb=binarySearchExact<uintCB>(r.cb, pSolo.cbWL.data(), pSolo.cbWLsize);
            if (r.cb+1 == 0)
                return false;
        };

        storeInputRecord(r, slots, readInfo);
    };
    return true;
};

void SoloReadFeature::inputMultipleCB(SoloInputRecord &r, SoloRecordSlots &slots, vector<uint32> &cbReadCountTotal, vector<readInfoStruct> &readInfo)
{
    #ifdef MATCH_CellRanger
    double ptot=0.0, pmax=0.0, pin;
    #else
    float ptot=0.0, pmax=0.0, pin;
    #endif

    for (uint32 ii=0; ii<(uint32)r.cbmatch; ii++) {
        uint32 cbin=0;
        char  qin=0;
        readNumber(*streamReads, cbin); readChar(*streamReads, qin);
        if (cbReadCountTotal[cbin]>0) {
            qin -= pSolo.QSbase;
            qin = qin < pSolo.QSmax ? qin : pSolo.QSmax;
            pin=cbReadCountTotal[cbin]*std::pow(10.0,-qin/10.0);
            ptot+=pin;
            if (pin>pmax) {
                r.cb=cbin;
                pmax=pin;
            };
        };
    };
    if (ptot>0.0 && pmax>=pSolo.cbMinP*ptot) {
        storeInputRecord(r, slots, readInfo);
    } else {
        r.noTooManyWLmatches = true;
    };
};

void SoloReadFeature::storeInputRecord(SoloInputRecord &r, SoloRecordSlots &slots, vector<readInfoStruct> &readInfo)
{
    if (r.featGood) {
        r.readIsCounted = true;

        uint32 islot=slots.wlToSlot[r.cb];
        if (islot==(uint32)-1) {
            slots.nNoSlot++;
            return;
        };
        if (slots.countOnly) {
            slots.pos[islot]++;
            return;
        };

        uint32 *rec = slots.slotStart[islot] + (uint64)slots.pos[islot]*slots.stride;
        slots.pos[islot]++;
        rec[0]=r.feature;
        rec[1]=r.umi;

        if (readIndexYes) {
            rec[2]=r.iread;
        };

    } else if (readInfoYes && !slots.countOnly) {
        readInfo[r.iread].cb=r.cb;
        readInfo[r.iread].umi=r.umi;
    };
};

void SoloReadFeature::countInputRead(const SoloInputRecord &r, SoloReadFlagClass &readFlagCounts, vector<uint32> &nReadPerCBunique1, vector<uint32> &nReadPerCBmulti1)
{
    if (r.featGood) {
        if (r.cbmatch==0) {
            stats.V[stats.yessubWLmatchExact]++;
        } else if (r.noMMtoWLwithoutExact) {
            stats.V[stats.noMMtoWLwithoutExact]++;
        } else if (r.noTooManyWLmatches) {
            stats.V[stats.noTooManyWLmatches]++;
        };
    };

    if (r.readIsCounted) {
        if (r.feature<geneMultMark) {
            #pragma omp atomic
            nReadPerCBunique1[r.cb]++;
        } else {
            #pragma omp atomic
            nReadPerCBmulti1[r.cb]++;
        };
    };
    
    if ( pSolo.readStatsYes[featureType] ) {
        
        if ( r.readIsCounted ) {
            if ( readFlagCounts.checkBit(readFlagCounts.featureU) )
                readFlagCounts.setBit(readFlagCounts.countedU);
            if ( readFlagCounts.checkBit(readFlagCounts.featureM) )
                readFlagCounts.setBit(readFlagCounts.countedM);    
        };

        readFlagCounts.setBit(readFlag.cbMatch);
        if (r.cbmatch==0) {
            readFlagCounts.setBit(readFlagCounts.cbPerfect);
            readFlagCounts.countsAdd(r.cb);
        } else if (r.cbmatch==1 && !r.noMMtoWLwithoutExact) {
            readFlagCounts.setBit(readFlagCounts.cbMMunique);
            readFlagCounts.countsAdd(r.cb);
        } else if (r.cbmatch>1 && !r.noTooManyWLmatches) {
            readFlagCounts.setBit(readFlagCounts.cbMMmultiple);
            readFlagCounts.countsAdd(r.cb);
        } else {
            readFlagCounts.countsAddNoCB();
        };

    };
};
