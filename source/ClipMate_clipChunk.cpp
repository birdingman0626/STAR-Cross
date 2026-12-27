#include "ParametersClip.h"
#include "Parameters.h"
#include "SequenceFuns.h"
using namespace std;
inline char* findChar(char *arr, char c);

// The TSO is searched for after the N fixed bases, which clip() removes first.
void ClipMate::clipChunk(char *chArr, uint64 chSize)
{
    if (type != 10)
        return;
    
    char *chA1 = chArr;
    bool chGood = true;
    while (chGood) {
        
        int dbN1 = cr4->dbN;
        int idb = 0;
        for ( ; idb<cr4->dbN; idb++) {
            chA1 = findChar(chA1, '\n')+1;
            
            char *chA2 = findChar(chA1, '\n');
            uint32 rL = (uint32) (chA2-chA1);
            const uint32 fixedN = min(N, rL);
            cr4->fillOneSeq(idb, chA1+fixedN, rL-fixedN);
            
            cr4->storeClip[idb] = (uint8*) (chA2+1);
            
            chA1 = chA2 + 3 + rL + 1;
            if (chA1 > chArr+chSize) {
                chGood = false;
                dbN1 = idb+1;
                break;
            };
        };

        cr4->align((uint8_t*) adSeqNum.data(), adSeqNum.size(), dbN1);

        for (int idb=0; idb<dbN1; idb++) {
            int L = cr4->alignRes[idb].endLocationTarget+1;
            int S = cr4->alignRes[idb].score;
            
            bool L0 = S<20 || (S==20 && L>26) || (S==21 && L>30);
            
            *cr4->storeClip[idb] = (uint8) (L0 ? 0 : L);
        };
    };
    
};

void ClipMate::clipChunk(char *chArr, uint64 chSize, const std::function<bool(const ClipBatch&)> &alignAll)
{
    if (type != 10)
        return;
    const uint32 L = cr4->targetLength();
    clipCodes.clear();
    clipStore.clear();
    char *chA1 = chArr;
    while (true) {
        chA1 = findChar(chA1, '\n')+1;
        char *chA2 = findChar(chA1, '\n');
        uint32 rL = (uint32) (chA2-chA1);
        size_t at = clipCodes.size();
        clipCodes.resize(at+L);
        const uint32 fixedN = min(N, rL);
        cr4->fillCodes(chA1+fixedN, rL-fixedN, clipCodes.data()+at);
        clipStore.push_back((uint8*) (chA2+1));
        chA1 = chA2 + 3 + rL + 1;
        if (chA1 > chArr+chSize)
            break;
    };
    clipResults.resize(2*clipStore.size());
    ClipBatch batch;
    cr4->describe(batch);
    batch.codes = clipCodes.data();
    batch.n = clipStore.size();
    batch.query = (const uint8*) adSeqNum.data();
    batch.queryLen = (uint32) adSeqNum.size();
    batch.out = clipResults.data();
    if (!alignAll(batch)) {
        clipChunk(chArr, chSize);
        return;
    };
    for (size_t i=0; i<clipStore.size(); i++) {
        int L1 = clipResults[2*i+1]+1;
        int S = clipResults[2*i];
        bool L0 = S<20 || (S==20 && L1>26) || (S==21 && L1>30);
        *clipStore[i] = (uint8) (L0 ? 0 : L1);
    };
};

inline char* findChar(char *arr, char c)
{
    char* cArr=arr;
    while (*cArr != c)
        ++cArr;
    
    return cArr;
};
