#ifndef CODE_ClipMate
#define CODE_ClipMate

#include "IncludeDefine.h"
#include "ClipCR4.h"
#include <functional>
#include <memory>

class ClipMate
{
public:
    int type;
    uint32 N;
    uint32 NafterAd;
    std::string adSeq;
    std::vector<char> adSeqNum;
    double adMMp;
    
    char clippedInfo;
    
    uint32 clippedAdN;
    uint32 clippedAdMM;
    uint32 clippedN;
    
    std::unique_ptr<ClipCR4> cr4;

    void initialize(uint32 Nin, const std::string &adSeqIn, uint32 afterAdNin, double adMMpIn);
    uint32 clip(uint64 &Lread, char *SeqNum);
    void clipChunk(char *chArr, uint64 chSize);
    void clipChunk(char *chArr, uint64 chSize, const std::function<bool(const ClipBatch&)> &alignAll);
    std::vector<uint8> clipCodes;
    std::vector<uint8*> clipStore;
    std::vector<int> clipResults;

};

#endif
