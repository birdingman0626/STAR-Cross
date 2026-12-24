#ifndef CODE_SoloBarcode
#define CODE_SoloBarcode
#include "IncludeDefine.h"
#include "SoloCommon.h"

class ParametersSolo;

class SoloBarcode {
public:
    uint32 mate;
    int32 anchorType[2];
    int32 anchorDist[2];
    
    uint32 adapterLength;
    
    std::vector<std::vector<uintCB>> wl;
    std::vector<std::vector<uintCB>> wlEd;
    std::vector<std::vector<uint32>> wlEdInd;

    uint64 wlFactor;
    std::vector<uint32> wlAdd;
    uint32 minLen;
    uint32 totalSize;
    
    uint64 iLen, iCB;
    
    bool extractBarcode(std::string &seqIn, std::string &qualIn, const uint32 aStart, std::string &bSeq, std::string &bQual);
    void sortWhiteList(ParametersSolo *pSolo);
    void extractPositionsFromString(std::string &strIn);

};

#endif