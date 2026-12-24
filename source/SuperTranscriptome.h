#ifndef H_SuperTranscriptome
#define H_SuperTranscriptome

#include "IncludeDefine.h"
#include "Parameters.h"

struct sjInfo {
    uint32 start;
    uint32 end;
    uint32 tr;
    uint32 super;
};

class SuperTranscript {
public:
    uint8 *seqP;
    uint32 length;
    std::vector<std::array<uint32,3>> sjC;
    std::vector<uint32> sjDonor;
};


class SuperTranscriptome {
    private:
    Parameters &P;
public:   
    std::vector<uint8> seqConcat;
    std::vector<std::vector<uint8>> seq;
    std::vector<uint64> trIndex;
    std::vector<std::array<uint64,2>> trStartEnd;
    std::vector<sjInfo> sj;
    
    std::vector<SuperTranscript> superTrs;
    uint32 sjNmax, sjDonorNmax;
    uint32 N;
    
    
    SuperTranscriptome(Parameters &P) : P(P) {};
    void sjCollapse();
    void load(char *G, std::vector<uint64> &chrStart, std::vector<uint64> &chrLength);
};
#endif
