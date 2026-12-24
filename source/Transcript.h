#ifndef CODE_Transcript
#define CODE_Transcript

#include "IncludeDefine.h"
#include "Parameters.h"
#include "Variation.h"
#include "Genome.h"
#include <set>

class Transcript {
public:
    uint64 exons[MAX_N_EXONS][EX_SIZE];
    std::vector <std::array<uint32,2>> cigar;
    
    uint64 shiftSJ[MAX_N_EXONS][2];
    int canonSJ[MAX_N_EXONS];
    uint8 sjAnnot[MAX_N_EXONS];
    uint8 sjStr[MAX_N_EXONS];
    uint64 intronMotifs[3];
    uint8 sjMotifStrand;
    bool sjYes=false;

    uint64 nExons;

    uint64 *readLengthOriginal, *readLength;
    uint64 Lread, readLengthPairOriginal;
    uint64 iRead;
    uint64 readNmates;
    char *readName;

    int iFrag;

    uint64 rStart, roStart, rLength, gStart, gLength, cStart;
    uint64 Chr,Str,roStr;
    uint32 haploType;
    
    bool primaryFlag;

    uint64 nMatch;
    uint64 nMM;
    uint64 mappedLength;

    uint64 extendL;
    intScore maxScore;

    uint64 nGap, lGap;
    uint64 nDel;
    uint64 nIns;
    uint64 lDel;
    uint64 lIns;

    uint64 nUnique, nAnchor;

    std::vector <int32> varInd;
    std::vector <int32> varGenCoord, varReadCoord ;
    std::vector <char> varAllele;
    
    std::set <uint32> alignGenes;

    Transcript();
    void reset();
    void resetMapG();
    void resetMapG(uint64);
    void add(Transcript*);
    intScore alignScore(char **Read1, char *G, Parameters &P);
    int variationAdjust(const Genome &mapGen, char *R);
    std::string generateCigarP();
    void peOverlapSEtoPE(uint64* mSta, const Transcript &t);
    void extractSpliceJunctions(std::vector<std::array<uint64,2>> &sjOut, bool &annotYes);
    
    uint64 chrStartLengthExtended();
    
    bool transformGenome(Genome &genOut, Transcript & A);
    bool convertGenomeCigar(Genome &genOut, Transcript & A);

private:

};

#endif
