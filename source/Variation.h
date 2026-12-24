#ifndef CODE_Variation
#define CODE_Variation

#include "IncludeDefine.h"
#include "Parameters.h"
#include <array>

class SNP
{
public:
    uint32 N=0;
    uint64* loci=nullptr;
    std::vector<uint64> lociV;
    std::vector<std::array<char,3>> nt;

    void snpOnBlocks(uint64 blockStart, uint64 blockL, int blockShift, std::vector<std::vector<std::array<int,2>>> &snpV);
};

class Variation
{
public:
    Variation (Parameters &Pin, std::vector <uint64> &chrStart, std::map <std::string,uint64> &chrNameIndex, bool yesVar);
    void loadVCF(std::string fileIn);
    std::vector<std::vector<std::array<int,2>>> sjdbSnp(uint64 sjStart, uint64 sjEnd, uint64 sjdbOverhang1);

    bool yes;
    SNP snp;

    Parameters &P;

private:
    std::unique_ptr<uint64[]> snpLociStorage;
    std::string vcfFile;

    std::vector <uint64> &chrStart;
    std::map <std::string,uint64> &chrNameIndex;
};

#endif
