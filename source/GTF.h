#ifndef H_GTF
#define H_GTF

#include <fstream>
#include <map>
#include <sstream>

#include "IncludeDefine.h"
#include "Parameters.h"
#include "SjdbClass.h"
#include "Genome.h"
#include "SuperTranscriptome.h"

class GTF {
private:
    Genome &genome;
    Parameters &P;
    std::string dirOut;
    SjdbClass &sjdbLoci;
public:
    bool gtfYes; 

    enum {exT,exS,exE,exG,exL};
    uint64 exonN;
    std::vector<std::array<uint64,exL>> exonLoci;
    std::vector<uint32> transcriptStrand;
    std::vector <std::string> transcriptID, geneID;    
    std::vector<std::array<std::string,2>> geneAttr;

    std::vector<std::vector<uint8>> transcriptSeq;
    std::vector<std::array<uint64,2>> transcriptStartEnd;

    SuperTranscriptome superTrome;
    
    GTF(Genome &genomeIn, Parameters &Pin, const std::string &dirOut, SjdbClass &sjdbLoci);
    uint64 transcriptGeneSJ(const std::string &dirOutArg);
    void superTranscript();

private:
    struct SuperTranscriptLayout {
        uint64 nMinusStrandOffset=0;
        std::vector<std::array<uint64,2>> mergedIntervals;
        std::vector<std::array<uint64,2>> superTrStartEnd;
        std::vector<uint64> mergedIntervalsSuperTrIndex;
    };
    void superTranscriptWriteFullGenome();
    void superTranscriptFillMinusStrand();
    void superTranscriptConvertMinusStrand(const SuperTranscriptLayout &layout);
    void superTranscriptCondenseGenome(SuperTranscriptLayout &layout);
    void superTranscriptMergeTranscripts(SuperTranscriptLayout &layout);
    void superTranscriptSequences(const SuperTranscriptLayout &layout);
    void superTranscriptNormalSequences();
    void superTranscriptJunctions(const SuperTranscriptLayout &layout);
    void superTranscriptReplaceGenome(const SuperTranscriptLayout &layout);
    void superTranscriptWriteConversion(const SuperTranscriptLayout &layout);
    void gtfCountExons(std::ifstream &sjdbStreamIn);
    void gtfLoadExons(std::ifstream &sjdbStreamIn);
    void gtfAddExon(const std::string &oneLine, std::istringstream &oneLineStream, std::string chr1,
                    std::map <std::string,uint64> &transcriptIDnumber, std::map <std::string,uint64> &geneIDnumber);
    void transcriptGeneSJwriteExonGeneInfo(const std::string &dirOutArg);
    void transcriptGeneSJwriteTranscriptInfo(const std::string &dirOutArg);
    uint64 transcriptGeneSJjunctions(uint64 *sjLoci);
    void transcriptGeneSJcollapse(const uint64 *sjLoci, uint64 sjN);
    void transcriptGeneSJwriteList(const std::string &dirOutArg, uint64 sjdbN1);
};

#endif
