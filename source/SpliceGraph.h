#ifndef H_SpliceGraph
#define H_SpliceGraph
#include "GTF.h"
#include "Transcript.h"

class ReadAlign;

class SpliceGraph {
public:
    typedef int32 typeAlignScore;
    typedef uint32 typeSeqLen;
    
    SuperTranscriptome &superTrome;
    
    const static typeSeqLen maxSeqLength = 100000;
    typeAlignScore **scoringMatrix, *scoreTwoColumns[2];
    const static typeSeqLen maxMatrixSize = 1000000000;
    uint8 directionMatrix[maxMatrixSize];
    uint32 *sjDindex;
    
    int8_t gapPenalty = -1;
    int8_t matchScore = 1;
    int8_t misMatchPenalty = -1;
    
    typedef uint16 typeSuperTrSeedCount;
    typeSuperTrSeedCount *superTrSeedCount;
    
    struct {
        uint32 nMap, nMM, nI, nD, nSJ;
        std::array<SpliceGraph::typeSeqLen, 2> aStart, aEnd;
    } alignInfo;
    
    
    
    SpliceGraph(SuperTranscriptome &superTrome, Parameters &P, ReadAlign *RA);
    ~SpliceGraph() = default;

    typeAlignScore swScoreSpliced(const char *readSeq, const uint32 readLen, const SuperTranscript &superTr, std::vector<std::array<uint32,2>> &cigar);
    void findSuperTr(const char *readSeq, const char *readSeqRevCompl, const uint32 readLen, const std::string &readName, Genome &mapGen);
    
private:
    std::unique_ptr<typeSuperTrSeedCount[]> seedCountStorage;
    std::unique_ptr<typeAlignScore*[]> scoringViews;
    std::array<std::unique_ptr<typeAlignScore[]>,2> columnStorage;
    std::vector<std::unique_ptr<typeAlignScore[]>> scoringStorage;
    std::unique_ptr<uint32[]> junctionIndexStorage;
    Parameters &P;
    ReadAlign *RA;

    typeAlignScore swFillMatrix(const char *readSeq, const uint32 readLen, const SuperTranscript &superTr);
    void swTraceback(const char *readSeq, const uint32 readLen, const SuperTranscript &superTr, std::vector<std::array<uint32,2>> &cigar);
};

#endif
