#ifndef CODE_ChimericDetection
#define CODE_ChimericDetection

#include "IncludeDefine.h"
#include "Parameters.h"
#include "Transcript.h"
#include "ChimericAlign.h"
#include "Genome.h"

class ReadAlign;

class ChimericDetection {
    private:
        Parameters &P;
        ReadAlign *RA;
        Transcript ***trAll;
        uint64 nW, *nWinTr;
        char** Read1;
        Genome &outGen;

        std::vector <ChimericSegment> segs;
        std::vector <char> segGood;
        std::vector <std::pair<uint64,uint64>> segBlocks;
        std::vector <uint64> segBlockStart;
        void prepareSegments(uint64 nWin);
        int chimericAlignScore(uint64 i1, uint64 i2) const;

    public:
        std::vector <ChimericAlign> chimAligns;

        ChimericDetection(Parameters &Pin, Transcript ***trAll, uint64 *nWinTr, char** Read1in, Genome &genomeIn, std::fstream *ostreamChimJunctionIn, ReadAlign *RA);
        ~ChimericDetection() { releaseChimAligns(); }
        ChimericDetection(const ChimericDetection&) = delete;
        ChimericDetection& operator=(const ChimericDetection&) = delete;
        void releaseChimAligns();
        bool chimericDetectionMult(uint64 nWin, uint64 *readLength, int maxNonChimAlignScore, ReadAlign *PEunmergedRA);
        std::fstream *ostreamChimJunction;
};

#endif
