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

        // per-read cache of the chimeric segments, one per align of trAll in window order;
        // kept as members so their storage is reused from read to read
        std::vector <ChimericSegment> segs;
        std::vector <char> segGood;
        std::vector <std::pair<uint64,uint64>> segBlocks; // sorted read-order exon blocks of all segments
        std::vector <uint64> segBlockStart; // segs[i] blocks are segBlocks[segBlockStart[i]..segBlockStart[i+1])
        void prepareSegments(uint64 nWin);
        int chimericAlignScore(uint64 i1, uint64 i2) const;

    public:
        std::vector <ChimericAlign> chimAligns;

        ChimericDetection(Parameters &Pin, Transcript ***trAll, uint64 *nWinTr, char** Read1in, Genome &genomeIn, std::fstream *ostreamChimJunctionIn, ReadAlign *RA);
        ~ChimericDetection() { releaseChimAligns(); } // the last read's stitched copies
        ChimericDetection(const ChimericDetection&) = delete; // chimAligns own raw copies
        ChimericDetection& operator=(const ChimericDetection&) = delete;
        void releaseChimAligns(); // frees al1/al2 copied by chimericStitching, clears chimAligns
        bool chimericDetectionMult(uint64 nWin, uint64 *readLength, int maxNonChimAlignScore, ReadAlign *PEunmergedRA);
        std::fstream *ostreamChimJunction;
};

#endif
