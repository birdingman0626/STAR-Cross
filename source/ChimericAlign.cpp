#include "ChimericAlign.h"
using namespace std;
ChimericAlign::ChimericAlign(ChimericSegment &seg1in, ChimericSegment &seg2in, int chimScoreIn, Genome &genomeIn, ReadAlign *RAin)
                              : seg1(seg1in), seg2(seg2in),chimScore(chimScoreIn), RA(RAin), P(seg1in.P), pCh(P.pCh), mapGen(genomeIn) {
    stitchingDone=false;

    al1=&seg1.align;
    al2=&seg2.align;

    if (al1->roStart > al2->roStart)
        swap (al1,al2);

    if (P.pCh.legacyScoring) {
        // Legacy (upstream 2.7.11b): select exons by strand/position only.
        ex1 = al1->Str==1 ? 0 : al1->nExons-1;
        ex2 = al2->Str==0 ? 0 : al2->nExons-1;
    } else {
        auto chrIdx = [this](uint64 gPos) -> uint64 {
            uint64 lo = 0, hi = mapGen.nChrReal;
            while (lo + 1 < hi) {
                uint64 mid = (lo + hi) / 2;
                if (mapGen.chrStart[mid] <= gPos) lo = mid; else hi = mid;
            }
            return lo;
        };

        int bestEx1 = -1, bestEx2 = -1;
        uint64 bestOverlap = 0;
        for (uint64 i1 = 0; i1 < al1->nExons; i1++) {
            uint64 rs1 = al1->exons[i1][EX_R];
            uint64 re1 = rs1 + al1->exons[i1][EX_L];
            uint64 gs1 = al1->exons[i1][EX_G];
            for (uint64 i2 = 0; i2 < al2->nExons; i2++) {
                uint64 rs2 = al2->exons[i2][EX_R];
                uint64 re2 = rs2 + al2->exons[i2][EX_L];
                uint64 gs2 = al2->exons[i2][EX_G];
                uint64 s = max(rs1, rs2);
                uint64 e = min(re1, re2);
                if (s >= e) continue;
                if (gs1 - rs1 == gs2 - rs2) continue;
                if (chrIdx(gs1) == chrIdx(gs2)) continue;
                uint64 overlap = e - s;
                if (overlap > bestOverlap) {
                    bestOverlap = overlap;
                    bestEx1 = i1;
                    bestEx2 = i2;
                }
            }
        }

        if (bestEx1 >= 0) {
            ex1 = bestEx1;
            ex2 = bestEx2;
            if (al1->exons[ex1][EX_iFrag] > al2->exons[ex2][EX_iFrag]) {
                swap(al1, al2);
                swap(ex1, ex2);
            }
        } else {
            ex1 = al1->Str==1 ? 0 : al1->nExons-1;
            ex2 = al2->Str==0 ? 0 : al2->nExons-1;
        }
    }
};

bool ChimericAlign::chimericCheck() {
    bool chimGood=true;

    chimGood = chimGood && al1->exons[ex1][EX_iFrag] <= al2->exons[ex2][EX_iFrag];

    chimGood = chimGood && (al1->exons[ex1][EX_iFrag] < al2->exons[ex2][EX_iFrag] || (al1->exons[ex1][EX_L] >= pCh.junctionOverhangMin &&  al2->exons[ex2][EX_L] >= pCh.junctionOverhangMin) );

    return chimGood;
};
