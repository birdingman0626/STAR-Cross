//#include "blocksOverlap.h"
#include "ChimericDetection.h"
#include "ChimericSegment.h"
#include "ReadAlign.h"
using namespace std;
// Build the chimeric segment of every align once per read, with its read-order exon blocks
// sorted, so that scoring a segment pair below allocates nothing.
void ChimericDetection::prepareSegments(uint64 nWin)
{
    segs.clear();
    segGood.clear();
    segBlocks.clear();
    segBlockStart.clear();
    for (uint64 iW=0; iW<nWin; iW++) {
        for (uint64 iA=0; iA<nWinTr[iW]; iA++) {
            segs.emplace_back(P, *trAll[iW][iA]);
            ChimericSegment &seg = segs.back();
            segGood.push_back(seg.segmentCheck());
            segBlockStart.push_back(segBlocks.size());
            if (P.pCh.legacyScoring || !segGood.back())
                continue; // blocks are only used by the default overlap below
            const Transcript &al = seg.align;
            for (uint64 iex = 0; iex < al.nExons; ++iex) {
                uint64 roS = al.Str == 0
                    ? al.exons[iex][EX_R]
                    : al.Lread - al.exons[iex][EX_R] - al.exons[iex][EX_L];
                uint64 roE = al.Str == 0
                    ? al.exons[iex][EX_R] + al.exons[iex][EX_L] - 1
                    : al.Lread - al.exons[iex][EX_R] - 1;
                // Shift paired-end coords past the inter-mate gap byte
                if (roS > al.readLength[0]) roS--;
                if (roE > al.readLength[0]) roE--;
                segBlocks.push_back({roS, roE});
            };
            sort(segBlocks.begin() + segBlockStart.back(), segBlocks.end());
        };
    };
    segBlockStart.push_back(segBlocks.size());
};

int ChimericDetection::chimericAlignScore(uint64 i1, uint64 i2) const
{
    const ChimericSegment &seg1 = segs[i1], &seg2 = segs[i2];
    int chimScore=0;
    // Compute read-space overlap between the two chimeric segments.
    // Legacy (--legacy ChimericScoring): scalar min/max on segment endpoints — matches upstream 2.7.11b.
    // Default: sorted exon-block interval sweep, correct for multi-exon/multi-mate layouts.
    uint64 chimOverlap;
    if (P.pCh.legacyScoring) {
        chimOverlap = seg2.roS>seg1.roS ? (seg2.roS>seg1.roE ? 0 : seg1.roE-seg2.roS+1) : (seg2.roE<seg1.roS ? 0 : seg2.roE-seg1.roS+1);
    } else {
        chimOverlap = 0;
        uint64 b1 = segBlockStart[i1], e1 = segBlockStart[i1+1];
        uint64 b2 = segBlockStart[i2], e2 = segBlockStart[i2+1];
        while (b1 < e1 && b2 < e2) {
            uint64 s = max(segBlocks[b1].first,  segBlocks[b2].first);
            uint64 e = min(segBlocks[b1].second, segBlocks[b2].second);
            if (s <= e)
                chimOverlap += e - s + 1;
            uint64 end1 = segBlocks[b1].second;
            uint64 end2 = segBlocks[b2].second;
            if (end1 <= end2) ++b1;
            if (end2 <= end1) ++b2;
        };
    };
    bool diffMates=(seg1.roE < seg1.align.readLength[0] && seg2.roS >= seg1.align.readLength[0]) || (seg2.roE < seg1.align.readLength[0] && seg1.roS >= seg1.align.readLength[0]);

    //segment lengths && (different mates || small gap between segments)
    if (seg1.roE > seg1.P.pCh.segmentMin + seg1.roS + chimOverlap && seg2.roE > seg1.P.pCh.segmentMin + seg2.roS + chimOverlap  \
        && ( diffMates || ( (seg1.roE + seg1.P.pCh.segmentReadGapMax + 1) >= seg2.roS && (seg2.roE + seg1.P.pCh.segmentReadGapMax + 1) >= seg1.roS ) ) )
    {
       chimScore = seg1.align.maxScore + seg2.align.maxScore - (int)chimOverlap; //subtract overlap to avoid double counting
    };

    return chimScore;
};

/////////////////////////////////////////////////////////////
void ChimericDetection::releaseChimAligns() {
    for (auto cAit=chimAligns.begin(); cAit<chimAligns.end(); cAit++) {//deallocate aligns
        if (cAit->stitchingDone) {//al1,al2 were allocated
            delete cAit->al1;
            delete cAit->al2;
        };
    };
    chimAligns.clear();
};

bool ChimericDetection::chimericDetectionMult(uint64 nWin, uint64 *readLength, int maxNonChimAlignScore, ReadAlign *PEunmergedRA) {

    releaseChimAligns(); // previous read's alignments
    int chimScoreBest=0;
    std::size_t bestChimAlign=0; // points to element of chimAligns with highest chimScoreBest

    int maxPossibleAlignScore = (int)(readLength[0]+readLength[1]);
    int minScoreToConsider = P.pCh.scoreMin;
    if (maxNonChimAlignScore >= minScoreToConsider)
        minScoreToConsider = maxNonChimAlignScore + 1;
    if ((maxPossibleAlignScore - P.pCh.scoreDropMax) > minScoreToConsider)
        minScoreToConsider = maxPossibleAlignScore - P.pCh.scoreDropMax;

    prepareSegments(nWin);

    uint64 i1 = 0; // index of seg1 in segs
    for (uint64 iW1=0; iW1<nWin; iW1++) {//cycle windows
        for (uint64 iA1=0; iA1<nWinTr[iW1]; iA1++, i1++) {//cycle aligns in the window

            if (!segGood[i1])
                continue; //seg1 is bad - skip
            ChimericSegment &seg1 = segs[i1];

            uint64 i2 = i1 + 1; // the aligns after seg1: the rest of its window, then all later windows
            for (uint64 iW2=iW1; iW2<nWin; iW2++) {//check all windows for chimeras
                for (uint64 iA2=(iW1!=iW2 ? 0 : iA1+1); iA2<nWinTr[iW2]; iA2++, i2++) {//cycle over aligns in the window
                    //for the same window, start iA2 at iA1+1 to avoid duplicating

                    if (!segGood[i2])
                        continue; //seg2 is bad - skip
                    ChimericSegment &seg2 = segs[i2];

                    if (seg1.str!=0 && seg2.str!=0 && seg2.str!=seg1.str)
                        continue; //chimeric segments have to have consistent strands. TODO: make this optional

                    // the score is either 0 or maxScore1+maxScore2 minus a non-negative overlap
                    if (max(0, seg1.align.maxScore + seg2.align.maxScore) < minScoreToConsider)
                        continue;

                    int chimScore=chimericAlignScore(i1,i2);

                    if (chimScore >= minScoreToConsider) {//candidate chimera
                        ChimericAlign chAl(seg1, seg2, chimScore, outGen, RA);

                        if (!chAl.chimericCheck())
                            continue; //check chimeric alignment

                        //re-calculated chimScoreBest includes non-canonical penalty, so the re-calculated score is lower, in some cases it goes to 0 if some checks are not passed
                        chAl.chimericStitching(outGen.G, Read1);
                        // rescore after stitching.
                        if (chAl.chimScore >= minScoreToConsider) { // survived stitching.
                            chimAligns.push_back(chAl);//add this chimeric alignment

                            if (chimAligns.back().chimScore > chimScoreBest) {
                                chimScoreBest=chimAligns.back().chimScore;
                                bestChimAlign = chimAligns.size()-1;
                                if ((chimScoreBest - (int)P.pCh.multimapScoreRange) > minScoreToConsider)
                                    // best score increased, so subsequent alignment candidates must score higher
                                    minScoreToConsider = chimScoreBest - (int)P.pCh.multimapScoreRange;
                            };
                        } // endif stitched chimera survived.
                        else {
                            // al1, al2 allocated during stitching
                            delete chAl.al1;
                            delete chAl.al2;
                        };

                    }; // endif meets chim score criteria
                };//cycle over window2 aligns
            };//cycle over window2
        };//cycle over window1 aligns
    };//cycle over window1

    if (chimScoreBest==0)
        return false;

    uint64 chimN=0;
    for (auto cAit=chimAligns.begin(); cAit<chimAligns.end(); cAit++) {
        //scan all chimeras, find the number within score range
        if (cAit->chimScore >= minScoreToConsider)
            ++chimN;
    };

    if (chimN > P.pCh.multimapNmax) //too many loci
        return false;

    uint64 iTr = 0; //keep track of "HI" SAM attribute
    for (std::size_t i = 0; i < chimAligns.size(); i++) {//output chimeras within score range
        if (chimAligns[i].chimScore >= minScoreToConsider) {

            if (P.pCh.out.junctions)
                chimAligns[i].chimericJunctionOutput(*ostreamChimJunction, chimN, maxNonChimAlignScore, PEunmergedRA != NULL, chimScoreBest, maxPossibleAlignScore);

            if (P.pCh.out.bam) {
                // convert merged SE chimera to PE chimera if this is a merged chimera
                if (PEunmergedRA != NULL) {
                    chimAligns[i].RA = PEunmergedRA;
                    chimAligns[i].RA->peOverlapChimericSEtoPE(chimAligns[i].al1, chimAligns[i].al2, chimAligns[i].al1, chimAligns[i].al2);
                };
                chimAligns[i].chimericBAMoutput(chimAligns[i].al1, chimAligns[i].al2, chimAligns[i].RA, iTr, chimN, i == bestChimAlign, P);
            };
            iTr++;

        };
    };

    return chimN > 0;
};//END
