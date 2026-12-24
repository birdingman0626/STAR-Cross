#include "ReadAlign.h"
#include "GlobalVariables.h"
#include "ErrorWarning.h"
#include "OutputAlignmentSelection.h"
using namespace std;
void ReadAlign::serializeAlignments(AlignmentResultView result)
{
    uint64 nTrOutSAM=result.count;
    auto* trOutSAM=result.candidates;
    auto* trBestSAM=result.best;
    outBAMbytes=0;
    mateMapped[0] = mateMapped[1] = false;

    if (unmapType < 0 && outFilterBySJoutPass) {

        nTrOutSAM=selectOutputAlignments(
            {P.outSAMfilter.yes,P.outSAMfilter.yes && P.outSAMfilter.KeepOnlyAddedReferences,
             P.outSAMfilter.yes && P.outSAMfilter.KeepAllAddedReferences,mapGen.genomeInsertChrIndFirst},
            trOutSAM,nTrOutSAM);
        if (!nTrOutSAM && P.outSAMfilter.yes && (result.count ||
            (!P.outSAMfilter.KeepOnlyAddedReferences && P.outSAMfilter.KeepAllAddedReferences))) return;

        auto nTrOutWrite=min(P.output.maxAlignments,nTrOutSAM);

        for (uint64 iTr=0;iTr<nTrOutWrite;iTr++) {
            bool mateMapped1[2]={false,false};
            mateMapped1[trOutSAM[iTr]->exons[0][EX_iFrag]]=true;
            mateMapped1[trOutSAM[iTr]->exons[trOutSAM[iTr]->nExons-1][EX_iFrag]]=true;

            if (P.outSAMbool) {
                outBAMbytes+=outputTranscriptSAM(*(trOutSAM[iTr]), nTrOutSAM, iTr, (uint64) -1, (uint64) -1, 0, -1, NULL, outSAMstream);
                if (P.outSAMunmapped.keepPairs && P.readNmates>1 && ( !mateMapped1[0] || !mateMapped1[1] ) ) {
                    outBAMbytes+= outputTranscriptSAM(*(trOutSAM[iTr]), 0, 0, (uint64) -1, (uint64) -1, 0, 4, mateMapped1, outSAMstream);
                };
            };

            if (P.outBAMunsorted || P.outBAMcoord) {
                alignBAM(*(trOutSAM[iTr]), nTrOutSAM, iTr, mapGen.chrStart[trOutSAM[iTr]->Chr], (uint64) -1, (uint64) -1, 0, -1, NULL, P.outSAMattrOrder,outBAMoneAlign, outBAMoneAlignNbytes);

                if (P.outBAMunsorted) {
                    for (uint64 imate=0; imate<P.readNmates; imate++) {
                        outBAMunsorted->unsortedOneAlign(outBAMoneAlign[imate], outBAMoneAlignNbytes[imate], (imate>0 || iTr>0) ? 0 : (outBAMoneAlignNbytes[0]+outBAMoneAlignNbytes[1])*2*nTrOutWrite);
                    };
                    if (P.outSAMunmapped.keepPairs && P.readNmates>1 && ( !mateMapped1[0] || !mateMapped1[1] ) ) {
                        alignBAM(*trOutSAM[iTr], 0, 0, mapGen.chrStart[trOutSAM[iTr]->Chr], (uint64) -1, (uint64) -1, 0, 4, mateMapped1, P.outSAMattrOrder, outBAMoneAlign, outBAMoneAlignNbytes);
                        for (uint64 imate=0; imate<P.readNmates; imate++) {
                            outBAMunsorted->unsortedOneAlign(outBAMoneAlign[imate], outBAMoneAlignNbytes[imate], (imate>0 || iTr>0) ? 0 : (outBAMoneAlignNbytes[0]+outBAMoneAlignNbytes[1])*2*nTrOutWrite);
                        };
                    };
                };

                if (P.outBAMcoord) {
                    for (uint64 imate=0; imate<P.readNmates; imate++) {
                        outBAMcoord->coordOneAlign(outBAMoneAlign[imate], outBAMoneAlignNbytes[imate], (iReadAll<<32) | (iTr<<8) | trOutSAM[iTr]->exons[0][EX_iFrag] );
                    };
                };
            };
        };

        mateMapped[trBestSAM->exons[0][EX_iFrag]] = true;
        mateMapped[trBestSAM->exons[trBestSAM->nExons-1][EX_iFrag]] = true;

        if (P.readNmates>1 && !(mateMapped[0] && mateMapped[1]) ) {
            unmapType=4;
        };

        if (unmapType==4 && P.outSAMunmapped.within) {
            if (P.outSAMbool && !P.outSAMunmapped.keepPairs ) {
                outBAMbytes+= outputTranscriptSAM(*trBestSAM, 0, 0, (uint64) -1, (uint64) -1, 0, unmapType, mateMapped, outSAMstream);
            };

            if ( P.outBAMcoord || (P.outBAMunsorted && !P.outSAMunmapped.keepPairs) ) {
                alignBAM(*trBestSAM, 0, 0, mapGen.chrStart[trBestSAM->Chr], (uint64) -1, (uint64) -1, 0, unmapType, mateMapped, P.outSAMattrOrder, outBAMoneAlign, outBAMoneAlignNbytes);
                for (uint64 imate=0; imate<P.readNmates; imate++) {
                    if (P.outBAMunsorted && !P.outSAMunmapped.keepPairs) {
                        outBAMunsorted->unsortedOneAlign(outBAMoneAlign[imate], outBAMoneAlignNbytes[imate], imate>0 ? 0 : outBAMoneAlignNbytes[0]+outBAMoneAlignNbytes[1]);
                    };
                    if (P.outBAMcoord) {//KeepPairs option does not affect for sorted BAM since we do not want multiple entries for the same unmapped read
                        outBAMcoord->coordOneAlign(outBAMoneAlign[imate], outBAMoneAlignNbytes[imate], iReadAll<<32);
                    };
                };
            };
        };

    } else if (unmapType>=0 && P.outSAMunmapped.within) {
        if (P.outBAMcoord || P.outBAMunsorted || P.quant.trSAM.bamYes) {
            alignBAM(*trBestSAM, 0, 0, mapGen.chrStart[trBestSAM->Chr], (uint64) -1, (uint64) -1, 0, unmapType, mateMapped, P.outSAMattrOrder, outBAMoneAlign, outBAMoneAlignNbytes);
            for (uint64 imate=0; imate<P.readNmates; imate++) {
                if (P.outBAMunsorted) {
                    outBAMunsorted->unsortedOneAlign(outBAMoneAlign[imate], outBAMoneAlignNbytes[imate], imate>0 ? 0 : outBAMoneAlignNbytes[0]+outBAMoneAlignNbytes[1]);
                };
                if (P.quant.trSAM.bamYes) {
                    outBAMquant->unsortedOneAlign(outBAMoneAlign[imate], outBAMoneAlignNbytes[imate], imate>0 ? 0 : outBAMoneAlignNbytes[0]+outBAMoneAlignNbytes[1]);
                };
                if (P.outBAMcoord) {
                    outBAMcoord->coordOneAlign(outBAMoneAlign[imate], outBAMoneAlignNbytes[imate], iReadAll<<32);
                };
            };
        };

        if (P.outSAMbool) {
            outBAMbytes+= outputTranscriptSAM(*trBestSAM, 0, 0, (uint64) -1, (uint64) -1, 0, unmapType, mateMapped, outSAMstream);
        };
    };
};
