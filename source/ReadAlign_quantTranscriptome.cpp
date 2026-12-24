#include "Transcriptome.h"
#include "ReadAlign.h"
#include "Transcript.h"
#include "serviceFuns.cpp"
#include "transcriptomePrimary.h"
#include <random>
using namespace std;
uint64 ReadAlign::quantTranscriptome (Transcriptome *Tr, uint64 nAlignG, Transcript **alignG, Transcript *alignT) {
    uint64 nAlignT=0;
    for (uint64 iag=0; iag<nAlignG; iag++) {

        Transcript *align1=alignG[iag];

        if (!P.quant.trSAM.indel && (align1->nDel>0 || align1->nIns>0) ) {
            continue;
        };
        if (!P.quant.trSAM.singleEnd && (P.readNmates==2 && align1->exons[0][EX_iFrag]==align1->exons[align1->nExons-1][EX_iFrag]) ) {
            continue;
        };

        Transcript align2;
        if (!P.quant.trSAM.softClip) {
            uint64 nMM1=0;
            char* R=Read1[align1->roStr==0 ? 0:2];
            align2=*align1;
            
            for (uint32 iab=0; iab<align2.nExons; iab++) {
                uint64 left1=0,right1=0;
                if (iab==0) {
                    left1=align2.exons[iab][EX_R];
                } else if (align2.canonSJ[iab-1]==-3) {
                    left1=align2.exons[iab][EX_R]-readLength[align2.exons[iab-1][EX_iFrag]]-1;
                };
                if (iab==align2.nExons-1) {
                    right1=Lread-align2.exons[iab][EX_R]-align2.exons[iab][EX_L];

                } else if (align2.canonSJ[iab]==-3) {
                    right1=readLength[align2.exons[iab][EX_iFrag]]-align2.exons[iab][EX_R]-align2.exons[iab][EX_L];
                };

                for (uint64 b=1; b<=left1 ; b++) {
                    char r1=R[align2.exons[iab][EX_R]-b];
                    char g1=mapGen.G[align2.exons[iab][EX_G]-b];
                    if ( r1!=g1 && r1<4 && g1<4) ++nMM1;
                };
                for (uint64 b=0; b<right1 ; b++) {
                    char r1=R[align2.exons[iab][EX_R]+align2.exons[iab][EX_L]+b];
                    char g1=mapGen.G[align2.exons[iab][EX_G]+align2.exons[iab][EX_L]+b];
                    if ( r1!=g1 && r1<4 && g1<4) ++nMM1;
                };
                align2.exons[iab][EX_R] -= left1;
                align2.exons[iab][EX_G] -= left1;
                align2.exons[iab][EX_L] += left1+right1;
            };

            if ( (align2.nMM + nMM1) > min(outFilterMismatchNmaxTotal, (uint64) (P.alignFilter.mismatchOverLengthMax*(Lread-1)) ) ) {
                continue;
            };
            
            align1 = &align2;
        };

        nAlignT += Tr->quantAlign(*align1,alignT+nAlignT);
    };

    if (P.quant.trSAM.bamYes) {
        // Draw in both modes so the thread's random stream, used by later
        // choices such as --outMultimapperOrder Random, stays the same.
        uint64 iPrimary = int(rngUniformReal0to1(rngMultOrder)*nAlignT);
        if (P.quant.trSAM.primaryByReadIndex)
            iPrimary = transcriptomePrimaryByReadIndex(P.runRNGseed, iReadAll, nAlignT);
        alignT[iPrimary].primaryFlag=true;

        for (uint64 iatr=0;iatr<nAlignT;iatr++) {
            alignBAM(alignT[iatr], nAlignT, iatr, 0, (uint64) -1, (uint64) -1, 0, -1, NULL, P.outSAMattrOrderQuant, outBAMoneAlign, outBAMoneAlignNbytes, true);
            for (uint64 imate=0; imate<P.readNmates; imate++) {
                outBAMquant->unsortedOneAlign(outBAMoneAlign[imate], outBAMoneAlignNbytes[imate], (imate>0 || iatr>0) ? 0 : (outBAMoneAlignNbytes[0]+outBAMoneAlignNbytes[1])*2*nAlignT);
            };
        };
    };

    return nAlignT;
};
