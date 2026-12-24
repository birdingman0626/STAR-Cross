#include "ReadAlign.h"
#include "OutSJ.h"
using namespace std;
void ReadAlign::outputTranscriptSJ(Transcript const &trOut, uint64 nTrOut, OutSJ *outSJ, uint64 sjReadStartN) {

    if (trOut.nExons==0)
        return;

    for (uint64 iex=0;iex<trOut.nExons-1;iex++) {
        if (trOut.canonSJ[iex]>=0) {
            outSJ->oneSJ.junctionPointer(outSJ->data, outSJ->N);
            *outSJ->oneSJ.start=trOut.exons[iex][EX_G]+trOut.exons[iex][EX_L];
            *outSJ->oneSJ.gap=trOut.exons[iex+1][EX_G]-*outSJ->oneSJ.start;
            *outSJ->oneSJ.overhangLeft = min ( (uint32) trOut.exons[iex][EX_L],(uint32) trOut.exons[iex+1][EX_L] );
            *outSJ->oneSJ.overhangRight = *outSJ->oneSJ.overhangLeft;

            bool duplicateSJ(false);
            for (uint64 ii=sjReadStartN; ii<outSJ->N; ii++) {
                if ( *outSJ->oneSJ.start == loadUnaligned<uint64>(outSJ->data+ii*Junction::dataSize+Junction::startP) \
                  && *outSJ->oneSJ.gap   == loadUnaligned<uint32>(outSJ->data+ii*Junction::dataSize+Junction::gapP) ) {
                    duplicateSJ=true;
                    UnalignedPointer<uint16> overhang1=(uint16*) (outSJ->data+ii*Junction::dataSize+Junction::overhangLeftP);
                    if (*overhang1<*outSJ->oneSJ.overhangLeft) {
                        *overhang1=*outSJ->oneSJ.overhangLeft;
                        storeUnaligned(outSJ->data+ii*Junction::dataSize+Junction::overhangRightP, static_cast<uint16>(*overhang1));
                    };
                    break;
                };
            };
            if (duplicateSJ) continue;

            *outSJ->oneSJ.motif=trOut.canonSJ[iex];
            *outSJ->oneSJ.strand=(char) (trOut.canonSJ[iex]==0 ? 0 : (trOut.canonSJ[iex]+1)%2+1);
            *outSJ->oneSJ.annot=trOut.sjAnnot[iex];
            if (nTrOut==1) {
                *outSJ->oneSJ.countUnique=1;
                *outSJ->oneSJ.countMultiple=0;
            } else {
                *outSJ->oneSJ.countMultiple=1;
                *outSJ->oneSJ.countUnique=0;
            };

            outSJ->N++;
        };
    };
};
