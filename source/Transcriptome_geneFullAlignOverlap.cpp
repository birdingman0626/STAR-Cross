#include "Transcriptome.h"
#include "serviceFuns.cpp"
#include "ReadAnnotations.h"
using namespace std;
void Transcriptome::geneFullAlignOverlap(uint64 nA, Transcript **aAll, int32 strandType, ReadAnnotFeature &annFeat)
{

    annFeat.fAlign.resize(nA);
    for (uint32 iA=0; iA<nA; iA++) {
        Transcript &a = *aAll[iA];

        int64 gi1=-1;

        for (int64 ib=a.nExons-1; ib>=0; ib--) {

            uint64 be1=a.exons[ib][EX_G]+a.exons[ib][EX_L]-1;
            gi1=binarySearch1a<uint64>(be1, geneFull.s, (int32) nGe);

            while (gi1>=0 && geneFull.eMax[gi1]>=a.exons[ib][EX_G]) {
                if (geneFull.e[gi1]>=a.exons[ib][EX_G]) {
                    int32 str1 = geneFull.str[gi1]==1 ? a.Str : 1-a.Str;
                    if (strandType==-1 || strandType==str1)  {
                        annFeat.fSet.insert(geneFull.g[gi1]);
                        annFeat.fAlign[iA].insert(geneFull.g[gi1]);
                    };
                };
                --gi1;
            };
        };
    };
     
};


