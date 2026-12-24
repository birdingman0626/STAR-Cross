#include "Transcriptome.h"
#include "serviceFuns.cpp"
#include "ReadAnnotations.h"
using namespace std;
void Transcriptome::geneFullAlignOverlap_ExonOverIntron(uint64 nA, Transcript **aAll, int32 strandType, ReadAnnotFeature &annFeat, ReadAnnotFeature &annFeatGeneConcordant)
{
    if (annFeatGeneConcordant.fSet.size()>0) {
        annFeat = annFeatGeneConcordant;
        annFeat.ovType = ReadAnnotFeature::overlapTypes::exonic;
        return;
    };

    annFeat.fAlign.resize(nA);
    for (uint32 iA=0; iA<nA; iA++) {
        Transcript &a = *aAll[iA];
            
        uint64 aS = a.exons[0][EX_G];
        uint64 aE = a.exons[a.nExons-1][EX_G] + a.exons[a.nExons-1][EX_L]-1;
            
        int64 gi1=binarySearch1a<uint64>(aS, geneFull.s, (int32) nGe);
                
        while (gi1>=0 && geneFull.eMax[gi1]>=aE) {
            if (geneFull.e[gi1]>=aE) {
                int32 str1 = geneFull.str[gi1]==1 ? a.Str : 1-a.Str;
                if (strandType==-1 || strandType==str1)  {
                    annFeat.fSet.insert(geneFull.g[gi1]);
                    annFeat.fAlign[iA].insert(geneFull.g[gi1]);
                };
            };
            --gi1;
        };
    };
    if (annFeat.fSet.size()>0)
        annFeat.ovType = ReadAnnotFeature::overlapTypes::intronic;
};


