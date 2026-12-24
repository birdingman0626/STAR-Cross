#include "Transcriptome.h"
#include "ReadAlign.h"
#include "serviceFuns.cpp"
#include "AlignVsTranscript.h"
#include "ReadAnnotations.h"
#include <bitset>
using namespace std;
int32 alignBlocksOverlapExons(Transcript &aG, uint16 exN1, uint32 *exSE1, uint64 trStart1, bool &sjConcord);

namespace {

struct GeneStrOverlapAlign {
    uint32 g;
    int32 ov;
    uint32 ia;
    uint32 exl;
    bool str;
    bool sjc;
};

typedef array<bool,6> OverlapTypes;
struct GeneInfo1 {
    uint32 g;
    uint32 ia;
    OverlapTypes ot;
};
const OverlapTypes otAS={false,true,false,true,false,true};

vector<GeneInfo1> geneOverlaps(const Transcriptome &T, uint64 nA, Transcript **aAll, int32 strandType)
{
    uint64 *trS=T.trS, *trE=T.trE, *trEmax=T.trEmax;
    uint8 *trStr=T.trStr;
    const uint32 nTr=T.nTr;
    vector<GeneInfo1> vGeneInfo1;
    vGeneInfo1.reserve(256);

    for (uint32 iag=0; iag<nA; iag++) {
        
        Transcript &aG=*aAll[iag];

        uint64 aGstart=aG.exons[0][EX_G];
        uint64 aGend=aG.exons[aG.nExons-1][EX_G]+aG.exons[aG.nExons-1][EX_L]-1;

        uint32 tr1=binarySearch1a<uint64>(aGstart, trS, nTr);
        if (tr1==(uint32) -1) 
            continue;

        ++tr1;
        do {
            --tr1;
            if ( aGend>trE[tr1] )
                continue;
                 
            bool str1 = int(strandType==0 ? aG.Str : 1-aG.Str) == (trStr[tr1]-1);
            str1 = str1 || (strandType==-1);

            bool sjConcord;
            int32 nOverlap = alignBlocksOverlapExons(aG, T.trExN[tr1], T.exSE+2*T.trExI[tr1], trS[tr1], sjConcord);
            if ( nOverlap>=0 ) {

                int exl=0;
                for (uint64 iex=0; iex<aG.nExons;iex++)
                    exl += aG.exons[iex][EX_L];

                vGeneInfo1.push_back({T.trGene[tr1], iag, {
                                                            str1 && nOverlap==exl && sjConcord,
                                                            !str1 && nOverlap==exl && sjConcord,
                                                            str1 && nOverlap>exl/2, 
                                                            !str1 && nOverlap>exl/2,
                                                            str1,
                                                            !str1
                                                        } 
                                     });

            };

        } while (trEmax[tr1]>=aGend && tr1>0);
    };
    return vGeneInfo1;
};

void pruneByOverlapPriority(const vector<GeneInfo1> &vGeneInfo1, uint64 nA, ReadAnnotFeature &annFeat)
{

    OverlapTypes otFinal={};
    for ( auto &v1: vGeneInfo1 ) {
        for ( uint32 it=0; it<otFinal.size(); it++ ) {
            if ( v1.ot[it] ) {
                otFinal[it] = true;
                break;
            };
       };
    };

    if (otFinal[0]) {
        annFeat.ovType = ReadAnnotFeature::overlapTypes::exonic;
    } else if (otFinal[1]) {
        annFeat.ovType = ReadAnnotFeature::overlapTypes::exonicAS;
    } else if (otFinal[2]) {
        annFeat.ovType = ReadAnnotFeature::overlapTypes::exonic50p;
    } else if (otFinal[3]) {
        annFeat.ovType = ReadAnnotFeature::overlapTypes::exonic50pAS;
    } else if (otFinal[4]) {
        annFeat.ovType = ReadAnnotFeature::overlapTypes::intronic;
    } else if (otFinal[5]) {
        annFeat.ovType = ReadAnnotFeature::overlapTypes::intronicAS;
    } else {
        annFeat.ovType = ReadAnnotFeature::overlapTypes::intergenic;
    };

    annFeat.fAlign.resize(nA);
    for ( uint32 it=0; it<otFinal.size(); it++ ) {
        if ( otFinal[it] ) {
            if (otAS[it])
                return;
            for ( auto &v1: vGeneInfo1 ) {
                if ( v1.ot[it] ) {
                    annFeat.fSet.insert(v1.g);
                    annFeat.fAlign[v1.ia].insert(v1.g);
                };
            };
            break;
        };
    };      
};

}

void Transcriptome::alignExonOverlap(uint64 nA, Transcript **aAll, int32 strandType, ReadAnnotFeature &annFeat)
{
    const vector<GeneInfo1> vGeneInfo1=geneOverlaps(*this, nA, aAll, strandType);

    pruneByOverlapPriority(vGeneInfo1, nA, annFeat);
};

int32 alignBlocksOverlapExons(Transcript &aG, uint16 exN1, uint32 *exSE1, uint64 trStart1, bool &sjConcord)
{

    uint32 i1=0, i2=0;
    int32 nOverlap = 0;
    sjConcord = true;
    uint64 trEnd1 = trStart1 + exSE1[2*exN1-1] + 1;

    while (i1<aG.nExons && i2<exN1) {
        uint64 rs1 = aG.exons[i1][EX_G];
        uint64 re1 = aG.exons[i1][EX_G]+aG.exons[i1][EX_L];

        uint64 rs2 = trStart1 + exSE1[2*i2];
        uint64 re2 = trStart1 + exSE1[2*i2+1] + 1;

        if (rs1 < trStart1 || re1 > trEnd1)
            return -1;

        if (rs1>=re2) {
            i2++;
            if (i1>0 && aG.canonSJ[i1-1]>=0)
                sjConcord = false;
        } else if (rs2>=re1) {
            i1++;
            sjConcord = false;
        } else {
            nOverlap += min(re1,re2) - max(rs1,rs2);

            if (i1>0 && rs1!=rs2 && aG.canonSJ[i1-1]>=0 )
                sjConcord = false;
            
            if (i1<aG.nExons-1 && re1!=re2 && aG.canonSJ[i1]>=0 )
                sjConcord = false;                

            if (re1>=re2) 
                i2++;
            if (re2>=re1) 
                i1++;
        };
    };
    return nOverlap;
};