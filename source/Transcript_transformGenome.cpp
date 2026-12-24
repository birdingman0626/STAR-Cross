#include "Transcript.h"
#include "binarySearch2.h"
using namespace std;
namespace {
uint32 convertBlocks(const Transcript &T, Genome &genOut, Transcript &A)
{
    const auto &exons=T.exons;
    const uint64 nExons=T.nExons;
    uint32 nB=0;
    auto &coBl=genOut.genomeOut.convBlocks;
    
    for (uint32 iA=0; iA<nExons; iA++) {
        
        uint64 r1=exons[iA][EX_R];
        uint64 len=exons[iA][EX_L];        
        uint64 g1=exons[iA][EX_G];
        uint64 g2=g1+len-1;
        
        
        array<uint64,3> g1array =  {g1,0,0};
        auto cBit=coBl.begin();
        cBit = std::upper_bound(cBit, coBl.end(), g1array,
                               [](const array<uint64,3> &t1, const array<uint64,3> &t2)
                               {
                                  return t1[0] < t2[0];
                               });
        
        --cBit;

               
        uint64 b1=(*cBit)[0];
        uint64 b2=(*cBit)[0]+(*cBit)[1]-1;
        uint64 b1o=(*cBit)[2];
        
        if (g1 <= b2) {
            A.exons[nB][EX_iFrag]=exons[iA][EX_iFrag];
            A.exons[nB][EX_R] = r1;
            A.exons[nB][EX_G] = b1o + g1 - b1;
            
            if (g2<=b2) {
                A.exons[nB][EX_L]=len;
            } else {
                A.exons[nB][EX_L]=b2-g1+1;
            };
            ++nB;
        };
        
        ++cBit;
        while (g2 >= (*cBit)[0]) {
            A.exons[nB][EX_iFrag]=exons[iA][EX_iFrag];            
            A.exons[nB][EX_G]=(*cBit)[2];
            A.exons[nB][EX_R]=r1+(*cBit)[0]-g1;
            
            if (g2 < (*cBit)[0]+(*cBit)[1]) {
                A.exons[nB][EX_L]=g2-(*cBit)[0]+1;
            } else {
                A.exons[nB][EX_L]=(*cBit)[1];
            };
            ++nB;
            ++cBit;
        };
        --cBit;
    };
    return nB;
};

uint32 mergeExonsWithoutGaps(Transcript &A, uint32 nB)
{
    uint32 nB1 = 1;
    for ( uint32 ib=1; ib<nB; ib++) {
        
        if (nB1!=ib) {
            for (uint32 ii=0; ii<EX_SIZE; ii++)
                A.exons[nB1][ii] = A.exons[ib][ii];
        };
        
        if (A.exons[nB1][EX_iFrag]!=A.exons[nB1-1][EX_iFrag]) {
            ++nB1;
            continue;
        };

        uint64 gapR = A.exons[nB1][EX_R] - A.exons[nB1-1][EX_R] - A.exons[nB1-1][EX_L];
        uint64 gapG = A.exons[nB1][EX_G] - A.exons[nB1-1][EX_G] - A.exons[nB1-1][EX_L]; 
        
        if ( gapR == gapG) {
            A.exons[nB1-1][EX_L] += A.exons[nB1][EX_L] + gapR;

        } else {
            uint64 minGap = min(gapR, gapG);
            if (minGap>0) {
                A.exons[nB1][EX_L] += minGap;
                A.exons[nB1][EX_G] -= minGap;
                A.exons[nB1][EX_R] -= minGap;
            };
            ++nB1;
        };
    };
    nB = nB1;
    return nB;
};

bool recalculateJunctions(Genome &genOut, Transcript &A)
{
    for (uint64 ia=0; ia<A.nExons-1; ia++) {
        A.sjAnnot[ia]=0;
        
        if (A.exons[ia+1][EX_iFrag]!=A.exons[ia][EX_iFrag]) {
            A.canonSJ[ia]=-3;
            continue;
        };
        
        uint64 jS=A.exons[ia][EX_G]+A.exons[ia][EX_L];
        uint64 jE=A.exons[ia+1][EX_G]-1;
        int sjdbInd=binarySearch2(jS, jE, genOut.sjdbStart, genOut.sjdbEnd, genOut.sjdbN);
        if (sjdbInd>=0) {
            A.sjAnnot[ia] = 1;
            A.canonSJ[ia] = genOut.sjdbMotif[sjdbInd];
            if (genOut.sjdbMotif[sjdbInd]==0) {
                if (A.exons[ia][EX_L] <= genOut.sjdbShiftLeft[sjdbInd]) {
                    return false;
                };
                A.exons[ia][EX_L] -= genOut.sjdbShiftLeft[sjdbInd];
                A.exons[ia+1][EX_G] -= genOut.sjdbShiftLeft[sjdbInd];
            };

        } else {
            uint64 gapG=jE-jS+1;
            uint64 gapR=A.exons[ia+1][EX_R]-A.exons[ia][EX_R]-A.exons[ia][EX_L];
            if (gapR>0) {
                A.canonSJ[ia]=-2;
                
            } else if (gapG>=genOut.P.align.intronMin) {
                A.canonSJ[ia]=0;
                if        ( genOut.G[jS]==2 && genOut.G[jS+1]==3 && genOut.G[jE-1]==0 && genOut.G[jE]==2) {
                    A.canonSJ[ia]=1;
                } else if ( genOut.G[jS]==1 && genOut.G[jS+1]==3 && genOut.G[jE-1]==0 && genOut.G[jE]==1) {
                    A.canonSJ[ia]=2;
                } else if ( genOut.G[jS]==2 && genOut.G[jS+1]==1 && genOut.G[jE-1]==0 && genOut.G[jE]==2) {
                    A.canonSJ[ia]=3;
                } else if ( genOut.G[jS]==1 && genOut.G[jS+1]==3 && genOut.G[jE-1]==2 && genOut.G[jE]==1) {
                    A.canonSJ[ia]=4;
                } else if ( genOut.G[jS]==0 && genOut.G[jS+1]==3 && genOut.G[jE-1]==0 && genOut.G[jE]==1) {
                    A.canonSJ[ia]=5;
                } else if ( genOut.G[jS]==2 && genOut.G[jS+1]==3 && genOut.G[jE-1]==0 && genOut.G[jE]==3) {
                    A.canonSJ[ia]=6;
                };                
                
            } else {
                A.canonSJ[ia]=-1;
            };
        };
    };
    return true;
};
}

bool Transcript::transformGenome(Genome &genOut, Transcript & A)
{
    uint32 nB=convertBlocks(*this, genOut, A);

    if (nB==0)
        return false;

    nB=mergeExonsWithoutGaps(A, nB);

    
    A.nExons=nB;   
    A.Str = Str;        
    A.Chr = genOut.chrBin[A.exons[0][EX_G] >> genOut.pGe.gChrBinNbits];
    
    if (!recalculateJunctions(genOut, A))
        return false;
    
    return true;
};

