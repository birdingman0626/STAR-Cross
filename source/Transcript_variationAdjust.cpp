#include "Transcript.h"
#include "serviceFuns.cpp"
using namespace std;
int Transcript::variationAdjust(const Genome &mapGen, char *R)
{
    Variation &Var=*mapGen.Var;

    if (!Var.yes)
    {
        return 0;
    };

    int dScore=0;
    [[maybe_unused]] uint64 nMM1=0;

    for (uint64 ie=0; ie<nExons; ie++)
    {
        int32 isnp=binarySearch1b <uint64> (exons[ie][EX_G], Var.snp.loci, Var.snp.N);
        if (isnp>=0)
        {
            while ((uint64)isnp<Var.snp.N && exons[ie][EX_G]+exons[ie][EX_L]>Var.snp.loci[isnp])
            {
                varInd.push_back(isnp);
                varGenCoord.push_back(Var.snp.loci[isnp]-mapGen.chrStart[Chr]);

                varReadCoord.push_back(exons[ie][EX_R]+Var.snp.loci[isnp]-exons[ie][EX_G]);
                char ntR=R[varReadCoord.back()];

                uint8 igt;
                if (ntR>3) {
                    igt=4;
                } else {
                    for (igt=1; igt<3; igt++) {
                        if (Var.snp.nt[isnp][igt]==ntR) {
                            break;
                        };
                    };
                };

                varAllele.push_back(igt);

                if (igt<3 && ntR != Var.snp.nt[isnp][0])
                {
                    ++nMM1;
                };

                ++isnp;
            };
        };
    };

    #define VAR_noScoreCorrection
    #ifndef VAR_noScoreCorrection
    if (nMM1>0)
    {
        uint64 nMMold=nMM;
        alignScore(Read1, G, P);
        nMM-=nMM1;
        nMatch+=nMM1;
        dScore=2*(nMMold-nMM);
    };
    #else
    #endif

    return dScore;
};
