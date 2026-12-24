#include "Transcriptome.h"
#include "serviceFuns.cpp"
using namespace std;
void Transcriptome::geneCountsAddAlign(uint64 nA, Transcript **aAll, vector<int32> &gene1) {

    gene1.assign(quants->geneCounts.nType,-1);

     if (nA>1) {
         quants->geneCounts.cMulti++;
     } else {
         Transcript& a=*aAll[0];

         int64 e1=-1;

         for (int ib=a.nExons-1; ib>=0; ib--) {

             uint64 g1=a.exons[ib][EX_G]+a.exons[ib][EX_L]-1;

                 e1=binarySearch1a<uint64>(g1, exG.s, (int32) exG.nEx);

             while (e1>=0 && exG.eMax[e1]>=a.exons[ib][EX_G]) {
                 if (exG.e[e1]>=a.exons[ib][EX_G]) {
                     uint64 str1=(uint64)exG.str[e1]-1;
                     for (int itype=0; itype<quants->geneCounts.nType; itype++) {
                         if ( itype==1 && a.Str!=str1 && str1<2) continue;
                         if ( itype==2 && a.Str==str1 && str1<2) continue;

                         if (gene1.at(itype)==-1) {
                             gene1[itype]=exG.g[e1];
                         } else if (gene1.at(itype)==-2) {
                             continue;
                         } else if (gene1.at(itype)!=(int32)exG.g[e1]) {
                             gene1[itype]=-2;
                         };
                     };
                 };
                 --e1;
             };
         };

        for (int itype=0; itype<quants->geneCounts.nType; itype++) {
            if (gene1.at(itype)==-1) {
                quants->geneCounts.cNone[itype]++;
            } else if (gene1.at(itype)==-2) {
                quants->geneCounts.cAmbig[itype]++;
            } else {
                quants->geneCounts.gCount[itype][gene1.at(itype)]++;
            };
         };
     };
};


