#include "Transcript.h"
#include "SequenceFuns.h"
using namespace std;
string Transcript::generateCigarP()
{

    string CIGAR;
    stringstream samStreamCIGAR;

    uint64 leftMate=0;
    if (readNmates>1) leftMate=Str;

    uint64 trimL=exons[0][EX_R] - (exons[0][EX_R]<readLengthOriginal[leftMate] ? 0 : readLengthOriginal[leftMate]+1);
    if (trimL>0) {
        samStreamCIGAR << trimL << "S";
    };

    for (uint64 ii=0;ii<nExons;ii++) {
        if (ii>0) {
            uint64 gapG=exons[ii][EX_G]-(exons[ii-1][EX_G]+exons[ii-1][EX_L]);

            if (exons[ii][EX_G] >= (exons[ii-1][EX_G]+exons[ii-1][EX_L]) ) {
                if (canonSJ[ii-1]==-3) {
                    uint64 s1=readLengthOriginal[leftMate]-(exons[ii-1][EX_R]+exons[ii-1][EX_L]);
                    uint64 s2=exons[ii][EX_R]-(readLengthOriginal[leftMate]+1);
                    if (s1>0){
                        samStreamCIGAR << s1 << "S";
                    };
                    samStreamCIGAR << gapG << "p";
                    if (s2>0){
                        samStreamCIGAR << s2 << "S";
                    };

                } else {
                    uint64 gapR=exons[ii][EX_R]-exons[ii-1][EX_R]-exons[ii-1][EX_L];
                    if (gapR>0){
                        samStreamCIGAR << gapR << "I";
                    };
                    if (canonSJ[ii-1]>=0 || sjAnnot[ii-1]==1) {
                        samStreamCIGAR << gapG << "N";
                    } else if (gapG>0) {
                        samStreamCIGAR << gapG << "D";
                    };
                };
            } else {
                samStreamCIGAR << "-" << (exons[ii-1][EX_G]+exons[ii-1][EX_L]) - exons[ii][EX_G] << "p";
            };
        };
        samStreamCIGAR << exons[ii][EX_L] << "M";
    };


    trimL=(exons[nExons-1][EX_R]<readLengthOriginal[leftMate] ? readLengthOriginal[leftMate] : readLengthPairOriginal) - exons[nExons-1][EX_R]-exons[nExons-1][EX_L];
    if ( trimL > 0 ) {
        samStreamCIGAR << trimL << "S";
    };
    CIGAR=samStreamCIGAR.str();

    return CIGAR;
};
