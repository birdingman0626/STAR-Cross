#include "ReadAlign.h"
#include "SequenceFuns.h"
using namespace std;
string ReadAlign::outputTranscriptCIGARp(Transcript const &trOut) {

    string CIGAR;
    samStreamCIGAR.str(std::string());

    uint64 leftMate=0;
    if (P.readFiles.in.size()>1) leftMate=trOut.Str;

    uint64 trimL=trOut.exons[0][EX_R] - (trOut.exons[0][EX_R]<readLengthOriginal[leftMate] ? 0 : readLengthOriginal[leftMate]+1);
    if (trimL>0) {
        samStreamCIGAR << trimL << "S";
    };

    for (uint64 ii=0;ii<trOut.nExons;ii++) {
        if (ii>0) {
            uint64 gapG=trOut.exons[ii][EX_G]-(trOut.exons[ii-1][EX_G]+trOut.exons[ii-1][EX_L]);

            if (trOut.exons[ii][EX_G] >= (trOut.exons[ii-1][EX_G]+trOut.exons[ii-1][EX_L]) ) {
                if (trOut.canonSJ[ii-1]==-3) {
                    uint64 s1=readLengthOriginal[leftMate]-(trOut.exons[ii-1][EX_R]+trOut.exons[ii-1][EX_L]);
                    uint64 s2=trOut.exons[ii][EX_R]-(readLengthOriginal[leftMate]+1);
                    if (s1>0){
                        samStreamCIGAR << s1 << "S";
                    };
                    samStreamCIGAR << gapG << "p";
                    if (s2>0){
                        samStreamCIGAR << s2 << "S";
                    };

                } else {
                    uint64 gapR=trOut.exons[ii][EX_R]-trOut.exons[ii-1][EX_R]-trOut.exons[ii-1][EX_L];
                    if (gapR>0){
                        samStreamCIGAR << gapR << "I";
                    };
                    if (trOut.canonSJ[ii-1]>=0 || trOut.sjAnnot[ii-1]==1) {
                        samStreamCIGAR << gapG << "N";
                    } else if (gapG>0) {
                        samStreamCIGAR << gapG << "D";
                    };
                };
            } else {
                samStreamCIGAR << "-" << (trOut.exons[ii-1][EX_G]+trOut.exons[ii-1][EX_L]) - trOut.exons[ii][EX_G] << "p";
            };
        };
        samStreamCIGAR << trOut.exons[ii][EX_L] << "M";
    };


    trimL=(trOut.exons[trOut.nExons-1][EX_R]<readLengthOriginal[leftMate] ? readLengthOriginal[leftMate] : readLengthPairOriginal) - trOut.exons[trOut.nExons-1][EX_R]-trOut.exons[trOut.nExons-1][EX_L];
    if ( trimL > 0 ) {
        samStreamCIGAR << trimL << "S";
    };
    CIGAR=samStreamCIGAR.str();

    return CIGAR;

};
