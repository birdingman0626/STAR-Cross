#include "blocksOverlap.h"
using namespace std;
uint64 blocksOverlap(Transcript &t1, Transcript &t2) {

    uint64 i1=0, i2=0, nOverlap=0;
    while (i1<t1.nExons && i2<t2.nExons) {
        uint64 rs1=t1.exons[i1][EX_R];
        uint64 rs2=t2.exons[i2][EX_R];
        uint64 re1=t1.exons[i1][EX_R]+t1.exons[i1][EX_L];
        uint64 re2=t2.exons[i2][EX_R]+t2.exons[i2][EX_L];
        uint64 gs1=t1.exons[i1][EX_G];
        uint64 gs2=t2.exons[i2][EX_G];

        if (rs1>=re2) {
            i2++;
        } else if (rs2>=re1) {
            i1++;
        } else if (gs1-rs1 != gs2-rs2) {
            if (re1>=re2) i2++;
            if (re2>=re1) i1++;
        } else {
            nOverlap += min(re1,re2) - max(rs1,rs2);
            if (re1>=re2) i2++;
            if (re2>=re1) i1++;
        };
    };

    return nOverlap;
};

