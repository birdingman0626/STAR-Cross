#include "ChimericAlign.h"
using namespace std;

namespace {
// drop the first toRemove exons of a, shifting the rest (and their junction data) to the front
void shiftExonsLeft(Transcript &a, uint64 toRemove) {
    uint64 remaining = a.nExons - toRemove;
    for (uint64 iex = 0; iex < remaining; iex++) {
        for (uint64 k = 0; k < EX_SIZE; k++)
            a.exons[iex][k] = a.exons[iex + toRemove][k];
        if (iex + 1 < remaining) {
            a.canonSJ[iex]       = a.canonSJ[iex + toRemove];
            a.sjAnnot[iex]       = a.sjAnnot[iex + toRemove];
            a.sjStr[iex]         = a.sjStr[iex + toRemove];
            a.shiftSJ[iex][0]    = a.shiftSJ[iex + toRemove][0];
            a.shiftSJ[iex][1]    = a.shiftSJ[iex + toRemove][1];
        }
    }
    a.nExons = remaining;
}
}

void ChimericAlign::chimericStitching(char *genSeq, char **Read1) {

    if (stitchingDone)
        return;

    stitchingDone=true;

    char *readSeq=Read1[0]; //only direct read sequence is used - reverse complemented if necessary in the algorithm

    al1=new Transcript(*al1);
    al2=new Transcript(*al2);

    Transcript &a1=*al1;
    Transcript &a2=*al2;//to use instead of pointers

    if (!P.pCh.legacyScoring) {
        trimToJunctionExons();
    }

    chimStr = max(seg1.str,seg2.str); //segment strands are either equal, or one is zero - select the non-zero strand

    chimRepeat1=0; chimRepeat2=0; chimJ1=0; chimJ2=0; chimMotif=0;

    if ( a1.exons[ex1][EX_iFrag] < a2.exons[ex2][EX_iFrag] ) {//mates bracket the chimeric junction
        setMateBracketedJunction();
    } else {//chimeric junctions is within one of the mates, check and shift chimeric junction if necessary
        if (!stitchJunctionWithinMate(genSeq, readSeq)) {
            chimScore=0;
            return;
        };
    };

    if (chimMotif>=0 && (a1.exons[ex1][EX_L]<P.pCh.junctionOverhangMin || a2.exons[ex2][EX_L]<P.pCh.junctionOverhangMin) ) {
        //filter out cases where linear junctions that are very close to chimeric junction
        chimScore=0;
        return;
    };

    //re-calculate chimScore for adjusted transcripts
    chimScore=a1.alignScore(Read1,genSeq,P) + a2.alignScore(Read1,genSeq,P) + (chimMotif==0 ? P.pCh.scoreJunctionNonGTAG : 0);
};

// Trim each transcript to the exons on the junction-relevant side only.
// Exons on the wrong side inflate the alignment score and prevent the
// stitching scan from finding the correct breakpoint.
void ChimericAlign::trimToJunctionExons() {
    Transcript &a1=*al1;
    Transcript &a2=*al2;

    // al1 spans lower read-order space: keep exons up to (Str=0) or from (Str=1) ex1
    if (a1.Str == 0) {
        a1.nExons = ex1 + 1;
    } else if (ex1 > 0) {
        shiftExonsLeft(a1, ex1);
        ex1 = 0;
    }
    // al2 spans higher read-order space: keep exons from (Str=0) or up to (Str=1) ex2
    if (a2.Str == 1) {
        a2.nExons = ex2 + 1;
    } else if (ex2 > 0) {
        shiftExonsLeft(a2, ex2);
        ex2 = 0;
    }
}

// mates bracket the chimeric junction: the junction is at the inner ends of the two mates
void ChimericAlign::setMateBracketedJunction() {
    Transcript &a1=*al1;
    Transcript &a2=*al2;

    chimMotif=-1;
    if (a1.Str==1) {//negative strand
        chimJ1=a1.exons[ex1][EX_G]-1;
    } else {
        chimJ1=a1.exons[ex1][EX_G]+a1.exons[ex1][EX_L];
    };
    if (a2.Str==0) {//positive strand
        chimJ2=a2.exons[ex2][EX_G]-1;
    } else {
        chimJ2=a2.exons[ex2][EX_G]+a2.exons[ex2][EX_L];
    };
}

// chimeric junction is within one of the mates: find the best junction position, shift the
// junction exons to it and measure the repeats around it. False if no chimera can be called.
bool ChimericAlign::stitchJunctionWithinMate(char *genSeq, char *readSeq) {
    Transcript &a1=*al1;
    Transcript &a2=*al2;

    uint64 roStart0 = a1.Str==0 ? a1.exons[ex1][EX_R] : a1.Lread - a1.exons[ex1][EX_R] - a1.exons[ex1][EX_L];
    // Legacy bug: used a1.Lread instead of a2.Lread for the a2 negative-strand case.
    uint64 roStart1 = a2.Str==0 ? a2.exons[ex2][EX_R] : (P.pCh.legacyScoring ? a1.Lread : a2.Lread) - a2.exons[ex2][EX_R] - a2.exons[ex2][EX_L];

    uint64 jRbest=0;
    if (!findBestJunctionPosition(genSeq, readSeq, roStart0, roStart1, jRbest))
        return false;

    shiftJunctionExons(roStart0, roStart1, jRbest);
    findJunctionRepeats(genSeq);
    return true;
}

// scan through the overlap of the junction exons to find a canonical junction, and check for mismatches
bool ChimericAlign::findBestJunctionPosition(char *genSeq, char *readSeq, uint64 roStart0, uint64 roStart1, uint64 &jRbest) {
    Transcript &a1=*al1;
    Transcript &a2=*al2;

    uint64 jR;
    int jScore=0,jMotif=0,jScoreBest=-999999,jScoreJ=0;
    uint64 jRmax = roStart1+a2.exons[ex2][EX_L];
    jRmax = jRmax>roStart0 ? jRmax-roStart0-1 : 0;
    if (jRmax == 0) { // no overlap between junction exons — cannot stitch; the shifted a2 exon length would wrap
        return false;
    };
    for (jR=0; jR<jRmax; jR++) {//scan through the exons to find a canonical junction, and check for mismatches

        if (jR==a1.readLength[0]) jR++; //skip the inter-mate base

        char bR=readSeq[roStart0+jR];

        char b0,b1;
        if (a1.Str==0) {
            b0=genSeq[a1.exons[ex1][EX_G]+jR];
        } else {
            b0=genSeq[a1.exons[ex1][EX_G]+a1.exons[ex1][EX_L]-1-jR];
            if (b0<4) b0=3-b0;
        };

        if (a2.Str==0) {
            b1=genSeq[a2.exons[ex2][EX_G]-roStart1+roStart0+jR];
        } else {
            b1=genSeq[a2.exons[ex2][EX_G]+a2.exons[ex2][EX_L]-1+roStart1-roStart0-jR];
            if (b1<4) b1=3-b1;
        };

        if ( ( P.pCh.filter.genomicN && (b0>3 || b1>3) ) || bR>3) {//chimera is not called if there are Ns in the genome or in the read
            return false;
        };

        char b01,b02,b11,b12;
        if (a1.Str==0) {
            b01=genSeq[a1.exons[ex1][EX_G]+jR+1];
            b02=genSeq[a1.exons[ex1][EX_G]+jR+2];
        } else {
            b01=genSeq[a1.exons[ex1][EX_G]+a1.exons[ex1][EX_L]-1-jR-1];
            if (b01<4) b01=3-b01;
            b02=genSeq[a1.exons[ex1][EX_G]+a1.exons[ex1][EX_L]-1-jR-2];
            if (b02<4) b02=3-b02;
        };
        if (a2.Str==0) {
            b11=genSeq[a2.exons[ex2][EX_G]-roStart1+roStart0+jR-1];
            b12=genSeq[a2.exons[ex2][EX_G]-roStart1+roStart0+jR];
        } else {
            b11=genSeq[a2.exons[ex2][EX_G]+a2.exons[ex2][EX_L]-1+roStart1-roStart0-jR+1];
            if (b11<4) b11=3-b11;
            b12=genSeq[a2.exons[ex2][EX_G]+a2.exons[ex2][EX_L]-1+roStart1-roStart0-jR];
            if (b12<4) b12=3-b12;
        };

        jMotif=0;
        if (b01==2 && b02==3 && b11==0 && b12==2) {//GTAG
            if (chimStr!=2) {
                jMotif=1;
            };
        } else if(b01==1 && b02==3 && b11==0 && b12==1) {//CTAC
            if (chimStr!=1) {
                jMotif=2;
            };
        };

        if (bR==b0 && bR!=b1) {
            jScore++;
        } else if (bR!=b0 && bR==b1) {
            jScore--;
        };

        jScoreJ =jMotif==0 ? jScore +  P.pCh.scoreJunctionNonGTAG : jScore ;

        if ( jScoreJ > jScoreBest || (jScoreJ == jScoreBest && jMotif>0) ) {
            chimMotif=jMotif;
            jRbest=jR;
            jScoreBest=jScoreJ;
        };
    };//jR cycle
    return true;
}

//shift junction in trChim
void ChimericAlign::shiftJunctionExons(uint64 roStart0, uint64 roStart1, uint64 jRbest) {
    Transcript &a1=*al1;
    Transcript &a2=*al2;

    if (a1.Str==1) {
        a1.exons[ex1][EX_R] +=a1.exons[ex1][EX_L]-jRbest-1;
        a1.exons[ex1][EX_G] +=a1.exons[ex1][EX_L]-jRbest-1;
        a1.exons[ex1][EX_L]=jRbest+1;
        chimJ1=a1.exons[ex1][EX_G]-1;
    } else {
        a1.exons[ex1][EX_L]=jRbest+1;
        chimJ1=a1.exons[ex1][EX_G]+a1.exons[ex1][EX_L];
    };

    if (a2.Str==0) {
        a2.exons[ex2][EX_R] +=roStart0+jRbest+1-roStart1;
        a2.exons[ex2][EX_G] +=roStart0+jRbest+1-roStart1;
        a2.exons[ex2][EX_L]=roStart1+a2.exons[ex2][EX_L]-roStart0-jRbest-1;
        chimJ2=a2.exons[ex2][EX_G]-1;
    } else {
        a2.exons[ex2][EX_L]=roStart1+a2.exons[ex2][EX_L]-roStart0-jRbest-1;
        chimJ2=a2.exons[ex2][EX_G]+a2.exons[ex2][EX_L];
    };
}

//find repeats
void ChimericAlign::findJunctionRepeats(char *genSeq) {
    Transcript &a1=*al1;
    Transcript &a2=*al2;

    uint64 jR;
    char b0,b1;
    for (jR=0;jR<100;jR++) {//forward check
        if (a1.Str==0) {
            b0=genSeq[chimJ1+jR];
        } else {
            b0=genSeq[chimJ1-jR];
            if (b0<4) b0=3-b0;
        };

        if (a2.Str==0) {
            b1=genSeq[chimJ2+1+jR];
        } else {
            b1=genSeq[chimJ2-1-jR];
            if (b1<4) b1=3-b1;
        };
        if (b0!=b1) break;
    };
    chimRepeat2=jR;
    for (jR=0;jR<100;jR++) {//reverse check
        if (a1.Str==0) {
            b0=genSeq[chimJ1-1-jR];
        } else {
            b0=genSeq[chimJ1+1+jR];
            if (b0<4) b0=3-b0;
        };

        if (a2.Str==0) {
            b1=genSeq[chimJ2-jR];
        } else {
            b1=genSeq[chimJ2+jR];
            if (b1<4) b1=3-b1;
        };
        if (b0!=b1) break;
    };
    chimRepeat1=jR;
}
