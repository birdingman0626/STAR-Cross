#include "IncludeDefine.h"
#include "Parameters.h"
#include "Transcript.h"
#include "extendAlign.h"
using namespace std;
bool extendAlign( char* R, char* G, uint64 rStart, uint64 gStart, int dR, int dG, uint64 L, uint64 Lprev, uint64 nMMprev, uint64 nMMmax, double pMMmax, bool extendToEnd, Transcript* trA ) {

int iS,iG;

int Score=0, nMatch=0, nMM=0;
trA->maxScore=0;

// Callers pass start-1 for leftward extension, which wraps to (uint64)-1 at 0:
// offset the pointers by the signed value (same address, defined behavior).
R=R+(int64) rStart;
G=G+(int64) gStart;

if (extendToEnd) {

    int iExt;
    for (iExt=0;iExt<(int) L;iExt++) {
        iS=dR*iExt;
        iG=dG*iExt;

        if ((gStart+iG)==(uint64)(-1) || G[iG]==5) {
            trA->extendL=0;
            trA->maxScore=-999999999;
            trA->nMatch=0;
            trA->nMM=nMMmax+1;
            return true;
        };
        if (R[iS]==MARK_FRAG_SPACER_BASE) break;

        if (R[iS]>3 || G[iG]>3) continue;

        if (G[iG]==R[iS]) {
            nMatch++;
            Score += scoreMatch;
        } else {
            nMM++;
            Score -= scoreMatch;
        };
    };

    if (iExt>0) {
        trA->extendL=iExt;
        trA->maxScore=Score;
        trA->nMatch=nMatch;
        trA->nMM=nMM;
        return true;
    } else {
        return false;
    };

};


for (int i=0;i<(int) L;i++) {
    iS=dR*i;
    iG=dG*i;

    if ((gStart+iG)==(uint64)(-1) || G[iG]==5 || R[iS]==MARK_FRAG_SPACER_BASE) break;
    if (R[iS]>3 || G[iG]>3) continue;

    if (G[iG]==R[iS]) {
        nMatch++;
        Score += scoreMatch;
        if (Score>trA->maxScore) {
            if (nMM+nMMprev <= min(pMMmax*double(Lprev+i+1), double(nMMmax)) ) {//check nMM, if too many mismatches - do not record this maximum. Do not break - there might be still hope to make a long extension
                trA->extendL=i+1;
                trA->maxScore=Score;
                trA->nMatch=nMatch;
                trA->nMM=nMM;
            };
        };
    } else {
        if (nMM+nMMprev >= min(pMMmax*double(Lprev+L), double(nMMmax)) ) {
            break;
        };

        nMM++;
        Score -= scoreMatch;
    };
};

bool extDone =  trA->extendL > 0;

return extDone;

};

