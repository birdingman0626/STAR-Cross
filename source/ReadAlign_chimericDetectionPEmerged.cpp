#include "ReadAlign.h"
#include "BAMfunctions.h"
using namespace std;

void ReadAlign::chimericDetectionPEmerged(ReadAlign &seRA) {

    chimRecord=false;
    if (P.pCh.segmentMin==0) {
        return;
    };

    if (P.pCh.multimapNmax==0) {

        seRA.multMapSelect();
        seRA.mappedFilter();

        chimRecord=seRA.chimericDetectionOld();
        if (!chimRecord) {
            return;
        };

        peOverlapChimericSEtoPE(&seRA.chimOld.tr[0], &seRA.chimOld.tr[1], &chimOld.tr[0], &chimOld.tr[1]);
        chimericDetectionOldOutput();

    } else if (trBest->maxScore <= (int) (readLength[0]+readLength[1]) - (int) P.pCh.nonchimScoreDropMin) {

        chimRecord=seRA.chimDet->chimericDetectionMult(seRA.nW, seRA.readLength, seRA.trBest->maxScore, this);
    };

    if ( chimRecord ) {
        statsRA.chimericAll++;
    };

    return;
};
