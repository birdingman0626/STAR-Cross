#include "ReadAlign.h"
#include "SequenceFuns.h"
#include "Stats.h"
#include "serviceFuns.cpp"
using namespace std;
void ReadAlign::mapOneReadSpliceGraph() 
{
    #ifdef OFF_BEFORE_SEEDING
        #warning OFF_BEFORE_SEEDING
        nW=0;
        return;
    #endif

    if (Lread<P.alignFilter.matchMin) {
        mapMarker=MARKER_READ_TOO_SHORT;
        trBest->rLength=0;
        nW=0;
        return;
    };       
        
    resetN();

    trInit->reset();
    trInit->Chr=0;    trInit->Str=0; trInit->roStr=0;    trInit->cStart=0;     trInit->gLength=0;
    trInit->iRead=iRead;
    trInit->Lread=Lread;
    trInit->nExons=0;
    trInit->readLengthOriginal=readLengthOriginal;
    trInit->readLengthPairOriginal=readLengthPairOriginal;
    trInit->readLength=readLength;
    trInit->readNmates=readNmates;
    trInit->readName=readName;

    trBest=trInit;

    splGraph->findSuperTr(Read1[0], Read1[2], Lread, readName, mapGen);
    
    return;
};
