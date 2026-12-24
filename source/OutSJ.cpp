#include "OutSJ.h"
#include "ErrorWarning.h"
using namespace std;
OutSJ::OutSJ (uint64 nSJmax, Parameters &Pin, Genome &genomeIn) : oneSJ(genomeIn), P(Pin)  {

    Nstore = nSJmax;
    dataVec.resize(oneSJ.dataSize*Nstore);
    data = dataVec.data();
    memset(data,0,oneSJ.dataSize*Nstore);
    N=0;
};


int compareSJ(const void* i1, const void* i2) {
    uint64 s1=loadUnaligned<uint64>(i1);
    uint64 s2=loadUnaligned<uint64>(i2);

    if (s1>s2) {
        return 1;
    } else if (s1<s2) {
        return -1;
    } else {
        uint32 g1=loadUnaligned<uint32>((const char*)i1 + sizeof(uint64));
        uint32 g2=loadUnaligned<uint32>((const char*)i2 + sizeof(uint64));
        if (g1>g2) {
            return 1;
        } else if (g1<g2) {
            return -1;
        } else {
            return 0;
        };
    };
};

void OutSJ::collapseSJ() {
    if (N==0) return;
    qsort((void*) data, N, oneSJ.dataSize, compareSJ);
    uint64 isj1=0;
    char* isj1P=data;
    for (uint64 isj=1;isj<N;isj++) {
        char* isjP=data+isj*oneSJ.dataSize;
        if ( compareSJ( (void*) isjP, (void*) isj1P ) == 0 ) {
            oneSJ.collapseOneSJ(isj1P, isjP, P);
        } else {
            isj1++;
            isj1P=data+isj1*oneSJ.dataSize;
            if (isj!=isj1)
            {
                memcpy(isj1P,isjP,oneSJ.dataSize);
            };
        };
    };
    N=isj1+1;
};

void OutSJ::dataSizeIncrease() {
    Nstore *= 2;
    dataVec.resize(oneSJ.dataSize*Nstore);
    data = dataVec.data();
};

Junction::Junction(Genome &genOut) : genOut(genOut) {
};

void Junction::junctionPointer(char* sjPoint, uint64 isj) {
    char* d1=sjPoint+isj*dataSize;
    start=(uint64*) (d1+startP);
    gap=(uint32*) (d1+gapP);
    strand=d1+strandP;
    motif=d1+motifP;
    annot=d1+annotP;
    countUnique=(uint32*) (d1+countUniqueP);
    countMultiple=(uint32*) (d1+countMultipleP);
    overhangLeft=(uint16*) (d1+overhangLeftP);
    overhangRight=(uint16*) (d1+overhangRightP);
};

void Junction::outputStream(ostream &outStream) {
    uint64 sjChr=genOut.chrBin[*start >> genOut.pGe.gChrBinNbits];
    outStream << genOut.chrName.at(sjChr) <<"\t"<< *start + 1 - genOut.chrStart[sjChr] <<"\t"<<*start + *gap - genOut.chrStart[sjChr] \
            <<"\t"<< int(*strand) <<"\t"<< int(*motif) <<"\t"<< int (*annot) <<"\t"<< *countUnique <<"\t"<< *countMultiple \
            <<"\t"<< *overhangLeft << endl;
};

void Junction::collapseOneSJ(char* isj1P, char* isjP, Parameters& P) {
    storeUnaligned(isj1P+countUniqueP, loadUnaligned<uint32>(isj1P+countUniqueP)+loadUnaligned<uint32>(isjP+countUniqueP));
    storeUnaligned(isj1P+countMultipleP, loadUnaligned<uint32>(isj1P+countMultipleP)+loadUnaligned<uint32>(isjP+countMultipleP));

    if (loadUnaligned<uint16>(isj1P+overhangLeftP) < loadUnaligned<uint16>(isjP+overhangLeftP) ) {
        storeUnaligned(isj1P+overhangLeftP, loadUnaligned<uint16>(isjP+overhangLeftP));
    };
    if (loadUnaligned<uint16>(isj1P+overhangRightP) < loadUnaligned<uint16>(isjP+overhangRightP) ) {
        storeUnaligned(isj1P+overhangRightP, loadUnaligned<uint16>(isjP+overhangRightP));
    };

    if (*(isj1P+motifP) != *(isjP+motifP) ) {
            uint64 s1=loadUnaligned<uint64>(isj1P+startP);
            uint64 c1=genOut.chrBin[ s1 >> genOut.pGe.gChrBinNbits];

            stringstream errOut;
            errOut <<"EXITING because of BUG: different motifs for the same junction while collapsing junctions\n" \
                   << genOut.chrName[c1] <<" "<< s1-genOut.chrStart[c1]+1 <<" "<<s1-genOut.chrStart[c1]+1 + loadUnaligned<uint32>(isj1P+gapP) <<" "<<int(*(char*)(isj1P+motifP)) <<" "<<int(*(char*)(isjP+motifP)) \
                   <<" "<<int(*(char*)(isj1P+annotP)) <<" "<<int(*(char*)(isjP+annotP))<<"\n";
            exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_BUG, P);

    };
    if (*(isj1P+annotP) < *(isjP+annotP) ) {
            // The same junction can be found both de novo (annot=0) and through the annotation
            // (annot=1): the annotated status wins.
            *(isj1P+annotP) = *(isjP+annotP);
    };
};
