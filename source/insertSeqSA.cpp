#include "insertSeqSA.h"
#include "ErrorWarning.h"
#include "SuffixArrayFuns.h"
#include "SequenceFuns.h"
#include "serviceFuns.cpp"
#include "streamFuns.h"
#include "binarySearch2.h"
#include "funCompareUintAndSuffixes.h"
#include <cmath>
#include <memory>
#include "genomeSAindex.h"
#include "uninitArray.h"
using namespace std;

namespace {

constexpr uint64 GENOME_endFillL=16;

void shiftExistingIndices(PackedArray &SA, uint64 nG, uint64 nG1, uint64 nG2, uint64 N2bit)
{
    const uint64 strandMask=~N2bit;
    for (uint64 isa=0;isa<SA.length; isa++)
    {
        uint64 ind1=SA[isa];
        if ( (ind1 & N2bit)>0 )
        {
            if ( (ind1 & strandMask)>=nG2 )
            {
                ind1+=nG1;
                SA.writePacked(isa,ind1);
            };
        } else
        {
            if ( ind1>=nG )
            {
                ind1+=nG1;
                SA.writePacked(isa,ind1);
            };
        };
    };
};

uint64 findInsertionPoints(PackedArray &SA, char *seq1[2], uint64 *indArray, uint64 nG, uint64 nG1, Parameters &P, Genome &mapGen)
{
    #pragma omp parallel num_threads(P.runThreadN)
    #pragma omp for schedule (dynamic,1000)
    for (int64 ii=0; ii<(int64)(2*nG1); ii++) {

        if (seq1[0][ii]>3)
        {
            indArray[ii*2]=(uint64) -1;
        } else
        {
            indArray[ii*2] =  suffixArraySearch1(mapGen, seq1, ii, 10000, nG, ((uint64)ii<nG1 ? true:false), 0, SA.length-1, 0) ;
            indArray[ii*2+1] = ii;
        };
    };

    uint64 nInd=0;
    for (uint64 ii=0; ii<2*nG1; ii++) {
        if (indArray[ii*2]!= (uint64) -1) {
            indArray[nInd*2]=indArray[ii*2];
            indArray[nInd*2+1]=indArray[ii*2+1];
            ++nInd;
        };
    };
    return nInd;
};

void sortInsertions(uint64 *indArray, uint64 nInd, char *seq, uint64 nG1, Genome &mapGen)
{
    if (mapGen.pGe.gSuffixLengthMax==static_cast<uint64>(-1)) {
        // The default means unlimited suffix length, not a memcmp byte count.
        // The existing numeric comparator stops at the chromosome separator.
        sortUintAndSuffixes(indArray,nInd,CompareUintAndSuffixes{seq});
    } else {
        const uint64_t suffixLengthMax=mapGen.pGe.gSuffixLengthMax/sizeof(uint64_t);
        sortUintAndSuffixes(indArray,nInd,CompareUintAndSuffixesMemcmp{seq,suffixLengthMax,2*nG1+GENOME_endFillL});
    }
};

void mergeInsertions(PackedArray &SA, PackedArray &SA1, const uint64 *indArray, uint64 nInd, uint64 nG, uint64 nG1, uint64 nG2, uint64 N2bit)
{
    auto packedNewIndex=[&](uint64 ind1) {
        return ind1<nG1 ? ind1+nG : (ind1-nG1+nG2) | N2bit;
    };
    uint64 isa1=0, isa2=0;
    for (uint64 isa=0;isa<SA.length;isa++) {
        while (isa==indArray[isa1*2]) {
            SA1.writePacked(isa2,packedNewIndex(indArray[isa1*2+1]));
            ++isa2; ++isa1;
        };
        SA1.writePacked(isa2,SA[isa]);
        ++isa2;
    };
    for (;isa1<nInd;isa1++)
    {
        SA1.writePacked(isa2,packedNewIndex(indArray[isa1*2+1]));
        ++isa2;
    };
};

}

uint64 insertSeqSA(PackedArray & SA, PackedArray & SA1, PackedArray & SAi, char * G, char * G1, uint64 nG, uint64 nG1, uint64 nG2, Parameters & P, Genome &mapGen)
{

    uint64 GstrandBit1 = (uint64) floor(log(nG+nG1)/log(2))+1;
    if (GstrandBit1<32) GstrandBit1=32;
    if ( GstrandBit1+1 > SA.wordLength)
    {
        ostringstream errOut;
        errOut << "EXITING because of FATAL ERROR: cannot insert sequence on the fly because of strand GstrandBit problem\n";
        errOut << "SOLUTION: please contact STAR author at https://groups.google.com/forum/#!forum/rna-star\n";
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_GENOME_FILES, P);
    };

    const uint64 N2bit= 1LLU << (SA.wordLength-1);
    shiftExistingIndices(SA, nG, nG1, nG2, N2bit);

    char* seq1[2];
    auto sequenceStorage=makeUninitArray<char>(4*nG1+3*GENOME_endFillL);
    char* seqq=sequenceStorage.get();

    seq1[0]=seqq+GENOME_endFillL;
    seq1[1]=seqq+2*GENOME_endFillL+2*nG1;

    memset(seqq,GENOME_spacingChar,GENOME_endFillL);
    memset(seqq+2*nG1+GENOME_endFillL,GENOME_spacingChar,GENOME_endFillL);
    memset(seqq+4*nG1+2*GENOME_endFillL,GENOME_spacingChar,GENOME_endFillL);

    memcpy(seq1[0], G1, nG1);
    for (uint64 ii=0; ii<nG1; ii++)
    {
        seq1[0][2*nG1-1-ii]=seq1[0][ii]<4 ? 3-seq1[0][ii] : seq1[0][ii];
    };
    complementSeqNumbers(seq1[0], seq1[1], 2*nG1);

    auto insertionStorage=makeUninitArray<uint64>(nG1*2*2+2);
    uint64* indArray=insertionStorage.get();
    const uint64 nInd=findInsertionPoints(SA, seq1, indArray, nG, nG1, P, mapGen);

    time_t rawtime;
    time ( &rawtime );
    P.inOut->logMain  << timeMonthDayTime(rawtime) << "   Finished SA search, number of new SA indices = "<<nInd<<endl;

    sortInsertions(indArray, nInd, seq1[0], nG1, mapGen);
    time ( &rawtime );
    P.inOut->logMain  << timeMonthDayTime(rawtime) << "   Finished qsort" <<endl;
    time ( &rawtime );
    P.inOut->logMain  << timeMonthDayTime(rawtime) << "   Finished sorting SA indices"<<endl;

    indArray[2*nInd]=(uint64) -999;
    indArray[2*nInd+1]=(uint64) -999;

    SA1.defineBits(SA.wordLength,SA.length+nInd);
    mergeInsertions(SA, SA1, indArray, nInd, nG, nG1, nG2, N2bit);

    time ( &rawtime );
    P.inOut->logMain  << timeMonthDayTime(rawtime) << "   Finished inserting SA indices" <<endl;

    SA.defineBits(mapGen.GstrandBit+1,SA.length+nInd);
    SA.pointArray(SA1.charArray);
    mapGen.nSA=SA.length;
    mapGen.nSAbyte=SA.lengthByte;

    SAi.deallocateArray();
    genomeSAindex(G,SA,P,SAi,mapGen);

    time ( &rawtime );
    P.inOut->logMain  << timeMonthDayTime(rawtime) << "   Finished SAi" <<endl;

    return nInd;
};
