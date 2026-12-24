#include "Genome.h"
#include "genomeScanFastaFiles.h"
#include "insertSeqSA.h"
#include "TimeFunctions.h"
using namespace std;
void Genome::insertSequences()
{
if (pGe.gFastaFiles.at(0)!="-")
{
    time_t rawtime;
    time ( &rawtime );
    P.inOut->logMain  << timeMonthDayTime(rawtime) << " ..... inserting extra sequences into genome indexes" <<endl;
    uint64 sjdblen=nGenome-(chrStart.back()-genomeInsertL);
    memmove(G+chrStart.back(),G+chrStart.back()-genomeInsertL,sjdblen);
    memset(G+chrStart.back()-genomeInsertL, GENOME_spacingChar, genomeInsertL);

    genomeScanFastaFiles(P, G+chrStart.back()-genomeInsertL, true, *this);
    uint64 nGenomeOld=nGenome;
    nGenome=chrStart.back()+sjdblen;
    insertSeqSA(SA, SAinsert, SAi, G, G+chrStart.back()-genomeInsertL, nGenomeOld-sjdblen, genomeInsertL, sjdblen, P, *this);

};
};
