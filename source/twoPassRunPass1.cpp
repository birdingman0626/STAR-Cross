#include "twoPassRunPass1.h"
#include "mapThreadsSpawn.h"
#include "ReadAlignChunk.h"
#include "Stats.h"
#include "GlobalVariables.h"
#include "outputSJ.h"
#include "sjdbInsertJunctions.h"
using namespace std;
void twoPassRunPass1(Parameters &P, Genome &genomeMain, Transcriptome *transcriptomeMain, SjdbClass &sjdbLoci)
{
    if (!P.twoPass.yes)
        return;

    Genome genomeMain1(genomeMain, Genome::Snapshot::Borrowed);

    Parameters P1=P;
    P1.outSAMtype[0]="None";
    P1.outSAMbool=false;
    P1.outBAMunsorted=false;
    P1.outBAMcoord=false;

    P1.pCh.segmentMin=0;

    P1.quant.yes=false;
    P1.quant.trSAM.yes=false;
    P1.quant.trSAM.bamYes=false;
    P1.quant.geneFull.yes=false;
    P1.quant.geCount.yes=false;
    P1.quant.gene.yes=false;

    P1.outSAMunmapped.within=false;

    P1.outFilterBySJoutStage=0;

    P1.outReadsUnmapped="None";

    P1.outFileNamePrefix=P.twoPass.dir;

    P1.readMapNumber=min(P.twoPass.pass1readsN, P.readMapNumber);

    P1.wasp.outputMode="None";
    P1.wasp.yes = false;
    P1.wasp.SAMtag = false;
    
    P1.pSolo.type=P1.pSolo.SoloTypes::None;
    P1.pSolo.yes = false;
    
    g_statsAll.resetN();
    time(&g_statsAll.timeStartMap);
    P.inOut->logProgress << timeMonthDayTime(g_statsAll.timeStartMap) <<"\tStarted 1st pass mapping\n" <<flush;
    *P.inOut->logStdOut << timeMonthDayTime(g_statsAll.timeStartMap) << " ..... started 1st pass mapping\n" <<flush;

    P1.pGe.transform.outYes = false;
    P1.pGe.transform.outQuant = false;
    P1.pGe.transform.outSAM = false;
    P1.pGe.transform.outSJ = false;
    
    auto convYes = genomeMain.genomeOut.convYes;
    auto gOut = genomeMain.genomeOut.g;

    genomeMain.genomeOut.convYes = false;
    genomeMain.genomeOut.g = &genomeMain;

    vector<ReadAlignChunk*> RAchunk1(P.runThreadN);
    vector<std::unique_ptr<ReadAlignChunk>> chunkOwners(P.runThreadN);
    for (int ii=0;ii<P1.runThreadN;ii++) {
        chunkOwners[ii].reset(new ReadAlignChunk(P1, genomeMain, transcriptomeMain, ii));
        RAchunk1[ii]=chunkOwners[ii].get();
    };
    mapThreadsSpawn(P1, RAchunk1.data());
    P.closeReadsFiles(); // reject failed input before pass1 completion or pass2 growth
    outputSJ(RAchunk1.data(),P1);
    chunkOwners.clear(); // release pass1 arenas before pass2 index growth

    genomeMain.genomeOut.convYes = convYes;
    genomeMain.genomeOut.g = gOut;

    time_t rawtime; time (&rawtime);
    P.inOut->logProgress << timeMonthDayTime(rawtime) <<"\tFinished 1st pass mapping\n";
    *P.inOut->logStdOut << timeMonthDayTime(rawtime) << " ..... finished 1st pass mapping\n" <<flush;
    ofstream logFinal1 ( (P.twoPass.dir + "/Log.final.out").c_str());
    g_statsAll.reportFinal(logFinal1);

    P.twoPass.pass2=true;
    P.twoPass.pass1sjFile=P.twoPass.dir+"/SJ.out.tab";

    sjdbInsertJunctions(P, genomeMain, genomeMain1, sjdbLoci);

    P.openReadsFiles();
};
