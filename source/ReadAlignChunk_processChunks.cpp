#include <iomanip>
#include <chrono>
#include "ReadAlignChunk.h"
#include "ChunkInputDispatcher.h"
#include "ThreadControl.h"
#include "ErrorWarning.h"
#include "SequenceFuns.h"
#include "GlobalVariables.h"
#include "SeedDiagnostics.h"
#include <chrono>
using namespace std;
void ReadAlignChunk::processChunks() {//read-map-write chunks
    #ifdef STAR_CAPTURE_SEEDS
    if(std::getenv("STAR_SEED_TRACE_DIR") && (P.twoPass.yes || P.outFilterBySJoutStage!=0 || P.wasp.yes || P.peOverlap.yes))
        throw std::runtime_error("diagnostic seed capture requires a fixed one-pass index without remapping or mate-overlap mapping");
    seedTrace::Lifetime diagnostic(iThread);
    #endif
    const double threadBegin=std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count();
    noReadsLeft=false; //true if there no more reads left in the file
    newFile=false;
    headerExtra.resize(P.readNends);
    while (!noReadsLeft && !g_threadChunks.mappingStopped()) {//until the input EOF, or until another worker fails
            //////////////read a chunk from input files and store in memory
        const auto readStart=std::chrono::steady_clock::now();
        if (P.inOut->chunkInputDispatcher) {
            #ifdef STAR_CAPTURE_SEEDS
            auto* worker=seedTrace::worker();
            #endif
            P.inOut->chunkInputDispatcher->invoke([&]{
                #ifdef STAR_CAPTURE_SEEDS
                seedTrace::BorrowedScope trace(worker);
                #endif
                FatalErrorScope fatalErrors(FatalErrorAction::throwError); //the dispatcher hands the error to this worker
                readChunk();
            });
        } else readChunk();
        phaseSeconds[ChunkPhase::read]+=std::chrono::duration<double>(std::chrono::steady_clock::now()-readStart).count();

        mapChunk();

        if (iThread==0 && P.runThreadN>1 && P.outSAMorder=="PairedKeepInputOrder") {//concatenate Aligned.* files
            chunkFilesCat(P.inOut->outSAM, P.outFileTmp + "/Aligned.out.sam.chunk", g_threadChunks.chunkOutN);
        };

    };//cycle over input chunks
    if (g_threadChunks.mappingStopped()) return; //the pass failed: main() reports it after the join

    if (P.outFilterBySJoutStage!=1 && RA->iRead>0) {//not the first stage of the 2-stage mapping
        if (P.outBAMunsorted) chunkOutBAMunsorted->unsortedFlush();
        if (P.outBAMcoord) chunkOutBAMcoord->coordFlush();
        if (chunkOutBAMquant!=NULL) chunkOutBAMquant->unsortedFlush();

        //the thread is finished mapping reads, concatenate the temp files into output files
        if (P.pCh.segmentMin>0) {
            chunkFstreamCat (RA->chunkOutChimSAM, P.inOut->outChimSAM, &g_threadChunks.mutexOutChimSAM);
            chunkFstreamCat (*RA->chunkOutChimJunction, P.inOut->outChimJunction, &g_threadChunks.mutexOutChimJunction);
        };
        if (P.outReadsUnmapped=="Fastx" ) {
            std::lock_guard<std::mutex> lock(g_threadChunks.mutexOutUnmappedFastx);//keeps the mate files in the same read order
            for (uint64 ii=0;ii<P.readNends;ii++) {
                chunkFstreamCat (RA->chunkOutUnmappedReadsStream[ii],P.inOut->outUnmappedReadsStream[ii], nullptr);
            };
        };
    };
    std::lock_guard<std::recursive_mutex> logLock(g_threadChunks.mutexLogMain);
    const double threadEnd=std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count();
    auto& logOut=P.inOut->logMain;
    logOut << "Completed: thread #" <<iThread <<" PHASE_SECONDS"<<phaseSeconds<<" input_held="<<inputLockHeldSeconds;
    logOut << std::fixed<<std::setprecision(3)<<" begin="<<threadBegin<<" end="<<threadEnd<<std::defaultfloat; // precision 3 stays set
    logOut << " cpu_warmup_chunks="<<cpuWarmupChunks<<" ALIGN_SECONDS"<<RA->alignPhaseSeconds<<endl;
};
