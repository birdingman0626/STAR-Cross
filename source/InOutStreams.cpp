#include "InOutStreams.h"
#include "AsyncByteWriter.h"
#include "ChunkInputDispatcher.h"
#include "ChunkInputPrefetcher.h"
#include "GlobalVariables.h"
using namespace std;
InOutStreams::InOutStreams() {
    logStdOut=NULL;
    outSAM=NULL;
    outBAMfileUnsorted=NULL;
    outQuantBAMfile=NULL;
};

InOutStreams::~InOutStreams() {
    // Normal success explicitly finishes before reporting. Exception teardown
    // must stop a SAM consumer before the underlying stream is closed here.
    samWriter.reset();
    // Input producers read readIn, which is destroyed before these members.
    chunkInputPrefetcher.reset();
    chunkInputDispatcher.reset();

    if (logStdOut!=NULL) logStdOut->flush();
    if (outSAM!=NULL) outSAM->flush();

    logStdOutFile.flush();
    outSAMfile.flush();

    outChimSAM.flush();
    outChimJunction.flush();
    logProgress.flush();
    logMain.flush();
    logFinal.flush();
    outLocalChains.flush();

    //logStdOutFile.close(); //do not want to close these log files, as some destructors (e.g. ~SharedMemory) might still write there
    //logMain.close();

    outSAMfile.close();
    outChimSAM.close();
    outChimJunction.close();
    logProgress.close();
    logFinal.close();
    outLocalChains.close();


    for (int ii=0;ii<2;ii++) {
        if (outUnmappedReadsStream[ii].is_open()) {
            outUnmappedReadsStream[ii].flush();
            outUnmappedReadsStream[ii].close();
        }
    };
};

