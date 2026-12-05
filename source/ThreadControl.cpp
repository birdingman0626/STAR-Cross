#include "ThreadControl.h"
#include "GlobalVariables.h"
#include "ErrorWarning.h"
#include "ReadAlignChunk.h"
using namespace std;
void* ThreadControl::threadRAprocessChunks(void* chunk) {
    FatalErrorScope fatalErrors(FatalErrorAction::throwError); // handled below, rethrown on the main thread after the join
    try {static_cast<ReadAlignChunk*>(chunk)->processChunks();} catch (...) {
        g_threadChunks.recordMappingFailure(std::current_exception());
    }
    return nullptr;
}

void ThreadControl::recordMappingFailure(std::exception_ptr failure) {
    std::lock_guard<std::mutex> lock(failureMutex);
    if (!mappingFailure) mappingFailure=failure;
    stopped.store(true, std::memory_order_relaxed);
}

std::exception_ptr ThreadControl::takeMappingFailure() {
    std::lock_guard<std::mutex> lock(failureMutex);
    std::exception_ptr failure=mappingFailure;
    mappingFailure=nullptr;
    stopped.store(false, std::memory_order_relaxed);
    return failure;
}

ThreadControl::ThreadControl() {
    chunkInN=0;
    chunkOutN=0;
};
