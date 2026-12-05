#ifndef THREAD_CONTROL_DEF
#define THREAD_CONTROL_DEF

#include "IncludeDefine.h"
#include <atomic>
#include <memory>
#include <mutex>
#include <exception>
#ifdef _WIN32
    #include "wincompat.h"
#else
    #include <pthread.h>
#endif

#define MAX_chunkOutBAMposition 100000

class ThreadControl {
public:
    std::unique_ptr<pthread_t[]> threadArray;
    // std::mutex is valid without explicit initialization, so the locks are
    // taken unconditionally; uncontended locking costs nanoseconds.
    std::mutex mutexInRead, mutexOutSAM, mutexOutBAM, mutexOutChimSAM, mutexOutChimJunction, mutexOutUnmappedFastx;
    std::mutex mutexStats;
    std::recursive_mutex mutexLogMain; // Log.out; recursive so fatal errors and warnings can report while it is held

    uint64 chunkInN,chunkOutN;

    // First failure of a mapping pass, rethrown on the main thread after the
    // join. Once set, workers stop taking new chunks.
    void recordMappingFailure(std::exception_ptr failure);
    std::exception_ptr takeMappingFailure();
    bool mappingStopped() const {return stopped.load(std::memory_order_relaxed);}

    ThreadControl();

    static void* threadRAprocessChunks(void *RAchunk);
private:
    std::mutex failureMutex;
    std::exception_ptr mappingFailure;
    std::atomic<bool> stopped{false};
};

#endif
