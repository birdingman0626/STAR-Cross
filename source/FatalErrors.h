#ifndef STAR_FATAL_ERRORS_H
#define STAR_FATAL_ERRORS_H

// Thrown by exitWithError after the message is written. Not derived from
// std::exception, so handlers that report runtime exceptions do not catch it.
struct StarFatalError {
    int exitCode;
};

// What exitWithError does after writing the message, per thread:
//  exitProcess  exit(): the main thread while no other thread maps reads
//               (static destructors run, as they always have);
//  throwError   throw StarFatalError: mapping workers and input producers, whose
//               handlers stop the pass; mapThreadsSpawn exits after the join;
//  quickExit    _Exit() without destructors: any other thread, and the main
//               thread while it waits for workers. This is also the default.
// Inside OpenMP regions and during stack unwinding exitWithError never throws.
enum class FatalErrorAction {exitProcess, throwError, quickExit};

class FatalErrorScope {
public:
    explicit FatalErrorScope(FatalErrorAction action);
    ~FatalErrorScope();
    FatalErrorScope(const FatalErrorScope&) = delete;
    FatalErrorScope& operator=(const FatalErrorScope&) = delete;
    static FatalErrorAction current(); // this thread's setting
private:
    FatalErrorAction previous;
};

// Ends the process with the code of a fatal error whose message is already
// written. Call on the main thread once no other thread maps reads.
[[noreturn]] void exitAfterFatalError(int exitCode);
#endif
