/*
    functions that handle errors and warnings
*/
#include "ErrorWarning.h"
#include "TimeFunctions.h"
#include "GlobalVariables.h"
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <iostream>
using namespace std;

namespace {
// An exception must not leave an OpenMP region. omp_get_level() (OpenMP 3.0)
// also counts one-thread regions; MSVC's OpenMP 2.0 only reports active ones.
bool inOpenMPRegion() {
#if defined(_OPENMP) && _OPENMP >= 200805
    return omp_get_level()>0;
#else
    return omp_in_parallel()!=0;
#endif
}
}

void exitWithError(string messageOut, ostream &streamOut1, ostream &streamOut2, int errorInt, Parameters &)
{
    FatalErrorAction action=FatalErrorScope::current();
    if (action==FatalErrorAction::throwError && (inOpenMPRegion() || std::uncaught_exceptions()>0))
        action=FatalErrorAction::quickExit; // an exception must not leave an OpenMP region or a destructor
    // The Log.out lock: other threads may be writing Log.out. It is recursive,
    // so a thread that already holds it can still report.
    std::unique_lock<std::recursive_mutex> lock(g_threadChunks.mutexLogMain);
    // Only the first fatal error is reported: workers that fail while the pass
    // stops stay quiet, as when the first error ended the process at once.
    static bool reported=false;
    if (!reported) {
        reported=true;
        time_t timeCurrent;
        time( &timeCurrent);
        if (streamOut1.good()) {
            streamOut1 << "\n" << messageOut << endl << timeMonthDayTime(timeCurrent) <<" ...... FATAL ERROR, exiting\n"  <<flush;
        };
        if (streamOut2.good()) {
            streamOut2 << "\n" << messageOut << endl << timeMonthDayTime(timeCurrent) <<" ...... FATAL ERROR, exiting\n"  <<flush;
        };
    };
    switch (action) {
        case FatalErrorAction::throwError:
            throw StarFatalError{errorInt}; // releases the lock while unwinding
        case FatalErrorAction::exitProcess:
            lock.unlock(); // the static destructors destroy this mutex
            exitAfterFatalError(errorInt);
        case FatalErrorAction::quickExit:
            break;
    };
    // Other threads still use the streams and globals: flush what this process
    // wrote and end it without running destructors. The lock stays held, so no
    // other thread writes Log.out after this message.
    std::cout.flush();
    std::cerr.flush();
    std::fflush(nullptr);
    std::_Exit(errorInt);
};

void warningMessage(string messageOut, ostream &streamOut1, ostream &streamOut2, Parameters &)
{
    std::lock_guard<std::recursive_mutex> lock(g_threadChunks.mutexLogMain);
    if (streamOut1.good()) {
        streamOut1 << "!!!!! WARNING: " << messageOut <<endl;
    };
    if (streamOut2.good()) {
        streamOut2 << "!!!!! WARNING: " << messageOut <<endl;
    };
};
