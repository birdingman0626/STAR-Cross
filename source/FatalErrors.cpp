#include "FatalErrors.h"
#include <cstdio>
#include <cstdlib>
#include <iostream>

namespace {
thread_local FatalErrorAction fatalErrorAction=FatalErrorAction::quickExit;
}

FatalErrorScope::FatalErrorScope(FatalErrorAction action) : previous(fatalErrorAction) {fatalErrorAction=action;}
FatalErrorScope::~FatalErrorScope() {fatalErrorAction=previous;}
FatalErrorAction FatalErrorScope::current() {return fatalErrorAction;}

void exitAfterFatalError(int exitCode) {
    std::cout.flush();
    std::exit(exitCode);
}
