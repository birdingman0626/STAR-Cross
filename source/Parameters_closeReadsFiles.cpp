#include "Parameters.h"
#include "ErrorWarning.h"
#include <fstream>
#include <sys/stat.h>

#ifdef _WIN32
#include "wincompat.h"
#else
#include <signal.h>
#include <sys/wait.h>
#endif
using namespace std;
void Parameters::closeReadsFiles() {
    for (uint64 imate=0; imate<readFiles.names.size(); imate++) {
        [[maybe_unused]] const bool reachedEof = inOut->readIn[imate].eof();
        if ( inOut->readIn[imate].is_open() )
            inOut->readIn[imate].close();
        if (readFiles.commandPID[imate]>0) {
#ifndef _WIN32
            if (!reachedEof) kill(readFiles.commandPID[imate], SIGKILL);
            int status = 0;
            pid_t waited;
            do { waited = waitpid(readFiles.commandPID[imate], &status, 0); }
            while (waited < 0 && errno == EINTR);
            readFiles.commandPID[imate] = 0;
            if (waited < 0 || (reachedEof && (!WIFEXITED(status) || WEXITSTATUS(status) != 0))) {
                ostringstream error;
                error << "EXITING because of fatal INPUT FILE error: readFilesCommand did not complete successfully for mate " << imate+1;
                if (waited < 0) error << ": waitpid: " << strerror(errno);
                else if (WIFEXITED(status)) error << ": exit code " << WEXITSTATUS(status);
                else if (WIFSIGNALED(status)) error << ": signal " << WTERMSIG(status);
                error << '\n';
                exitWithError(error.str(), std::cerr, inOut->logMain, EXIT_CODE_INPUT_FILES, *this);
            }
#else
            kill(readFiles.commandPID[imate], SIGKILL);
#endif
            readFiles.commandPID[imate] = 0;
        }
    };
};
