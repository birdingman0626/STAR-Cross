#ifndef CODE_ChimericTranscript
#define CODE_ChimericTranscript

#include "IncludeDefine.h"
#include "Parameters.h"
#include "Transcript.h"

class ChimericTranscript
{
    public:
        Transcript  **chTrs;
        uint64        nCh;
        uint64        nChSize;

        ChimericTranscript(Parameters &Pin);
    private:
};

#endif