#ifndef CODE_ChimericSegment
#define CODE_ChimericSegment

#include "IncludeDefine.h"
#include "Parameters.h"
#include "Transcript.h"
#include "ParametersChimeric.h"

class ChimericSegment
{
    public:
        Parameters &P;
        ParametersChimeric &pCh;

        Transcript  &align;
        uint64 roS,roE,str;

        ChimericSegment(Parameters &Pin, Transcript &alignIn);
        bool segmentCheck();
    private:
};

#endif