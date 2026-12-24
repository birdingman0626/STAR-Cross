#ifndef CODE_ParametersChimeric
#define CODE_ParametersChimeric

#include "IncludeDefine.h"

class Parameters;

class ParametersChimeric
{
    public:
        uint64 segmentMin, junctionOverhangMin;
        uint64 segmentReadGapMax;
        int scoreMin,scoreDropMax,scoreSeparation, scoreJunctionNonGTAG;
        uint64 mainSegmentMultNmax;

        uint64 multimapScoreRange, multimapNmax, nonchimScoreDropMin;
        bool legacyScoring;

        std::vector<int> outJunctionFormat;

        struct
        {
            std::vector <std::string> stringIn;
            bool genomicN;
        } filter;

        struct
        {
            std::vector <std::string> type;
            bool bam;
            bool bamHardClip;
            bool samOld;
            bool junctions;
        } out;
        
        void initialize(Parameters *pPin);
        
    private:
        Parameters *pP;
};

#endif