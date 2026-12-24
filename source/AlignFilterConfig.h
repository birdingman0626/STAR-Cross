#ifndef STAR_ALIGN_FILTER_CONFIG_H
#define STAR_ALIGN_FILTER_CONFIG_H
#include "IncludeDefine.h"
struct AlignFilterConfig {
    uint64 mismatchMax, matchMin, multimapMax;
    double mismatchOverLengthMax, mismatchOverReadLengthMax;
    double scoreOverReadLengthMin, matchOverReadLengthMin;
    intScore scoreMin, multimapScoreRange;
};
#endif
