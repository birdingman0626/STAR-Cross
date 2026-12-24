#ifndef CODE_Quantifications
#define CODE_Quantifications
#include "IncludeDefine.h"
#include <memory>
#include <array>

#define uintQ unsigned long

class Quantifications {
    public:
        struct {
            uint32  nGe;
            int nType;
            uintQ cMulti;
            uintQ *cAmbig, *cNone;
            uintQ **gCount;
        } geneCounts;

    Quantifications (uint32 nGeIn);
    Quantifications(const Quantifications&) = delete;
    Quantifications& operator=(const Quantifications&) = delete;

    void addQuants(const Quantifications & quantsIn);
    private:
        std::array<uintQ,3> ambiguous{}, noFeature{};
        std::array<uintQ*,3> countViews{};
        std::array<std::unique_ptr<uintQ[]>,3> counts;
};

#endif
