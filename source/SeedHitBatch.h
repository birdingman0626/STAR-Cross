#ifndef STAR_SEED_HIT_BATCH_H
#define STAR_SEED_HIT_BATCH_H
#include "AdaptiveSeedTypes.h"
#include <vector>
#include <cstddef>

struct SeedHitBatch {
    std::vector<std::size_t> offsets;
    std::vector<std::size_t> counts;
    std::vector<SeedProjectedHit> hits;
    std::size_t expanded=0;
};
#endif
