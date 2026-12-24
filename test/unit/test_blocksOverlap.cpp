//
// Because Transcript has heavy STAR dependencies, we replicate the core logic here
// as a standalone function `blocksOverlapCalc` with a minimal exon descriptor, then
// verify the replicated logic matches the expected semantics.  Any future change to
// blocksOverlap.cpp should be reflected here.

#include "doctest/doctest.h"
#include <vector>
#include <algorithm>
#include <cstdint>
using namespace std;
struct Exon {
    uint64_t r;
    uint64_t g;
    uint64_t l;
};

static unsigned long long blocksOverlapCalc(const std::vector<Exon> &ex1,
                                             const std::vector<Exon> &ex2)
{
    size_t i1 = 0, i2 = 0;
    unsigned long long nOverlap = 0;

    while (i1 < ex1.size() && i2 < ex2.size()) {
        auto rs1 = ex1[i1].r;
        auto rs2 = ex2[i2].r;
        auto re1 = ex1[i1].r + ex1[i1].l;
        auto re2 = ex2[i2].r + ex2[i2].l;
        auto gs1 = ex1[i1].g;
        auto gs2 = ex2[i2].g;

        if (rs1 >= re2) {
            ++i2;
        } else if (rs2 >= re1) {
            ++i1;
        } else if (gs1 - rs1 != gs2 - rs2) {
            if (re1 >= re2) ++i2;
            if (re2 >= re1) ++i1;
        } else {
            nOverlap += std::min(re1, re2) - std::max(rs1, rs2);
            if (re1 >= re2) ++i2;
            if (re2 >= re1) ++i1;
        }
    }
    return nOverlap;
}

static Exon makeExon(uint64_t r, uint64_t l, uint64_t offset = 0) {
    return {r, r + offset, l};
}

TEST_CASE("blocksOverlap - empty exon lists return 0") {
    CHECK(blocksOverlapCalc({}, {}) == 0);
    CHECK(blocksOverlapCalc({makeExon(0, 10)}, {}) == 0);
    CHECK(blocksOverlapCalc({}, {makeExon(0, 10)}) == 0);
}

TEST_CASE("blocksOverlap - non-overlapping: t1 entirely before t2") {
    CHECK(blocksOverlapCalc({makeExon(0, 10)}, {makeExon(20, 10)}) == 0);
}

TEST_CASE("blocksOverlap - non-overlapping: t1 entirely after t2") {
    CHECK(blocksOverlapCalc({makeExon(20, 10)}, {makeExon(0, 10)}) == 0);
}

TEST_CASE("blocksOverlap - touching (adjacent, not overlapping)") {
    CHECK(blocksOverlapCalc({makeExon(0, 10)}, {makeExon(10, 10)}) == 0);
}

TEST_CASE("blocksOverlap - identical blocks fully overlapping") {
    CHECK(blocksOverlapCalc({makeExon(0, 10)}, {makeExon(0, 10)}) == 10);
}

TEST_CASE("blocksOverlap - one block inside the other") {
    CHECK(blocksOverlapCalc({makeExon(0, 20)}, {makeExon(5, 5)}) == 5);
    CHECK(blocksOverlapCalc({makeExon(5, 5)}, {makeExon(0, 20)}) == 5);
}

TEST_CASE("blocksOverlap - partial overlap on right side") {
    CHECK(blocksOverlapCalc({makeExon(0, 10)}, {makeExon(5, 10)}) == 5);
}

TEST_CASE("blocksOverlap - partial overlap on left side") {
    CHECK(blocksOverlapCalc({makeExon(5, 10)}, {makeExon(0, 10)}) == 5);
}

TEST_CASE("blocksOverlap - zero-length block produces no overlap") {
    CHECK(blocksOverlapCalc({makeExon(5, 0)}, {makeExon(0, 10)}) == 0);
    CHECK(blocksOverlapCalc({makeExon(0, 10)}, {makeExon(5, 0)}) == 0);
}

TEST_CASE("blocksOverlap - different diagonal: no overlap even if read intervals overlap") {
    Exon e1{0, 100, 10};
    Exon e2{0, 200, 10};
    CHECK(blocksOverlapCalc({e1}, {e2}) == 0);
}

TEST_CASE("blocksOverlap - two exons each, fully matching") {
    std::vector<Exon> t1 = {makeExon(0, 5), makeExon(10, 5)};
    std::vector<Exon> t2 = {makeExon(0, 5), makeExon(10, 5)};
    CHECK(blocksOverlapCalc(t1, t2) == 10);
}

TEST_CASE("blocksOverlap - two exons, one matches one doesn't") {
    std::vector<Exon> t1 = {makeExon(0, 5), makeExon(10, 5)};
    std::vector<Exon> t2 = {makeExon(0, 5), makeExon(20, 5)};
    CHECK(blocksOverlapCalc(t1, t2) == 5);
}

TEST_CASE("blocksOverlap - many exons, interleaved with gaps") {
    std::vector<Exon> t1 = {makeExon(0, 4), makeExon(8, 4), makeExon(16, 4)};
    std::vector<Exon> t2 = {makeExon(2, 4), makeExon(10, 4), makeExon(18, 4)};
    CHECK(blocksOverlapCalc(t1, t2) == 6);
}
