#include <doctest/doctest.h>
#include "BAMsortBins.h"
#include "NovelJunctionFilter.h"
#include <algorithm>
#include <vector>

TEST_CASE("Sort bin starts stay undetermined without mapped reads") {
    SortBinStarts bins;
    bins.reset(9);
    auto lock = bins.lock();
    CHECK_FALSE(bins.choose(nullptr, 0)); // a worker with only unmapped reads
    CHECK_FALSE(bins.determined());
    const sortStart_t one[] = {42};
    CHECK(bins.choose(one, 1));
    CHECK(bins.determined());
    CHECK(bins.data()[0] == 0);
    for (uint32_t ib = 1; ib + 1 < bins.size(); ++ib) CHECK(bins.data()[ib] == 42);
    const sortStart_t later[] = {1, 2, 3};
    CHECK_FALSE(bins.choose(later, 3)); // the first choice is kept
    CHECK(bins.data()[1] == 42);
}

TEST_CASE("Sort bin starts are non-decreasing quantiles of the sample") {
    for (unsigned long long n : {1ull, 2ull, 5ull, 7ull, 8ull, 100ull, 12345ull}) {
        for (uint32_t nBins : {3u, 4u, 18u, 64u}) {
            std::vector<sortStart_t> sample(n);
            for (unsigned long long i = 0; i < n; ++i) sample[i] = (i * 2654435761ull) % 1000003ull;
            std::sort(sample.begin(), sample.end());
            std::vector<sortStart_t> starts(nBins, 99);
            SortBinStarts::quantiles(sample.data(), n, nBins, starts.data());
            CAPTURE(n); CAPTURE(nBins);
            CHECK(starts[0] == 0);
            CHECK(std::is_sorted(starts.begin(), starts.end() - 1));
            for (uint32_t ib = 1; ib + 1 < nBins; ++ib)
                CHECK(std::binary_search(sample.begin(), sample.end(), starts[ib])); // every start is a sampled read
            CHECK(starts[nBins - 1] == 99); // the unmapped bin has no start
        }
    }
}

TEST_CASE("Sort bin starts copy as undetermined run state") {
    SortBinStarts bins;
    bins.reset(4);
    const sortStart_t sample[] = {5, 6, 7};
    {auto lock = bins.lock(); bins.choose(sample, 3);}
    SortBinStarts copy(bins);
    CHECK(copy.size() == 4);
    CHECK_FALSE(copy.determined());
}

namespace {
struct FakeTranscript {
    uint64 nExons = 0;
    uint64 exons[4][EX_SIZE] = {};
    int canonSJ[4] = {};
    uint8 sjAnnot[4] = {};
};
FakeTranscript twoJunctions(int canon0, uint8 annot0) {
    FakeTranscript t;
    t.nExons = 3;
    t.exons[0][EX_G] = 100; t.exons[0][EX_L] = 10; // junction 110..199
    t.exons[1][EX_G] = 200; t.exons[1][EX_L] = 10; // junction 210..299
    t.exons[2][EX_G] = 300;
    t.canonSJ[0] = canon0; t.sjAnnot[0] = annot0;
    t.canonSJ[1] = 1;
    return t;
}
}

TEST_CASE("Novel junction filter checks only canonical unannotated junctions") {
    NovelJunctionFilter filter;
    filter.assign({210}, {299});
    CHECK(filter.contains(210, 299));
    CHECK_FALSE(filter.contains(210, 298));
    CHECK_FALSE(filter.contains(110, 199));

    const auto novel = twoJunctions(1, 0);
    CHECK_FALSE(filter.allows(novel, 0)); // canonical, unannotated, absent
    CHECK(filter.allows(novel, 1));
    CHECK_FALSE(filter.allowsAll(novel));
    CHECK(filter.allowsAll(twoJunctions(-1, 0))); // non-canonical junctions are not filtered
    CHECK(filter.allowsAll(twoJunctions(1, 1)));  // nor annotated ones

    FakeTranscript oneExon; oneExon.nExons = 1;
    CHECK(filter.allowsAll(oneExon));
    NovelJunctionFilter empty;
    CHECK_FALSE(empty.contains(210, 299));
    CHECK_FALSE(empty.allowsAll(novel));
}
