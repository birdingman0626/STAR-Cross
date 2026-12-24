#include "doctest/doctest.h"
#include <vector>
#include <algorithm>
#include <cstdint>
#include <cmath>
using namespace std;
static double emptyDropsPvalue(const std::vector<double> &sorted,
                                double obsLogProb,
                                uint64_t nSim)
{
    uint32_t nLowerP = static_cast<uint32_t>(
        std::lower_bound(sorted.begin(), sorted.end(), obsLogProb) - sorted.begin());
    return static_cast<double>(1 + nLowerP) / static_cast<double>(1 + nSim);
}

static uint32_t linearCountLower(const std::vector<double> &sorted, double obs) {
    uint32_t n = 0;
    for (double v : sorted)
        if (v < obs) ++n;
    return n;
}

TEST_CASE("EmptyDrops pvalue - empty simulations: p = 1/(1+nSim) with nSim=0") {
    double p = emptyDropsPvalue({}, -10.0, 0);
    CHECK(p == doctest::Approx(1.0));
}

TEST_CASE("EmptyDrops pvalue - single candidate below all simulations: p = 1/(1+nSim)") {
    std::vector<double> sims = {-5.0, -4.0, -3.0, -2.0, -1.0};
    uint64_t nSim = sims.size();
    double p = emptyDropsPvalue(sims, -10.0, nSim);
    double expected = 1.0 / (1.0 + nSim);
    CHECK(p == doctest::Approx(expected));
    CHECK(p < 1.0 / nSim);
}

TEST_CASE("EmptyDrops pvalue - single candidate above all simulations: p = (1+nSim)/(1+nSim) = 1") {
    std::vector<double> sims = {-5.0, -4.0, -3.0, -2.0, -1.0};
    uint64_t nSim = sims.size();
    double p = emptyDropsPvalue(sims, 0.0, nSim);
    CHECK(p == doctest::Approx(1.0));
}

TEST_CASE("EmptyDrops pvalue - obs equal to a simulation value: uses lower_bound (not less)") {
    std::vector<double> sims = {-5.0, -4.0, -3.0, -2.0, -1.0};
    uint64_t nSim = sims.size();
    double p = emptyDropsPvalue(sims, -3.0, nSim);
    double expected = (1.0 + 2) / (1.0 + nSim);
    CHECK(p == doctest::Approx(expected));
}

TEST_CASE("EmptyDrops pvalue - binary search matches linear count for small synthetic data") {
    std::vector<double> sims = {-9.0, -7.0, -5.0, -3.0, -1.0, 0.0, 2.0, 4.0};
    uint64_t nSim = sims.size();

    std::vector<double> obsValues = {-10.0, -8.0, -5.0, -4.0, -0.5, 0.0, 3.0, 5.0};
    for (double obs : obsValues) {
        uint32_t linear = linearCountLower(sims, obs);
        double pBinary = emptyDropsPvalue(sims, obs, nSim);
        double pLinear = static_cast<double>(1 + linear) / static_cast<double>(1 + nSim);
        CHECK(pBinary == doctest::Approx(pLinear));
    }
}

TEST_CASE("EmptyDrops pvalue - p-value is bounded in open-closed interval") {
    std::vector<double> sims = {-8.0, -6.0, -4.0, -2.0, 0.0};
    uint64_t nSim = sims.size();

    std::vector<double> obsValues = {-100.0, -7.0, -4.0, 0.0, 1.0};
    for (double obs : obsValues) {
        double p = emptyDropsPvalue(sims, obs, nSim);
        CHECK(p > 0.0);
        CHECK(p <= 1.0);
    }
}

TEST_CASE("EmptyDrops pvalue - larger nSim with known position") {
    std::vector<double> sims;
    sims.reserve(100);
    for (int i = 100; i >= 1; --i) sims.push_back(static_cast<double>(-i));
    uint64_t nSim = sims.size();

    double p = emptyDropsPvalue(sims, -50.0, nSim);
    double expected = (1.0 + 50) / (1.0 + nSim);
    CHECK(p == doctest::Approx(expected));
}

TEST_CASE("EmptyDrops pvalue - multiple obs against same sim set (vectorised use)") {
    std::vector<double> sims = {-10.0, -8.0, -6.0, -4.0, -2.0};
    uint64_t nSim = sims.size();

    CHECK(emptyDropsPvalue(sims, -11.0, nSim) == doctest::Approx(1.0 / 6.0));
    CHECK(emptyDropsPvalue(sims, -7.0, nSim) == doctest::Approx(3.0 / 6.0));
    CHECK(emptyDropsPvalue(sims, 0.0, nSim) == doctest::Approx(1.0));
}
