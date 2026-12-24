#include "doctest/doctest.h"
#include <vector>
#include <cstdint>
#include <algorithm>
using namespace std;
static const uint32_t BIT_TOP      = 1u << 31;
static const uint32_t BIT_TOP_MASK = ~BIT_TOP;
static const uint32_t MARK_NO_COLOR = static_cast<uint32_t>(-1);

static void applyDirectionalCollapse(uint32_t *umiArr,
                                     uint32_t iu, uint32_t iuu,
                                     uint32_t &nU2)
{
    uint32_t countIu  = umiArr[iu  + 1] & BIT_TOP_MASK;
    uint32_t countIuu = umiArr[iuu + 1] & BIT_TOP_MASK;

    if ((umiArr[iuu + 1] & BIT_TOP) == 0 && countIu > 2u * countIuu - 1u) {
        umiArr[iuu + 1] |= BIT_TOP;
        --nU2;
    } else if ((umiArr[iu + 1] & BIT_TOP) == 0 && countIuu > 2u * countIu - 1u) {
        umiArr[iu + 1] |= BIT_TOP;
        --nU2;
    }
}

static void setUMI(std::vector<uint32_t> &arr, uint32_t idx,
                   uint32_t umiVal, uint32_t count, uint32_t color = MARK_NO_COLOR)
{
    arr[idx * 3 + 0] = umiVal;
    arr[idx * 3 + 1] = count & BIT_TOP_MASK;
    arr[idx * 3 + 2] = color;
}

static bool isAbsorbed(const std::vector<uint32_t> &arr, uint32_t idx) {
    return (arr[idx * 3 + 1] & BIT_TOP) != 0;
}

static uint32_t rawCount(const std::vector<uint32_t> &arr, uint32_t idx) {
    return arr[idx * 3 + 1] & BIT_TOP_MASK;
}

TEST_CASE("DirectedCollapse - A absorbs B when count(A) > 2*count(B)-1") {
    std::vector<uint32_t> arr(6);
    setUMI(arr, 0, 0xAA, 10);
    setUMI(arr, 1, 0xAB, 3);

    uint32_t nU2 = 2;
    applyDirectionalCollapse(arr.data(), 0, 3, nU2);

    CHECK_FALSE(isAbsorbed(arr, 0));
    CHECK(isAbsorbed(arr, 1));
    CHECK(nU2 == 1);
}

TEST_CASE("DirectedCollapse - B absorbs A when count(B) > 2*count(A)-1") {
    std::vector<uint32_t> arr(6);
    setUMI(arr, 0, 0xAA, 3);
    setUMI(arr, 1, 0xAB, 10);

    uint32_t nU2 = 2;
    applyDirectionalCollapse(arr.data(), 0, 3, nU2);

    CHECK(isAbsorbed(arr, 0));
    CHECK_FALSE(isAbsorbed(arr, 1));
    CHECK(nU2 == 1);
}

TEST_CASE("DirectedCollapse - equal counts: neither absorbed (2*n-1 == 2n-1, not > threshold)") {
    std::vector<uint32_t> arr(6);
    setUMI(arr, 0, 0xAA, 5);
    setUMI(arr, 1, 0xAB, 5);

    uint32_t nU2 = 2;
    applyDirectionalCollapse(arr.data(), 0, 3, nU2);

    CHECK_FALSE(isAbsorbed(arr, 0));
    CHECK_FALSE(isAbsorbed(arr, 1));
    CHECK(nU2 == 2);
}

TEST_CASE("DirectedCollapse - count 1 vs count 1: no absorption (1 > 1 is false)") {
    std::vector<uint32_t> arr(6);
    setUMI(arr, 0, 0xAA, 1);
    setUMI(arr, 1, 0xAB, 1);

    uint32_t nU2 = 2;
    applyDirectionalCollapse(arr.data(), 0, 3, nU2);

    CHECK_FALSE(isAbsorbed(arr, 0));
    CHECK_FALSE(isAbsorbed(arr, 1));
    CHECK(nU2 == 2);
}

TEST_CASE("DirectedCollapse - already absorbed node is NOT absorbed again") {
    std::vector<uint32_t> arr(6);
    setUMI(arr, 0, 0xAA, 10);
    setUMI(arr, 1, 0xAB, 3);
    arr[1 * 3 + 1] |= BIT_TOP;

    uint32_t nU2 = 1;
    applyDirectionalCollapse(arr.data(), 0, 3, nU2);

    CHECK(nU2 == 1);
}

TEST_CASE("DirectedCollapse - three-node chain with decreasing counts: middle then tail absorbed") {
    std::vector<uint32_t> arr(9);
    setUMI(arr, 0, 0xA0, 20);
    setUMI(arr, 1, 0xA1, 5);
    setUMI(arr, 2, 0xA2, 1);

    uint32_t nU2 = 3;

    applyDirectionalCollapse(arr.data(), 0, 3, nU2);
    CHECK(isAbsorbed(arr, 1));
    CHECK(nU2 == 2);

    applyDirectionalCollapse(arr.data(), 3, 6, nU2);
    CHECK(isAbsorbed(arr, 2));
    CHECK(nU2 == 1);
}

TEST_CASE("DirectedCollapse - isolated node (no pair call): unchanged") {
    std::vector<uint32_t> arr(3);
    setUMI(arr, 0, 0xCC, 7);

    CHECK_FALSE(isAbsorbed(arr, 0));
    CHECK(rawCount(arr, 0) == 7);
}

TEST_CASE("DirectedCollapse - boundary: count(A)=2, count(B)=1 exactly at threshold") {
    std::vector<uint32_t> arr(6);
    setUMI(arr, 0, 0xAA, 2);
    setUMI(arr, 1, 0xAB, 1);

    uint32_t nU2 = 2;
    applyDirectionalCollapse(arr.data(), 0, 3, nU2);

    CHECK_FALSE(isAbsorbed(arr, 0));
    CHECK(isAbsorbed(arr, 1));
    CHECK(nU2 == 1);
}

TEST_CASE("DirectedCollapse - rawCount preserved after absorption flag set") {
    std::vector<uint32_t> arr(6);
    setUMI(arr, 0, 0xAA, 10);
    setUMI(arr, 1, 0xAB, 3);

    uint32_t nU2 = 2;
    applyDirectionalCollapse(arr.data(), 0, 3, nU2);

    CHECK(rawCount(arr, 0) == 10);
    CHECK(rawCount(arr, 1) == 3);
    CHECK(isAbsorbed(arr, 1));
}
