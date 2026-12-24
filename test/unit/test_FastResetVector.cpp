#include "doctest/doctest.h"
#include "FastResetVector.h"
using namespace std;
TEST_CASE("FastResetVector - resize initializes all elements to resetValue") {
    FastResetVector<unsigned short> v;
    v.resize(100, 0xFFFF);
    for (int i = 0; i < 100; i++) {
        CHECK(v[i] == 0xFFFF);
    }
    CHECK(v.size() == 100);
}

TEST_CASE("FastResetVector - set and read back") {
    FastResetVector<unsigned short> v;
    v.resize(10, 0xFFFF);
    v.set(0, 1);
    v.set(5, 42);
    v.set(9, 999);
    CHECK(v[0] == 1);
    CHECK(v[5] == 42);
    CHECK(v[9] == 999);
    CHECK(v[1] == 0xFFFF);
    CHECK(v[4] == 0xFFFF);
}

TEST_CASE("FastResetVector - reset restores all modified elements to resetValue") {
    FastResetVector<unsigned short> v;
    v.resize(100, 0xFFFF);
    v.set(0, 1);
    v.set(50, 2);
    v.set(99, 3);
    v.reset();
    for (int i = 0; i < 100; i++) {
        CHECK(v[i] == 0xFFFF);
    }
}

TEST_CASE("FastResetVector - set then reset then set again works correctly") {
    FastResetVector<int> v;
    v.resize(10, 0);
    v.set(3, 7);
    v.reset();
    CHECK(v[3] == 0);
    v.set(3, 99);
    CHECK(v[3] == 99);
    v.reset();
    CHECK(v[3] == 0);
}

TEST_CASE("FastResetVector - double-write to same index does not double-track") {
    FastResetVector<int> v;
    v.resize(10, 0);
    v.set(5, 10);
    v.set(5, 20);
    CHECK(v[5] == 20);
    v.reset();
    CHECK(v[5] == 0);
    v.set(5, 30);
    CHECK(v[5] == 30);
    v.reset();
    CHECK(v[5] == 0);
}

TEST_CASE("FastResetVector - write same index to resetValue and back") {
    FastResetVector<int> v;
    v.resize(5, 0);
    v.set(2, 0);
    v.set(2, 7);
    CHECK(v[2] == 7);
    v.reset();
    CHECK(v[2] == 0);
}

TEST_CASE("FastResetVector - non-zero resetValue") {
    FastResetVector<unsigned short> v;
    v.resize(50, 0xFFFF);
    v.set(10, 3);
    v.set(20, 7);
    v.reset();
    for (int i = 0; i < 50; i++) {
        CHECK(v[i] == 0xFFFF);
    }
}

TEST_CASE("FastResetVector - data() pointer matches operator[]") {
    FastResetVector<int> v;
    v.resize(8, -1);
    v.set(3, 42);
    CHECK(v.data()[3] == 42);
    CHECK(v.data()[0] == -1);
}

TEST_CASE("FastResetVector - empty reset is safe") {
    FastResetVector<int> v;
    v.resize(10, 0);
    v.reset();
    CHECK(v[5] == 0);
}
