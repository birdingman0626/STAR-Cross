#ifndef CODE_funCompareUintAndSuffixes
#define CODE_funCompareUintAndSuffixes

#include "IncludeDefine.h"
#include <string.h>
#include <algorithm>
#include <type_traits>

// Strict total orders for {insertion point, suffix start} pairs: ties on the suffix fall
// back to the suffix start, so the sorted permutation is unique.

struct UintAndSuffix {
    uint64 key;
    uint64 idx;
};
static_assert(sizeof(UintAndSuffix)==2*sizeof(uint64) && std::is_standard_layout_v<UintAndSuffix>,
              "UintAndSuffix must overlay one pair of uint64 in indArray");

struct CompareUintAndSuffixes {
    const char *G;

    int compare(const UintAndSuffix &a, const UintAndSuffix &b) const {
        if (&a==&b) return 0;
        if (a.key!=b.key) return a.key>b.key ? 1 : -1;
        const char *ga=G+a.idx;
        const char *gb=G+b.idx;
        for (uint64 ig=0; ; ig++) {
            if (ga[ig]>gb[ig]) return 1;
            if (ga[ig]<gb[ig]) return -1;
            if (ga[ig]==5) {
                if (a.idx==b.idx) return 0;
                return a.idx>b.idx ? 1 : -1;
            };
        };
    };
    bool operator()(const UintAndSuffix &a, const UintAndSuffix &b) const {
        return compare(a,b)<0;
    };
};

struct CompareUintAndSuffixesMemcmp {
    const char *G;
    uint64 L;
    uint64 N;

    int compare(const UintAndSuffix &a, const UintAndSuffix &b) const {
        if (a.key!=b.key) return a.key>b.key ? 1 : -1;
        const uint64 length=std::min(L, N-std::max(a.idx,b.idx));
        int comp=memcmp(G+a.idx,G+b.idx,length);
        if (comp==0) {
            if (a.idx==b.idx) return 0;
            comp=a.idx>b.idx ? 1 : -1;
        };
        return comp;
    };
    bool operator()(const UintAndSuffix &a, const UintAndSuffix &b) const {
        return compare(a,b)<0;
    };
};

template <class Compare>
inline void sortUintAndSuffixes(uint64 *indArray, uint64 nInd, const Compare &comp) {
    UintAndSuffix *pairs=reinterpret_cast<UintAndSuffix*>(indArray);
    std::sort(pairs, pairs+nInd, comp);
};

#endif
