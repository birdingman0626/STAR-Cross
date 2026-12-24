#include "SuffixArrayFuns.h"
#include "PackedArray.h"
#include "SeedDiagnostics.h"
using namespace std;
inline uint64 medianUint2(uint64 a, uint64 b)
{
    return a/2 + b/2 + (a%2 + b%2)/2;
};

uint64 compareSeqToGenome(const SeedIndexView &mapGen, const char* const* s2, uint64 S, uint64 N, uint64 L, uint64 iSA, bool dirR, bool& compRes)
{

    int64 ii;
    #ifdef STAR_CAPTURE_SEEDS
    seedTrace::Comparison diagnostic(ii,N-L);
    #endif

    uint64 SAstr=mapGen.SA[iSA];
    bool dirG = (SAstr>>mapGen.GstrandBit) == 0;
    SAstr &= mapGen.GstrandMask;

    const char *g=mapGen.G;

    if (dirR && dirG) {
        const char* s  = s2[0] + S + L;
        g += SAstr + L;
        for (ii=0;(uint64) ii < N-L; ii++)
        {
            if (s[ii]!=g[ii])
            {
                if (s[ii]>g[ii])
                {
                    compRes=true;
                    return ii+L;
                } else
                {
                    compRes=false;
                    return ii+L;
                };
            };
        };
        return N;
    } else if (dirR && !dirG) {
        const char* s  = s2[1] + S + L;
        g += (int64) (mapGen.nGenome-1-SAstr) - (int64) L; // can be -1: signed, not a wrapped unsigned offset
        for (ii=0; (uint64) ii < N-L; ii++)
        {
            if (s[ii]!=g[-ii])
            {
                if (s[ii]>g[-ii] || g[-ii]>3)
                {
                    compRes=false;
                    return ii+L;
                } else
                {
                    compRes=true;
                    return ii+L;
                };
            };
        };
        return N;
    } else if (!dirR && dirG) {
        const char* s  = s2[1] + ((int64) S - (int64) L);
        g += SAstr + L;
        for (ii=0; (uint64) ii < N-L; ii++)
        {
            if (s[-ii]!=g[ii])
            {
                if (s[-ii]>g[ii]) {
                    compRes=true;
                    return ii+L;

                } else
                {
                    compRes=false;
                    return ii+L;
                };
            };
        };
        return N;
    } else {
        const char* s  = s2[0] + ((int64) S - (int64) L);
        g += (int64) (mapGen.nGenome-1-SAstr) - (int64) L; // can be -1: signed, not a wrapped unsigned offset
        for (ii=0; (uint64) ii < N-L; ii++)
        {
            if (s[-ii]!=g[-ii])
            {
                if (s[-ii]>g[-ii] || g[-ii]>3)
                {
                    compRes=false;
                    return ii+L;
                } else
                {
                    compRes=true;
                    return ii+L;
                };
            };
        };
        return N;
    };
};

uint64 findMultRange(const SeedIndexView &mapGen, uint64 i3, uint64 L3, uint64 i1, uint64 L1, uint64 i1a, uint64 L1a, uint64 i1b, uint64 L1b, const char* const* s, bool dirR, uint64 S)
{
    #ifdef STAR_CAPTURE_SEEDS
    if(auto* w=seedTrace::worker()) ++w->ranges;
    #endif

    bool compRes;

    if (L1<L3) {
        L1b=L1; i1b=i1; i1a=i3;
    }
    else {
        if (L1a<L1) {
            L1b=L1a; i1b=i1a; i1a=i1;
        };
    };
    while ( (i1b+1<i1a)|(i1b>i1a+1) ) {
        uint64 i1c=medianUint2(i1a,i1b);
        uint64 L1c=compareSeqToGenome(mapGen,s,S,L3,L1b,i1c,dirR,compRes);
        if (L1c==L3) {
            i1a=i1c;
        }
        else {
            i1b=i1c;L1b=L1c;
        };
    };
    return i1a;
};

#ifdef STAR_SEED_HINT_REPLAY
template<bool UseHint>
uint64 maxMappableLengthCore(const SeedIndexView &mapGen, const char* const* s, uint64 S, uint64 N, uint64 i1, uint64 i2,
                           bool dirR, uint64& L, uint64* indStartEnd, uint64 preferredProbe)
#else
uint64 maxMappableLength(const SeedIndexView &mapGen, const char* const* s, uint64 S, uint64 N, uint64 i1, uint64 i2, bool dirR, uint64& L, uint64* indStartEnd)
#endif
{
    #ifdef STAR_CAPTURE_SEEDS
    seedTrace::Timer diagnostic(&seedTrace::Worker::extensionNs);
    #endif

    bool compRes;

    uint64 L1,L2,i3,L3,L1a,L1b,L2a,L2b,i1a,i1b,i2a,i2b;

    L1=compareSeqToGenome(mapGen,s,S,N,L,i1,dirR,compRes);
    L2=compareSeqToGenome(mapGen,s,S,N,L,i2,dirR,compRes);

    L= min(L1,L2);

    L1a=L1;L1b=L1;i1a=i1;i1b=i1;
    L2a=L2;L2b=L2;i2a=i2;i2b=i2;


    i3=i1;L3=L1;
    while (i1+1<i2) {
        #ifdef STAR_SEED_HINT_REPLAY
        if constexpr (UseHint) {
            // A hint chooses a probe, never a bound. All suffixes remain eligible
            // until the existing exact comparator selects the next half-range.
            i3=preferredProbe>i1 && preferredProbe<i2 ? preferredProbe : medianUint2(i1,i2);
            preferredProbe=~0ULL;
        } else
        #endif
        i3=medianUint2(i1,i2);
        L3=compareSeqToGenome(mapGen,s,S,N,L,i3,dirR,compRes);

        if (L3==N) break;

        if (compRes) {
            if (L3>L1) {
               L1b=L1a; L1a=L1; i1b=i1a; i1a=i1;
            };
            i1=i3;L1=L3;
        }
        else {
            if (L3>L2) {
               L2b=L2a; L2a=L2; i2b=i2a; i2a=i2;
            };
            i2=i3;L2=L3;
        };
        L= min(L1,L2);

    };

    if (L3<N) {
        if (L1>L2) {
            i3=i1;L3=L1;
        } else {
            i3=i2;L3=L2;
        };
    };

    i1=findMultRange(mapGen,i3,L3,i1,L1,i1a,L1a,i1b,L1b,s,dirR,S);
    i2=findMultRange(mapGen,i3,L3,i2,L2,i2a,L2a,i2b,L2b,s,dirR,S);

    L=L3;
    indStartEnd[0]=i1;
    indStartEnd[1]=i2;

    return i2-i1+1;
};


#ifdef STAR_SEED_HINT_REPLAY
uint64 maxMappableLength(const SeedIndexView &mapGen, const char* const* s, uint64 S, uint64 N, uint64 i1, uint64 i2,
                      bool dirR, uint64& L, uint64* indStartEnd) {
    return maxMappableLengthCore<false>(mapGen,s,S,N,i1,i2,dirR,L,indStartEnd,~0ULL);
}
uint64 maxMappableLengthHint(const SeedIndexView &mapGen, const char* const* s, uint64 S, uint64 N, uint64 i1, uint64 i2,
                          bool dirR, uint64& L, uint64* indStartEnd,uint64 preferredProbe) {
    return maxMappableLengthCore<true>(mapGen,s,S,N,i1,i2,dirR,L,indStartEnd,preferredProbe);
}
#endif

int compareRefEnds (const SeedIndexView &mapGen, uint64 SAstr, uint64 gInsert, bool strG, bool strR)
{
    if ( strG)
    {
       return strR ? (SAstr < gInsert ? 1:-1) : 1;
    } else
    {
       return strR ? -1 : ( gInsert==(uint64) -1 ? -1 : ( SAstr < mapGen.nGenome-gInsert ? 1:-1) );
    };
};

uint64 compareSeqToGenome1(const SeedIndexView &mapGen, const char* const* s2, uint64 S, uint64 N, uint64 L, uint64 iSA, bool dirR, uint64 gInsert, int & compRes)
{

    int64 ii;

    uint64 SAstr=mapGen.SA[iSA];
    bool dirG = (SAstr>>mapGen.GstrandBit) == 0;
    SAstr &= mapGen.GstrandMask;
    const char *g=mapGen.G;

    if (dirG) {
        const char* s  = s2[0] + S + L;
        g += SAstr + L;
        for (ii=0;(uint64) ii < N-L; ii++)
        {
            if (s[ii]!=g[ii])
            {
                if (s[ii]>g[ii])
                {
                    compRes=1;
                    return ii+L;
                } else
                {
                    compRes=-1;
                    return ii+L;
                };
            } else if (s[ii]==GENOME_spacingChar)
            {
                compRes=compareRefEnds (mapGen, SAstr, gInsert, dirG, dirR);
                return ii+L;
            };
        };
        return N;
    }
    else
    {
        const char* s  = s2[1] + S + L;
        g += (int64) (mapGen.nGenome-1-SAstr) - (int64) L; // can be -1: signed, not a wrapped unsigned offset
        for (ii=0; (uint64) ii < N-L; ii++)
        {
            if (s[ii]!=g[-ii])
            {
                char s1=s[ii],g1=g[-ii];
                if (s1<4) s1=3-s1;
                if (g1<4) g1=3-g1;
                if (s1>g1) {
                    compRes=1;
                    return ii+L;
                } else
                {
                    compRes=-1;
                    return ii+L;
                };
                break;
            } else if (s[ii]==GENOME_spacingChar)
            {
                compRes=compareRefEnds (mapGen, SAstr, gInsert, dirG, dirR);
                return ii+L;
            };
        };
        return N;
    };
};


uint64 suffixArraySearch1(const SeedIndexView &mapGen, const char* const* s, uint64 S, uint64 N, uint64 gInsert, bool strR, uint64 i1, uint64 i2, uint64 L)
{

    int compRes;

    uint64 L1=compareSeqToGenome1(mapGen,s,S,N,L,i1,strR,gInsert,compRes);
    if (compRes<0)
    {
        L=L1;
        return 0;
    };

    uint64 L2=compareSeqToGenome1(mapGen, s,S,N,L,i2,strR,gInsert,compRes);
    if (compRes>0)
    {
        L=L2;
        return (uint64) -2;
    };

    L=min(L1,L2);

    uint64 i3=i1,L3=L1;
    while (i1+1<i2) {
        i3=medianUint2(i1,i2);
        L3=compareSeqToGenome1(mapGen,s,S,N,L,i3,strR,gInsert,compRes);
        if (L3==N) {
            L=N;
            return i3;
        };

        if (compRes>0)
        {
            i1=i3;L1=L3;
        } else if (compRes<0)
        {
            i2=i3;L2=L3;
        }
        L= min(L1,L2);
    };
    return i2;
};

uint64 funCalcSAiFromSA(char* gSeq, PackedArray& gSA, const SeedIndexView &mapGen, uint64 iSA, int L, int & iL4)
{
    uint64 SAstr=gSA[iSA];
    bool dirG = (SAstr>>mapGen.GstrandBit) == 0;
    SAstr &= mapGen.GstrandMask;
    iL4=-1;
    uint64 saind=0;
    if (dirG)
    {
#if defined(STAR_UINT128_STRUCT) || STAR_BIG_ENDIAN
        // No native 128-bit int (MSVC) or big-endian host: read the genome byte
        // stream directly, which is correct regardless of host byte order.
        const char *gPtr = gSeq + SAstr;
        for (int ii=0; ii<L; ii++)
        {
            char g2 = gPtr[ii];
#else
        uint128 g1;
        std::memcpy(&g1, gSeq+SAstr, sizeof(g1));
        for (int ii=0; ii<L; ii++)
        {
            char g2=(char) g1;
#endif
            if (g2>3)
            {
                iL4=ii;
                saind <<= 2*(L-ii);
                return saind;
            };
            saind=saind<<2;
            saind+=g2;
#if !defined(STAR_UINT128_STRUCT) && !STAR_BIG_ENDIAN
            g1=g1>>8;
#endif
        };
        return saind;
    } else
    {
#if defined(STAR_UINT128_STRUCT) || STAR_BIG_ENDIAN
        const char *gPtr = gSeq + mapGen.nGenome - SAstr - 16;
        for (int ii=0; ii<L; ii++)
        {
            char g2 = gPtr[15-ii];
#else
        uint128 g1;
        std::memcpy(&g1, gSeq+mapGen.nGenome-SAstr-16, sizeof(g1));
        for (int ii=0; ii<L; ii++)
        {
            char g2=(char) (g1>>(8*(15-ii)));
#endif
            if (g2>3)
            {
                iL4=ii;
                saind <<= 2*(L-ii);
                return saind;
            };
            saind=saind<<2;
            saind+=3-g2;
        };
        return saind;
    };

};

int64 funCalcSAi(char *G, uint64 iL)
{
    int64 ind1=0;
    for (uint64 iL1=0;iL1<=iL;iL1++) {
        uint64 g=(uint64) G[iL1];
        if (g>3) {
            return -ind1;
        } else {
            ind1 <<= 2;
            ind1 += g;
        };
   };
   return ind1;
};
