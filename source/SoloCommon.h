#ifndef H_SoloCommon
#define H_SoloCommon

#include <array>
#include <unordered_map>
#include <vector>

typedef struct{
    uint64 cb; 
    uint32 umi;
} readInfoStruct;

typedef struct{
    uint32 tr; 
    uint8  type;
} trTypeStruct;

typedef uint32 uintUMI;
typedef uint64 uintCB;
typedef uint32 uintRead;

#define uintUMIbits 32
#define velocytoTypeGeneBits 4
#define velocytoTypeGeneBitShift 28
#define geneMultMark (((uint32)1)<<31)

class SoloReadFlagClass
{
public:
    bool yes=false;
    typedef uint32 typeFlag;
    typeFlag flag=0;
    enum: uint32 {cbMatch, cbPerfect, cbMMunique, cbMMmultiple, genomeU, genomeM, featureU, featureM, exonic, intronic, exonicAS, intronicAS, mito, countedU, countedM, nBits};
    const std::vector<std::string> statNames={"cbMatch", "cbPerfect", "cbMMunique", "cbMMmultiple", "genomeU", "genomeM", "featureU", "featureM", "exonic", "intronic", "exonicAS", "intronicAS", "mito", "countedU", "countedM"};

    std::unordered_map < uintCB, std::array<uint64,nBits> > flagCounts;
    std::array<uint64,nBits> flagCountsNoCB={};

    void setBit(uint32 ibit) {
        flag |= ((typeFlag)1) << ibit;
    };

    typeFlag checkBit(uint32 ibit) {
        return (flag>>ibit) & ((typeFlag)1);
    };

    bool trackOrder=false;
    std::vector<uintCB> insertOrder;

    void countsAdd(uintCB cb)
    {
        auto cbInserted = flagCounts.insert({cb, {} });
        if (trackOrder && cbInserted.second)
            insertOrder.push_back(cb);
        for (uint32 ibit=0; ibit<nBits; ibit++) {
            (*cbInserted.first).second[ibit] += (uint64) checkBit(ibit);
        };
    };

    void mergeInOrder(const SoloReadFlagClass &in)
    {//adds counts of in (which tracked its order); keys are inserted in in's first-insertion order,
     //so merging per-file objects in file order builds the same map, iteration order included, as counting all files into this one
        for (auto cb: in.insertOrder) {
            auto cbInserted = flagCounts.insert({cb, {} });
            const auto &cIn = in.flagCounts.at(cb);
            for (uint32 ibit=0; ibit<nBits; ibit++)
                (*cbInserted.first).second[ibit] += cIn[ibit];
        };
        countsAddNoCBarray(in.flagCountsNoCB);
    };

    void countsAddNoCB()
    {
        for (uint32 ibit=0; ibit<nBits; ibit++)
            flagCountsNoCB[ibit] += (uint64) checkBit(ibit);
    };

    void countsAddNoCBarray(const std::array<uint64,nBits> &arrIn)
    {
        for (uint32 ibit=0; ibit<nBits; ibit++)
            flagCountsNoCB[ibit] += arrIn[ibit];
    };

};

#endif