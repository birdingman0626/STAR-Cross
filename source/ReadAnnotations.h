#ifndef H_ReadAnnotations
#define H_ReadAnnotations

#include "IncludeDefine.h"
#include "SoloCommon.h"
#include "SoloFeatureTypes.h"

class ReadAnnotFeature {
public:
    std::set<uint32> fSet;
    std::vector<std::set<uint32>> fAlign;
    uint32 ovType;
    enum overlapTypes {none, exonic, exonicAS, exonic50p, exonic50pAS, intronic, intronicAS, intergenic, N};

    void reset() {
        fSet={}; fAlign={}; ovType = 0;
    };
};

class ReadAnnotations {
public:
            
            std::array<ReadAnnotFeature, SoloFeatureTypes::N> annotFeatures;

            std::vector<std::array<uint32,2>> transcriptConcordant;
            std::vector<int32> geneExonOverlap;
            std::array<uint32,2> geneVelocytoSimple;
            std::vector<trTypeStruct> trVelocytoType;
            
            void reset () {
                transcriptConcordant = {};
                trVelocytoType = {};
                for (auto &raf : annotFeatures)
                    raf.reset();
            };
};

#endif


