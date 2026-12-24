#ifndef CODE_Transcriptome
#define CODE_Transcriptome

#include <set>

#include "IncludeDefine.h"
#include "Parameters.h"
#include "Transcript.h"
#include "Quantifications.h"
#include "AlignVsTranscript.h"
#include "ReadAnnotations.h"

class Transcriptome {
public:
    std::string trInfoDir;

    std::vector <std::string> trID, geID, geName, geBiotype;
    uint32 nTr=0, nGe=0;

    uint64 *trS=nullptr, *trE=nullptr, *trEmax=nullptr;

    uint32 nEx=0;
    uint16 *trExN=nullptr;
    uint32 *trExI=nullptr;
    uint8 *trStr=nullptr;
    uint32 *exSE=nullptr;
    uint32 *exLenCum=nullptr;
    uint32 *trGene=nullptr;
    uint32 *trLen=nullptr;

    struct {
       uint64 nEx;
       uint64 *s,*e, *eMax;
       uint8  *str;
       uint32 *g, *t;
    } exG{};

    struct {
        uint64 *s, *e, *eMax;
        uint8 *str;
        uint32 *g;
    } geneFull{};

    Quantifications *quants=nullptr;

    Transcriptome (Parameters &Pin, bool load=true);
    Transcriptome(const Transcriptome&) = default;
    Transcriptome& operator=(const Transcriptome&) = delete;
    uint32 quantAlign (Transcript &aG, Transcript *aTall);
    void geneCountsAddAlign(uint64 nA, Transcript **aAll, std::vector<int32> &gene1);
    void quantsAllocate();
    void quantsOutput();
    void geneFullAlignOverlap(uint64 nA, Transcript **aAll, int32 strandType, ReadAnnotFeature &annFeat);
    void geneFullAlignOverlap_ExonOverIntron(uint64 nA, Transcript **aAll, int32 strandType, ReadAnnotFeature &annFeat, ReadAnnotFeature &annFeatGeneConcordant);
    void classifyAlign(Transcript **alignG, uint64 nAlignG, ReadAnnotations &readAnnot);
    void alignExonOverlap(uint64 nA, Transcript **aAll, int32 strandType, ReadAnnotFeature &annFeat);

private:
    struct MetadataStorage {
        std::unique_ptr<uint64[]> trS, trE, trEmax;
        std::unique_ptr<uint32[]> trExI, trGene, trLen, exSE, exLenCum;
        std::unique_ptr<uint16[]> trExN;
        std::unique_ptr<uint8[]> trStr;
        std::unique_ptr<uint64[]> exonStart, exonEnd, exonEndMax, geneStart, geneEnd, geneEndMax;
        std::unique_ptr<uint8[]> exonStrand, geneStrand;
        std::unique_ptr<uint32[]> exonGene, exonTranscript, geneIndex;
    };
    std::shared_ptr<MetadataStorage> metadataStorage;
    Parameters &P;

};

#endif
