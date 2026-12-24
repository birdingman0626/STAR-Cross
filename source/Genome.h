#ifndef H_Genome
#define H_Genome

#include "IncludeDefine.h"
#include "Parameters.h"
#include "PackedArray.h"
#include "SeedIndexView.h"
#include "SharedMemory.h"
#include "Variation.h"
#include "SuperTranscriptome.h"

class GTF;

class Genome {
private:
    key_t shmKey;
    char *shmStart;
    uint64 OpenStream(std::string name, std::ifstream & stream, uint64 size);
    void HandleSharedMemoryException(const SharedMemoryException & exc, uint64 shmSize);
    std::unique_ptr<char[]> sequenceStorage;
    std::unique_ptr<SharedMemory> sharedMemoryStorage;
    // Insertion snapshots can still borrow the old bin table after a refill.
    std::vector<std::unique_ptr<uint64[]>> chromosomeBinStorage;
    std::vector<std::unique_ptr<uint64[]>> suffixIndexStartStorage;
    struct JunctionStorage {
        std::unique_ptr<uint64[]> donor, acceptor, start, end;
        std::unique_ptr<uint8[]> motif, shiftLeft, shiftRight, strand;
    };
    std::vector<std::unique_ptr<JunctionStorage>> junctionStorage;
    std::unique_ptr<Variation> variationStorage;
    std::unique_ptr<SuperTranscriptome> superTranscriptomeStorage;
    std::unique_ptr<Genome> outputGenomeStorage;

    struct SAsortPlan;
    struct SAsortProfile;
    void checkGenerateParameters();
    void defineSuffixArray(uint64 sjdbLociN);
    void sortSuffixArray();
    void planSAchunks(SAsortPlan &plan);
    void chooseSAchunkStorage(SAsortPlan &plan);
    void logSAsortPlan(const SAsortPlan &plan);
    void sortSAchunkBatch(SAsortPlan &plan, SAsortProfile &prof, uint64 iChunkBatch, uint64 iChunkBatchNext, uint64 saBatchN);
    void collectSAsortRanges(const SAsortPlan &plan, SAsortProfile &prof, uint64 *saBatch, const std::vector<uint64> &saPrefStart, uint64 batchPrefStart,
                             std::vector<uint64*> &saSortRange, std::vector<uint64> &saSortRangeN, std::vector<char> &saSortRangeSkipFirstWord);
    void sortSAchunksSeparately(SAsortPlan &plan, SAsortProfile &prof);
    void finishSAchunk(const SAsortPlan &plan, uint64 *saChunk, uint64 iChunk);
    void packSuffixArray(SAsortPlan &plan);
    void writeGenomeIndex();

    void readGenomeParameters(Parameters &P1);
    void defineIndexBits();
    void attachSharedGenome(uint64 shmSize, uint64 L, uint64 *&shmNG, uint64 *&shmNSA);
    void allocatePrivateGenome(uint64 L);
    void readIndexFiles(std::ifstream &GenomeIn, std::ifstream &SAin, std::ifstream &SAiIn, uint64 SAiInBytes, uint64 L, uint64 K);
    void adjustWindowParameters();
    void loadOutputGenome(Parameters &P1);
public:
    operator SeedIndexView() const {
        return {G,SA,nGenome,GstrandBit,GstrandMask,nSA};
    }
    Parameters &P;
    ParametersGenome &pGe;
    SharedMemory *sharedMemory;

    enum {exT,exS,exE,exG,exL};
     
    char *G=nullptr, *G1=nullptr;
    uint64 nGenome=0, nG1alloc=0;
    PackedArray SA,SAinsert,SApass1,SApass2;
    PackedArray SAi;
    Variation *Var=nullptr;

    uint64 nGenomeInsert=0, nGenomePass1=0, nGenomePass2=0, nSAinsert=0, nSApass1=0, nSApass2=0;


    std::vector <uint64> chrStart, chrLength, chrLengthAll;
    uint64 genomeChrBinNbases=0, chrBinN=0, *chrBin=nullptr;
    std::vector <std::string> chrName, chrNameAll;
    std::map <std::string,uint64> chrNameIndex;

    uint64 *genomeSAindexStart=nullptr;

    uint64 nSA=0, nSAbyte=0, nChrReal=0;
    uint64 nGenome2=0, nSA2=0, nSAbyte2=0, nChrReal2=0;
    uint64 nSAi=0;
    unsigned char GstrandBit=0, SAiMarkNbit=0, SAiMarkAbsentBit=0;
    uint64 GstrandMask=0, SAiMarkAbsentMask=0, SAiMarkAbsentMaskC=0, SAiMarkNmask=0, SAiMarkNmaskC=0;

    uint64 sjdbOverhang, sjdbLength;
    uint64 sjChrStart=0,sjdbN=0;
    uint64 sjGstart=0;
    uint64 *sjDstart=nullptr,*sjAstart=nullptr,*sjStr=nullptr, *sjdbStart=nullptr, *sjdbEnd=nullptr;
    uint8 *sjdbMotif=nullptr;
    uint8 *sjdbShiftLeft=nullptr, *sjdbShiftRight=nullptr;
    uint8 *sjdbStrand=nullptr;

    uint64 genomeInsertL=0;
    uint64 genomeInsertChrIndFirst=0;

    SuperTranscriptome *superTr=nullptr;

    Genome (Parameters &P, ParametersGenome &pGe);
    // A snapshot borrows allocations; it must not outlive or release its source.
    enum class Snapshot { Borrowed };
    Genome(const Genome& source, Snapshot);
    Genome(const Genome&) = delete;
    Genome& operator=(const Genome&) = delete;
    ~Genome() = default;
    void releaseSharedMemory(); // call before destroying Parameters' log streams

    void freeMemory();
    void genomeLoad();
    void genomeOutLoad();
    void chrBinFill();
    void initializeVariation(bool enabled);
    void allocateSAindexStarts(uint64 count);
    void allocateJunctionAnnotations(uint64 count);
    void allocateJunctionCoordinates(uint64 count);
    void chrInfoLoad();
    [[nodiscard]] std::unique_ptr<char[]> genomeSequenceAllocate(uint64 nGenomeIn, uint64 &nG1allocOut, char*& Gout, char*& G1out);
    void loadSJDB(std::string &genDir);

    void insertSequences();

    void genomeGenerate();
    void writeChrInfo(const std::string dirOut);
    void concatenateChromosomes(const std::vector<std::vector<uint8>> &vecSeq, const std::vector<std::string> &vecName, const uint64 padBin);
    void writeGenomeSequence(const std::string dirOut);
    
    struct {
        bool convYes;
        bool gapsAreJunctions;
        Genome *g;
        std::string convFile;
        std::vector<std::array<uint64,3>> convBlocks;
        uint64 nMinusStrandOffset;
    } genomeOut{};
    
    typedef struct {
        uint64 pos;
        int32 len;
        std::array<std::string,2> seq;
    } VariantInfo;
    
    void transformGenome(GTF *gtf) ;
    void transformChrLenStart(std::map<std::string,std::vector<VariantInfo>> &vcfVariants, std::vector<uint64> &chrStart1, std::vector<uint64> &chrLength1);
    void transformGandBlocks(std::map<std::string,std::vector<VariantInfo>> &vcfVariants, std::vector<uint64> &chrStart1, std::vector<uint64> &chrLength1, std::vector<std::array<uint64,3>> &transformBlocks, char *Gnew);
    void transformBlocksWrite(std::vector<std::array<uint64,3>> &transformBlocks);
    void transformExonLoci(std::vector<std::array<uint64,exL>> &exonLoci, std::vector<std::array<uint64,3>> &transformBlocks);
};
#endif
