#ifndef CODE_ReadAlignChunk
#define CODE_ReadAlignChunk

#include "IncludeDefine.h"
#include "PhaseTimers.h"
#include "Parameters.h"
#include "ReadAlign.h"
#include "OutSJ.h"
#include "Transcriptome.h"
#include "BAMoutput.h"
#include "Quantifications.h"
#include "FixedStreamBuf.h"
#include <memory>
class SeedBatchExecutor;

void fillInputChunk(Parameters& P,char** chunkIn,std::array<uint64,MAX_N_MATES>& chunkInSizeBytesTotal,
                    std::vector<std::string>& headerExtra,bool& newFile,int iThread,bool& noReadsLeft,uint64& iChunkIn);

class ReadAlignChunk {
public:
    Parameters& P;
    ReadAlign* RA;
    PhaseSeconds<ChunkPhase> phaseSeconds;
    unsigned cpuWarmupChunks=0;
    double inputLockHeldSeconds=0;
    uint64 cpuWarmupReads=0;
    SeedBatchExecutor* seedBatch=nullptr;
    std::shared_ptr<void> mapBuffers;

    Transcriptome *chunkTr;

    char **chunkIn;
    std::array<uint64, MAX_N_MATES> chunkInSizeBytesTotal;    
    
    char *chunkOutBAM, *chunkOutBAM1;
    OutSJ *chunkOutSJ, *chunkOutSJ1;

    std::unique_ptr<BAMoutput> chunkOutBAMcoord, chunkOutBAMunsorted, chunkOutBAMquant;
    
    FixedIStream** readInStream;
    FixedOStream*  chunkOutBAMstream;
    std::ofstream chunkOutBAMfile;
    std::string chunkOutBAMfileName;

    bool noReadsLeft;
    uint64 iChunkIn;
    uint64 iChunkOutSAM;
    int iThread;
    uint64 chunkOutBAMtotal;

    ReadAlignChunk(Parameters& Pin, Genome &genomeIn, Transcriptome *TrIn, int iChunk);
    void processChunks();
    void readChunk();
    void mapChunk();
    void chunkFstreamOpen(std::string filePrefix, int iChunk, std::fstream &fstreamOut);
    void chunkFstreamCat (std::fstream &chunkOut, std::ofstream &allOut, std::mutex *mutex); // nullptr: the caller holds the lock
    void chunkFilesCat(std::ostream *allOut, std::string filePrefix, uint64 &iC);

    Genome &mapGen;
private:
    void clipChunkMates(SeedBatchExecutor* batch);
    void flushChunkSAM(bool lastRead);
    void collapseChunkSJ(OutSJ *sj, const char *name, bool lastRead);
    void finishChunk();

    bool newFile=false;
    std::vector<std::string> headerExtra;
    std::unique_ptr<Transcriptome> transcriptomeStorage;
    std::unique_ptr<Quantifications> quantificationStorage;
    std::unique_ptr<char*[]> inputPointers;
    std::unique_ptr<FixedIStream*[]> inputStreamPointers;
    std::vector<std::unique_ptr<char[]>> inputStorage;
    std::vector<std::unique_ptr<FixedIStream>> inputStreams;
    std::unique_ptr<char[]> outputStorage;
    std::unique_ptr<FixedOStream> outputStreamStorage;
    std::unique_ptr<OutSJ> junctionStorage, filteredJunctionStorage;
    std::unique_ptr<ReadAlign> alignStorage, waspStorage, mergedStorage;
};
#endif
