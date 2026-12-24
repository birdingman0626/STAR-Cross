#ifndef CODE_BAMoutput
#define CODE_BAMoutput

#include "IncludeDefine.h"
#include SAMTOOLS_BGZF_H
#include "Parameters.h"
#include <memory>

class BAMoutput {
public:
    BAMoutput(const BAMoutput&) = delete;
    BAMoutput& operator=(const BAMoutput&) = delete;
    BAMoutput (int iChunk, std::string tmpDir, Parameters &Pin);
    void coordOneAlign (char *bamIn, uint64 bamSize, uint64 iRead);
    void coordBins ();
    void coordFlush ();
    BAMoutput (BGZF *bgzfBAMin, Parameters &Pin);
    void unsortedOneAlign (char *bamIn, uint64 bamSize, uint64 bamSize2);
    void unsortedFlush ();
    void coordUnmappedPrepareBySJout();
    void finalize();

    uint32 nBins;
    std::unique_ptr<uint64[]> binTotalN;
    std::unique_ptr<uint64[]> binTotalBytes;
private:
    uint64 bamArraySize;
    std::unique_ptr<char[]> bamArray; //uninitialized storage; no extra full-buffer zero fill
    uint64 binSize, binSize1;
    std::unique_ptr<char*[]> binStart;
    std::unique_ptr<uint64[]> binBytes;
    uint64 binBytes1;
    std::vector<std::unique_ptr<std::ofstream>> binStream;
    BGZF *bgzfBAM=nullptr; //borrowed from Parameters; never closed by this owner
    Parameters &P;
    std::string bamDir;
    void checkStream(uint32 bin);
    void writeUnsortedBatch();
};

#endif
