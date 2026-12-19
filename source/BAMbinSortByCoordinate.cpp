#include "BAMbinSortByCoordinate.h"
#include "ErrorWarning.h"
#include "serviceFuns.cpp"
#include "BAMfunctions.h"
#include "unaligned.h"
#include "bamEndian.h"
#include "SequenceFuns.h"
#include "uninitArray.h"
#include <algorithm>
#include <cstdio>
#include <memory>
#include <queue>
#include <vector>
using namespace std;
void BAMbinSortByCoordinate(uint32 iBin, uint64 binN, uint64 binS, uint64 nThreads, string dirBAMsort, Parameters &P, Genome &genome, Solo &solo) {

    if (binS==0) return; //nothing to do for empty bins
    //allocate arrays
    auto bamInStorage=makeUninitArray<char>(binS+1);
    auto startPosStorage=makeUninitArray<uint64>(binN*3);
    char *bamIn=bamInStorage.get();
    uint64 *startPos=startPosStorage.get();

    uint64 bamInBytes=0;
    //load all aligns
    for (uint64 it=0; it<nThreads; it++) {
        string bamInFile=dirBAMsort+to_string(it)+"/"+to_string((uint64) iBin);
        ifstream bamInStream;
        bamInStream.open(bamInFile.c_str(),std::ios::binary | std::ios::ate);//open at the end to get file size
        int64 s1=bamInStream.tellg();
        if (s1>0)         {
            bamInStream.seekg(std::ios::beg);
            bamInStream.read(bamIn+bamInBytes,s1);//read the whole file
        } else if (s1<0) {
            ostringstream errOut;
            errOut << "EXITING because of FATAL ERROR: failed reading from temporary file: " << dirBAMsort+to_string(it)+"/"+to_string((uint64) iBin);
            exitWithError(errOut.str(),std::cerr, P.inOut->logMain, 1, P);
        };
        bamInBytes += bamInStream.gcount();
        bamInStream.close();
        remove(bamInFile.c_str());
    };
    if (bamInBytes!=binS) {
        ostringstream errOut;
        errOut << "EXITING because of FATAL ERROR: number of bytes expected from the BAM bin does not agree with the actual size on disk: ";
        errOut << "Expected bin size=" <<binS <<" ; size on disk="<< bamInBytes <<" ; bin number="<< iBin <<"\n";
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, 1, P);
    };

    //extract coordinates

    for (uint64 ib=0,ia=0;ia<binN;ia++) {
        uint32 bamIn32[3];
        std::memcpy(bamIn32, bamIn+ib, sizeof(bamIn32));
        startPos[ia*3]  =( ((uint64) bamIn32[1]) << 32) | ( (uint64)bamIn32[2] );
        startPos[ia*3+2]=ib;
        ib+=bamIn32[0]+sizeof(uint32);//note that size of the BAM record does not include the size record itself
        startPos[ia*3+1]=loadUnaligned<uint64>(bamIn+ib); //read order
        ib+=sizeof(uint64);
    };

    //sort
    qsort((void*) startPos, binN, sizeof(uint64)*3, funCompareArrays<uint64,3>);

    BGZF *bgzfBin;
    bgzfBin=bgzf_open((dirBAMsort+"/b"+to_string((uint64) iBin)).c_str(),("w"+to_string((long long) P.output.bamCompression)).c_str());
    if (bgzfBin==NULL) {
        ostringstream errOut;
        errOut <<"EXITING because of fatal ERROR: could not open temporary bam file: " << dirBAMsort+"/b"+to_string((uint64) iBin) << "\n";
        errOut <<"SOLUTION: check that the disk is not full, increase the max number of open files with Linux command ulimit -n before running STAR";
        exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_FILE_OPEN, P);
    };

    if (!outBAMwriteHeader(bgzfBin,P.samHeaderSortedCoord,genome.chrNameAll,genome.chrLengthAll))
        exitBAMwriteError("temporary sorted BAM file " + dirBAMsort+"/b"+to_string((uint64) iBin), P);
    //send ordered aligns to bgzf one-by-one
    char bam1[BAM_ATTR_MaxSize];//temp array
    for (uint64 ia=0;ia<binN;ia++) {
        char* bam0=bamIn+startPos[ia*3+2];
        uint32 size0=loadUnaligned<uint32>(bam0)+sizeof(uint32);
        
        if (solo.pSolo.samAttrYes)
            solo.soloFeat[solo.pSolo.featureInd[solo.pSolo.samAttrFeature]]->addBAMtags(bam0,size0,bam1);
        
        if (bamWriteNativeRecords(bgzfBin, bam0, size0) != size0)
            exitWithError("EXITING: sorted BAM output write error", std::cerr, P.inOut->logMain, EXIT_CODE_FILE_WRITE, P);
    };

    const int flushStatus=bgzf_flush(bgzfBin);
    const int closeStatus=bgzf_close(bgzfBin);
    if (flushStatus!=0 || closeStatus!=0)
        exitBAMwriteError("temporary sorted BAM file " + dirBAMsort+"/b"+to_string((uint64) iBin), P);
};

// External merge sort of one bin (--outBAMsortingMethod External). Structure
// after rustar-aligner's CoordinateSorter (src/io/bam.rs, MIT, scverse): fill a
// bounded buffer, sort it and spill it as a run, then k-way merge at most 64
// runs at a time.
//
// The in-memory sort orders a bin by (start, iRead, offset of the record in the
// thread files concatenated in thread order). The offset is unique, so this is a
// total order and the output does not depend on how the work is split. Each run
// entry carries that offset, so runs and merges use exactly the same order.
//
// Run entry: [uint32 size][size bytes][uint64 iRead][uint64 offset]
namespace {

constexpr size_t sortMergeFanIn = 64;

struct SortKey {
    uint64 start, iRead, offset;
    bool operator<(const SortKey &o) const {
        if (start != o.start) return start < o.start;
        if (iRead != o.iRead) return iRead < o.iRead;
        return offset < o.offset;
    }
};

// start = refID<<32 | pos, as in BAMbinSortByCoordinate; rec points at the size field
inline uint64 recordStart(const char *rec) {
    uint32 v[3];
    std::memcpy(v, rec, sizeof(v));
    return (((uint64) v[1]) << 32) | (uint64) v[2];
}

[[noreturn]] void sortFileError(const string &what, const string &path, int code, Parameters &P) {
    exitWithError("EXITING because of fatal ERROR: " + what + ": " + path
                  + "\nSOLUTION: check that the disk is not full and the temporary directory is writable",
                  std::cerr, P.inOut->logMain, code, P);
}

struct FileCloser { void operator()(FILE *f) const { if (f) fclose(f); } };
using FilePtr = std::unique_ptr<FILE, FileCloser>;

FilePtr openSortFile(const string &path, const char *mode, Parameters &P) {
    FilePtr f(fopen(path.c_str(), mode));
    if (!f) sortFileError("could not open temporary BAM sorting file", path, EXIT_CODE_FILE_OPEN, P);
    return f;
}

void closeWritten(FilePtr &f, const string &path, Parameters &P) {
    FILE *raw = f.release();
    if (fflush(raw) != 0 || ferror(raw)) {
        fclose(raw);
        sortFileError("could not write temporary BAM sorting file", path, EXIT_CODE_FILE_WRITE, P);
    }
    if (fclose(raw) != 0) sortFileError("could not write temporary BAM sorting file", path, EXIT_CODE_FILE_WRITE, P);
}

// Sequential reader of one run file
class RunReader {
public:
    RunReader(const string &path, size_t bufBytes, Parameters &P) : path_(path), P_(P), buf_(bufBytes) {
        f_ = openSortFile(path, "rb", P);
    }
    // Loads the next entry; false at the end of the run.
    bool next() {
        pos_ += entryBytes_;
        entryBytes_ = 0;
        if (!fill(sizeof(uint32))) return false;
        const uint32 size = loadUnaligned<uint32>(buf_.data() + pos_);
        const size_t need = sizeof(uint32) + size + 2 * sizeof(uint64);
        if (!fill(need)) truncated();
        entryBytes_ = need;
        const char *e = entry();
        key_ = {recordStart(e), loadUnaligned<uint64>(e + sizeof(uint32) + size),
                loadUnaligned<uint64>(e + sizeof(uint32) + size + sizeof(uint64))};
        return true;
    }
    char *entry() { return buf_.data() + pos_; }
    size_t entryBytes() const { return entryBytes_; }
    const SortKey &key() const { return key_; }
    const string &path() const { return path_; }
    void close() { f_.reset(); }

private:
    // Makes need bytes available at pos_; false only at a clean end of file.
    bool fill(size_t need) {
        if (end_ - pos_ >= need) return true;
        std::memmove(buf_.data(), buf_.data() + pos_, end_ - pos_);
        end_ -= pos_;
        pos_ = 0;
        if (buf_.size() < need) buf_.resize(need);
        end_ += fread(buf_.data() + end_, 1, buf_.size() - end_, f_.get());
        if (ferror(f_.get())) sortFileError("could not read temporary BAM sorting file", path_, EXIT_CODE_INCONSISTENT_DATA, P_);
        if (end_ >= need) return true;
        if (end_ == 0) return false;
        truncated();
    }
    [[noreturn]] void truncated() { sortFileError("truncated temporary BAM sorting file", path_, EXIT_CODE_INCONSISTENT_DATA, P_); }

    string path_;
    Parameters &P_;
    std::vector<char> buf_;
    FilePtr f_;
    size_t pos_ = 0, end_ = 0, entryBytes_ = 0;
    SortKey key_ {};
};

// Merges runs in key order; emit(entry, entryBytes) gets each entry.
template <typename Emit>
void mergeRuns(const vector<string> &runs, size_t bufBytes, Parameters &P, Emit emit) {
    vector<std::unique_ptr<RunReader>> readers;
    for (const string &r : runs) readers.push_back(std::make_unique<RunReader>(r, bufBytes, P));
    auto later = [&readers](size_t a, size_t b) { return readers[b]->key() < readers[a]->key(); };
    std::priority_queue<size_t, vector<size_t>, decltype(later)> heap(later);
    for (size_t i = 0; i < readers.size(); i++)
        if (readers[i]->next()) heap.push(i);
    while (!heap.empty()) {
        const size_t i = heap.top();
        heap.pop();
        emit(readers[i]->entry(), readers[i]->entryBytes());
        if (readers[i]->next()) heap.push(i);
    }
    for (auto &r : readers) {
        r->close();
        remove(r->path().c_str());
    }
}

} // namespace

void BAMbinSortByCoordinateExternal(uint32 iBin, uint64 binN, uint64 binS, uint64 nThreads, string dirBAMsort, Parameters &P, Genome &genome, Solo &solo, uint64 memBytes) {
    if (binS==0) return;
    const string binName = to_string((uint64) iBin);
    const string runPrefix = dirBAMsort + "/r" + binName + "_";
    vector<string> runs;

    // Phase 1: records grow from the front of the buffer, keys from the back.
    // memBytes counts both, as the in-memory sort's binS+24*binN does.
    {
        static constexpr uint64 keyBytes = sizeof(SortKey);
        // a whole number of key slots, so keyAt() and the fit test agree
        auto roundToKeys = [](uint64 b) { return std::max<uint64>((b + keyBytes - 1) / keyBytes, 1) * keyBytes; };
        uint64 bufBytes = roundToKeys(memBytes);
        auto storage = makeUninitArray<char>(bufBytes);
        char *buf = storage.get();
        uint64 recEnd = 0, nKeys = 0;
        uint64 runBase = 0;  // offset of buf[0] in the concatenated thread files
        uint64 offset = 0, nRead = 0;
        auto keyAt = [&](uint64 k) { return reinterpret_cast<SortKey*>(buf + (bufBytes / keyBytes - 1 - k) * keyBytes); };

        auto spill = [&]() {
            if (nKeys == 0) return;
            SortKey *keys = keyAt(nKeys - 1);
            std::sort(keys, keys + nKeys);
            const string path = runPrefix + to_string(runs.size());
            FilePtr out = openSortFile(path, "wb", P);
            setvbuf(out.get(), nullptr, _IOFBF, 1 << 22);
            for (uint64 k = 0; k < nKeys; k++) {
                const char *rec = buf + (keys[k].offset - runBase);
                const size_t recBytes = sizeof(uint32) + loadUnaligned<uint32>(rec) + sizeof(uint64);
                if (fwrite(rec, 1, recBytes, out.get()) != recBytes
                    || fwrite(&keys[k].offset, sizeof(uint64), 1, out.get()) != 1)
                    sortFileError("could not write temporary BAM sorting file", path, EXIT_CODE_FILE_WRITE, P);
            }
            closeWritten(out, path, P);
            runs.push_back(path);
            runBase += recEnd;
            recEnd = 0;
            nKeys = 0;
        };

        for (uint64 it=0; it<nThreads; it++) {
            const string inPath = dirBAMsort + to_string(it) + "/" + binName;
            {
                FilePtr in = openSortFile(inPath, "rb", P);
                setvbuf(in.get(), nullptr, _IOFBF, 1 << 22);
                uint32 size;
                while (fread(&size, sizeof(size), 1, in.get()) == 1) {
                    const uint64 recBytes = sizeof(uint32) + (uint64) size + sizeof(uint64);
                    if (recEnd + recBytes + (nKeys + 1) * keyBytes > bufBytes) spill();
                    if (recBytes + keyBytes > bufBytes) {//one record larger than the buffer: grow it
                        bufBytes = roundToKeys(recBytes + keyBytes);
                        storage = makeUninitArray<char>(bufBytes);
                        buf = storage.get();
                    }
                    char *rec = buf + recEnd;
                    std::memcpy(rec, &size, sizeof(size));
                    if (fread(rec + sizeof(uint32), 1, recBytes - sizeof(uint32), in.get()) != recBytes - sizeof(uint32))
                        sortFileError("truncated temporary BAM bin file", inPath, EXIT_CODE_INCONSISTENT_DATA, P);
                    *keyAt(nKeys) = {recordStart(rec), loadUnaligned<uint64>(rec + sizeof(uint32) + size), offset};
                    nKeys++;
                    recEnd += recBytes;
                    offset += recBytes;
                    nRead++;
                }
                if (ferror(in.get())) sortFileError("could not read temporary BAM bin file", inPath, EXIT_CODE_INCONSISTENT_DATA, P);
            }
            remove(inPath.c_str());
        }
        spill();
        if (offset != binS || nRead != binN) {
            ostringstream errOut;
            errOut << "EXITING because of FATAL ERROR: number of bytes expected from the BAM bin does not agree with the actual size on disk: ";
            errOut << "Expected bin size=" << binS << " ; size on disk=" << offset << " ; records expected=" << binN << " ; read=" << nRead << " ; bin number=" << iBin << "\n";
            exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_INCONSISTENT_DATA, P);
        }
    }

    // Phase 2: merge passes until at most sortMergeFanIn runs are left.
    auto readBufBytes = [memBytes](size_t nRuns) {
        return (size_t) std::clamp<uint64>(memBytes / (nRuns + 1), 1 << 16, 1 << 24);
    };
    size_t nextRun = runs.size();
    while (runs.size() > sortMergeFanIn) {
        vector<string> group(runs.begin(), runs.begin() + sortMergeFanIn);
        runs.erase(runs.begin(), runs.begin() + sortMergeFanIn);
        const string path = runPrefix + to_string(nextRun++);
        FilePtr out = openSortFile(path, "wb", P);
        setvbuf(out.get(), nullptr, _IOFBF, 1 << 22);
        mergeRuns(group, readBufBytes(group.size()), P, [&](const char *e, size_t n) {
            if (fwrite(e, 1, n, out.get()) != n)
                sortFileError("could not write temporary BAM sorting file", path, EXIT_CODE_FILE_WRITE, P);
        });
        closeWritten(out, path, P);
        runs.push_back(path);
    }

    const string binPath = dirBAMsort + "/b" + binName;
    BGZF *bgzfBin = bgzf_open(binPath.c_str(), ("w"+to_string((long long) P.output.bamCompression)).c_str());
    if (bgzfBin==NULL) {
        ostringstream errOut;
        errOut <<"EXITING because of fatal ERROR: could not open temporary bam file: " << binPath << "\n";
        errOut <<"SOLUTION: check that the disk is not full, increase the max number of open files with Linux command ulimit -n before running STAR";
        exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_FILE_OPEN, P);
    };
    if (!outBAMwriteHeader(bgzfBin,P.samHeaderSortedCoord,genome.chrNameAll,genome.chrLengthAll))
        exitBAMwriteError("temporary sorted BAM file " + binPath, P);
    char bam1[BAM_ATTR_MaxSize];
    mergeRuns(runs, readBufBytes(runs.size()), P, [&](char *e, size_t) {
        char *bam0 = e;
        uint32 size0 = loadUnaligned<uint32>(bam0) + sizeof(uint32);
        if (solo.pSolo.samAttrYes)
            solo.soloFeat[solo.pSolo.featureInd[solo.pSolo.samAttrFeature]]->addBAMtags(bam0,size0,bam1);
        if (bamWriteNativeRecords(bgzfBin, bam0, size0) != size0)
            exitWithError("EXITING: sorted BAM output write error", std::cerr, P.inOut->logMain, EXIT_CODE_FILE_WRITE, P);
    });
    const int flushStatus=bgzf_flush(bgzfBin);
    const int closeStatus=bgzf_close(bgzfBin);
    if (flushStatus!=0 || closeStatus!=0)
        exitBAMwriteError("temporary sorted BAM file " + binPath, P);
};
