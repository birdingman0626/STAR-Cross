#ifndef H_ReadAlign
#define H_ReadAlign

#include "IncludeDefine.h"
#include "PhaseTimers.h"
#include "Parameters.h"
#include "Transcript.h"
#include "Genome.h"
#include "Stats.h"
#include "OutSJ.h"
#include "Transcriptome.h"
#include "BAMoutput.h"
#include "Quantifications.h"
#include "ChimericDetection.h"
#include "SoloRead.h"
#include "ReadAnnotations.h"
#include "FastResetVector.h"
#include "SpliceGraph.h"
#include "ClipMate.h"
#include "AlignmentResultView.h"

#include <time.h>
#include <random>

struct PreparedRead;
struct SeedEmission;
struct SeedSummary;
struct SeedHitBatch;

class ReadAlign {
    public:
        ReadAlign (Parameters& Pin, Genome &genomeIn, Transcriptome *TrIn, int iChunk);
        ReadAlign(const ReadAlign&) = delete;
        ReadAlign& operator=(const ReadAlign&) = delete;
        ~ReadAlign();
        void borrowChimericJunctionStream(std::fstream* stream);
        int oneRead();
        int loadRead();
        int alignLoadedRead();
        void savePreparedRead(PreparedRead& read) const;
        void restorePreparedRead(const PreparedRead& read);

        Genome &mapGen, &genOut;

        uint64 iRead, iReadAll;
        char **Read1;

        Stats statsRA;

        std::istream* readInStream[MAX_N_MATES];
        BAMoutput *outBAMcoord, *outBAMunsorted, *outBAMquant;
        std::fstream chunkOutChimSAM, *chunkOutChimJunction, chunkOutUnmappedReadsStream[MAX_N_MATES], chunkOutFilterBySJoutFiles[MAX_N_MATES];
        OutSJ *chunkOutSJ, *chunkOutSJ1;

        std::ostream* outSAMstream;
        uint64 outBAMbytes;
        char *outBAMarray;

        uint64 outFilterMismatchNmaxTotal;
        uint64 Lread, readLength[MAX_N_MATES], readLengthOriginal[MAX_N_MATES], readLengthPair, readLengthPairOriginal;
        std::string readBarcodeSeq, readBarcodeQual;
        
        intScore maxScoreMate[MAX_N_MATES];

        uint32 readFilesIndex;
        
        std::array<std::array<uint64,256>,MAX_N_MATES> qualHist;
        
        uint64 nW;
        uint64 *nWinTr;
        Transcript trA, trA1, *trInit;
        Transcript ***trAll;
        Transcript *trArray;
        Transcript **trArrayPointer;

        uint64 nTr;
        Transcript *trMult[MAX_N_MULTMAP];
        Transcript *trBest;
        
        struct {
            bool yes;
            uint64 alN;
            Transcript **alMult;
            Transcript *alBest;
        } alignsGenOut;
        
        
        Transcript *alignTrAll;

        ReadAlign *waspRA=nullptr;
        int waspType, waspType1;

        ReadAlign *peMergeRA=nullptr;

        ChimericDetection *chimDet;
        void peOverlapChimericSEtoPE(const Transcript *seTrIn1, const Transcript *seTrIn2, Transcript *peTrOut1, Transcript *peTrOut2);

        SoloRead *soloRead;
        
        SpliceGraph *splGraph;
        
        std::vector<std::vector<ClipMate>> clipMates;

        char** outBAMoneAlign;
        uint64* outBAMoneAlignNbytes;
        int alignBAM(Transcript const &trOut, uint64 nTrOut, uint64 iTrOut, uint64 trChrStart, uint64 mateChr, uint64 mateStart, char mateStrand, int unmapType, bool *mateMap, const std::vector<int> &outSAMattrOrder, char** outBAMarrayOut, uint64* outBAMarrayN, bool transcriptomic=false);

        // Two-phase device stitching (see StitchBatch.h). Collect: stitchPieces
        // records the read's windows and alignLoadedRead stops after mapping.
        // Inject: stitchPieces takes window transcripts from the results.
        struct StitchBatch* stitchCollect=nullptr;
        const struct StitchResults* stitchInject=nullptr;
        size_t stitchInjectRead=0;
        uint64 stitchInjectedReads=0, stitchCpuReads=0;
        PhaseSeconds<AlignPhase> alignPhaseSeconds;

    private:
        struct Storage;
        std::unique_ptr<Storage> storage;
        Parameters& P;
        const std::vector<SeedEmission>* preparedSeeds=nullptr;
        const SeedSummary* preparedSeedSummary=nullptr;
        const SeedHitBatch* preparedHits=nullptr;

        Transcriptome *chunkTr;

        time_t timeStart, timeFinish;

        std::mt19937 rngMultOrder;
        std::uniform_real_distribution<double> rngUniformReal0to1;

        std::ostringstream samStreamCIGAR, samStreamSJmotif, samStreamSJintron;
        std::vector <std::string> matesCIGAR;

        intScore *scoreSeedToSeed, *scoreSeedBest;
        uint64 *scoreSeedBestInd, *seedChain, *scoreSeedBestMM;

        bool outFilterBySJoutPass;
        bool outSAMfilterPass;

        uint64 iMate;
        char readFilter;
        bool revertStrand;
        int readFileType;

        std::vector<std::string>readNameExtra;

        char dummyChar[4096];
        char** Read0;
        char** Qual0;
        char** readNameMates;
        char* readName;

        uint64 readNmates;
        uint64** splitR;
        uint64 Nsplit;

        FastResetVector<uintWinBin> winBin[2];

        uiPC *PC;
        uiWC *WC;
        uiWA **WA;

        int unmapType;

        uint64 mapMarker;
        uint64 nA, nP, nWall, nUM[2];
        uint64 *nWA, *nWAP, *WALrec, *WlastAnchor;
        bool *WAincl;

        uint64 *swWinCov, *swWinGleft, *swWinGright, *swWinRleft, *swWinRright;
        char *swT;

        struct {
            uint64 storedLmin=0, uniqLmax=0, uniqLmaxInd=0, multLmax=0, multLmaxN=0, multNmin=0, multNminL=0, multNmax=0, multNmaxL=0;
        } seedStats;
        intScore maxScore;
        bool mateMapped[2];
        
        struct {
            uint64 N, repeat, str;
            int motif;
            uint64 repeat0, repeat1, j0, j1;
            Transcript tr[MAX_N_CHIMERAS];
        } chimOld;
        bool chimRecord;

        struct {
            bool yes;
            uint64 nOv;
            uint64 ovS;
            uint64 mateStart[2];
        } peOv;
        
        ReadAnnotations readAnnot;

        #ifdef DEBUG_OutputLastRead
            ofstream lastReadStream;
        #endif

        void resetN();
        void multMapSelect();
        int mapOneRead();
        void initReadTranscript();
        void loadPreparedSeeds();
        void searchSeeds();
        void mapOneReadSpliceGraph();
        uint64 maxMappableLength2strands(uint64 pieceStart, uint64 pieceLength, uint64 iDir, uint64 iSA1, uint64 iSA2, uint64& maxL, uint64 iFrag);
        void storeAligns (uint64 iDir, uint64 Shift, uint64 Nrep, uint64 L, uint64 indStartEnd[2], uint64 iFrag);

        bool outputTranscript(Transcript *trOut, uint64 nTrOut, std::ofstream *outBED);

        uint64 outputTranscriptSAM(Transcript const &trOut, uint64 nTrOut, uint64 iTrOut, uint64 mateChr, uint64 mateStart, char mateStrand, int unmapTypeArg, bool *mateMap, std::ostream *outStream);
        void samUnmappedMates(Transcript const &trOut, int unmapTypeArg, bool *mateMap, std::ostream *outStream);
        void samCIGARandJunctions(Transcript const &trOut, uint64 iEx1, uint64 iEx2, uint64 Mate, uint64 leftMate, std::string &CIGAR, std::string &SJmotif, std::string &SJintron);
        void samTextNM_MD(Transcript const &trOut, uint64 iEx1, uint64 iEx2, uint64 &tagNM, std::string &tagMD);
        void samAttributes(Transcript const &trOut, uint64 nTrOut, uint64 iTrOut, uint64 imate, uint64 nMates, const std::string &SJmotif, const std::string &SJintron,
                           uint64 tagNM, const std::string &tagMD, std::ostream *outStream);
        //bases clipped on the left of a mate aligned to strand Str: forward mate 0 and reverse mate 1 are clipped at their 5'
        uint64 leftClip(uint64 Mate, uint64 Str) const {return clipMates[Mate][(Str==0)==(Mate==0) ? 0 : 1].clippedN;};

        uint64 outputSpliceGraphSAM(Transcript const &trOut, uint64 nTrOut, uint64 iTrOut, std::ostream *outStream);

        void samAttrNM_MD (Transcript const &trOut, uint64 iEx1, uint64 iEx2, uint64 &tagNM, std::string &tagMD);
        struct BamRecordContext;
        struct BamMateRecord;
        void bamUnmappedMate(BamRecordContext &c, BamMateRecord &m, uint64 imate);
        void bamMappedMate(BamRecordContext &c, BamMateRecord &m, uint64 imate);
        void bamMappedAttributes(BamRecordContext &c, BamMateRecord &m, uint64 imate, const std::vector<int> &outSAMattrOrder);
        bool bamAlignAttribute(int attr, BamRecordContext &c, BamMateRecord &m, uint64 imate, uint64 &tagNM, std::string &tagMD);
        bool bamSoloAttribute(int attr, BamRecordContext &c, BamMateRecord &m);
        uint64 bamWriteRecord(const BamRecordContext &c, BamMateRecord &m, uint64 imate, char *out);

        void outputTranscriptSJ(Transcript const &trOut, uint64 nTrOut, OutSJ *outStream, uint64 sjReadStartN );
        std::string outputTranscriptCIGARp(Transcript const &trOut);
        int createExtendWindowsWithAlign(uint64 a1, uint64 aStr);
        void assignAlignToWindow(uint64 a1, uint64 aLength, uint64 aStr, uint64 aNrep, uint64 aFrag, uint64 aRstart,bool aAnchor, uint64 sjA);

        void mappedFilter();
        void chimericDetection();
        bool chimericDetectionOld();
        void findChimericPartner(int &chimScoreBest, int &chimScoreNext, Transcript* &trChim1, uint64 &chimStrBest);
        bool chimericJunctionInMate(uint64 e0, uint64 e1, int &chimScoreBest);
        void chimericRepeats();
        void chimericDetectionOldOutput();
        bool chimericDetectionMult();
        void chimericDetectionPEmerged(ReadAlign &seRa);

        void transformGenome();
        void outputAlignments();
        void calcCIGAR(Transcript const &trOut, uint64 nMates, uint64 iExMate, uint64 leftMate);

        void stitchWindowSeeds (uint64 iW, uint64 iWrec, bool *WAexcl, char *R);
        void stitchPieces(char **R, uint64 LreadArg);
        bool takeInjectedTranscripts();
        void createWindowsFromAnchors(uint64 LreadArg);
        void extendWindowFlanks();
        void assignAlignsToWindows(uint64 LreadArg);
        void filterWindowsByCoverage();
        void collectStitchWindows(char **R, uint64 LreadArg);
        void stitchAllWindows(char **R, uint64 LreadArg);
        void warnTranscriptSpace();

        uint64 quantTranscriptome (Transcriptome *Tr, uint64 nAlignG, Transcript **alignG, Transcript *alignT);

        void copyRead(ReadAlign&);
        void waspMap();
        void peOverlapMergeMap();
        void peMergeMates();
        void peOverlapSEtoPE(ReadAlign &seRA);
        
        void outFilterBySJout();
        void outReadsUnmapped();
        void spliceGraphWriteSAM();
        void alignedAnnotation();
        void serializeAlignments(AlignmentResultView result);
        void recordSJ(uint64 nTrO, Transcript **trO, OutSJ *cSJ);

};

#endif


