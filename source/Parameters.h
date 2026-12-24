#ifndef PARAMETERS_DEF
#define PARAMETERS_DEF

#include "IncludeDefine.h"
#include "InOutStreams.h"
#include "ParameterInfo.h"
#include <map>
#include "TimeFunctions.h"
#ifdef _WIN32
    #include "wincompat.h"
#else
    #include <unistd.h>
    #include <signal.h>
#endif
#include "ParametersChimeric.h"
#include "ParametersSolo.h"
#include "ParametersClip.h"
#include "ParametersGenome.h"
#include "AlignFilterConfig.h"
#include "OutputConfig.h"
#include "BAMsortBins.h"
#include "NovelJunctionFilter.h"
#include <vector>
#include <array>
#include <unordered_set>

class Parameters {

    public:
        std::vector <ParameterInfoBase*> parArray, parArrayInitial;
        std::vector <std::string> parameterInputName;

        std::string commandLine, commandLineFull;

        std::string versionGenome;

        std::string sysShell;

        std::string runMode;
        std::vector<std::string> runModeIn;
        int runThreadN;
        mode_t runDirPerm;
        std::string runDirPermIn;
        int runRNGseed;
        std::string legacyIn;
        std::string gpuSjdbRemapMode;

        struct {
            std::string host;
            int    port;
            std::string metricsIn;
            bool   metrics;
        } webui;

        struct {
            int32 type;
        } runRestart;
        
        std::vector <std::string> parametersFiles;

        std::string inputBAMfile;

        char genomeNumToNT[6];
        ParametersGenome pGe, pGeOut;

        struct {
            uint64 binChrNbits, binNbits, anchorDistNbins, flankNbins, binN;
            uint64 anchorMultimapNmax;
            double readCoverageRelativeMin;
            uint64 readCoverageBasesMin;
        } win;

        int readFilesIndex;

        uint64 readMapNumber;
        uint64 iReadAll;
        uint64 readNmates, readNends;
        std::string readMatesLengthsIn;
        uint32 readQualityScoreBase;

        std::vector <std::string> readNameSeparator;
        std::vector <char> readNameSeparatorChar;

        std::string outSAMreadID;
        bool outSAMreadIDnumber;
        
        struct {
            std::vector <std::string> type;
            int typeN;
            std::string prefix, prefixFinal;
            std::vector <std::string> in, inTmp;
            uint32 N;
            std::vector <std::vector <std::string> > names;
            std::vector <std::string> command;
            std::vector <std::string> manifest;
            std::string commandString;
            pid_t commandPID[MAX_N_MATES]{};

            std::vector<std::string> samAttrKeepIn;
            std::unordered_set<uint16_t> samAttrKeep;
            bool samAttrKeepAll, samAttrKeepNone;
        } readFiles;

        ParametersClip pClip;

        struct {
            uint64 SJoverhangMin,SJDBoverhangMin,splicedMateMapLmin;
            double splicedMateMapLminOverLmate;
            uint64 windowsPerReadNmax;
            uint64 transcriptsPerWindowNmax;
            uint64 transcriptsPerReadNmax;
            uint64 intronMin;
            uint64 intronMax;
            uint64 matesGapMax;
            std::vector <int32> SJstitchMismatchNmax;

            struct {
                std::string in;
                bool yes;
            } softClipAtReferenceEnds;

            struct {
                std::string in;
                bool ext[2][2];
            } endsType;

            struct {
                std::vector<std::string> in;
                int nBasesMax;
                bool concordantPair;
            } endsProtrude;

            struct {
                std::string in;
                bool flushRight;
            } insertionFlush;
        } align;

        struct {
            uint64 multimapNmax;
            uint64 searchLmax;
            uint64 perReadNmax;
            uint64 perWindowNmax;
            uint64 noneLociPerWindow;
            uint64 searchStartLmax;
            double searchStartLmaxOverLread;
            uint64 splitMin, mapMin;
            std::string searchBackend;
            uint64 batchSize;
        } seed;

        uint64 chunkInSizeBytes,chunkInSizeBytesArray,chunkOutBAMsizeBytes;

        std::string outFileNamePrefix, outStd;
        std::string outTmpDir, outTmpKeep;
        std::string outLogFileName;

        std::string outBAMfileCoordName, outBAMfileUnsortedName, outQuantBAMfileName;
        std::string outCRAMfileCoordName, outCRAMfileUnsortedName;
        std::string samHeader, samHeaderHD, samHeaderSortedCoord, samHeaderExtra;
        std::string outSAMmode,  outSAMorder, outSAMprimaryFlag;
        std::vector<std::string> outSAMattributes, outSAMheaderHD, outSAMheaderPG;
        std::vector<std::string> outSAMattrRGline,outSAMattrRGlineSplit,outSAMattrRG;
        OutputConfig output;
        uint64 outSAMattrIHstart;
        std::string outSAMheaderCommentFile;

        struct {
            std::string in;
            uint32 type;
        } outSAMstrandField;

        int outSAMtlen;

        struct {bool NH,HI,AS,NM,MD,nM,jM,jI,RG,XS,rB,vG,vA,vW,ha,ch,MC,CR,CY,UR,UY,CB,UB,GX,GN,gx,gn,sM,sS,sQ,cN,sF;} outSAMattrPresent, outSAMattrPresentQuant;

        std::vector <int> outSAMattrOrder, outSAMattrOrderQuant;
        std::vector <std::string> outSAMtype;
        bool outBAMunsorted, outBAMcoord, outSAMbool;
        bool outCRAMbool;
        uint32 outBAMcoordNbins;
        uint32 outBAMsortingBinsN;
        std::string outBAMsortingMethod;
        bool outBAMsortExternal=false;
        std::string outBAMsortTmpDir;

        struct {
            std::string mode;
            bool yes;
            bool markMulti;
            uint64 mate2basesN;
        } removeDuplicates;

        int outBAMsortingThreadN, outBAMsortingThreadNactual;
        SortBinStarts outBAMsortingBins;
        uint16 outSAMflagOR, outSAMflagAND;

        struct {
            std::vector <std::string> mode;
            bool yes;
            bool within;
            bool keepPairs;
        } outSAMunmapped;

        struct {
            std::vector <std::string> mode;
            bool yes;
            bool KeepOnlyAddedReferences;
            bool KeepAllAddedReferences;
        } outSAMfilter;

        struct {
            std::string mode;
            bool random;
        } outMultimapperOrder;

        struct {
            bool yes;
            uint64 NbasesMin;
            double MMp;
        } peOverlap;

        std::string outReadsUnmapped;
        int outQSconversionAdd;
        std::string outFileTmp;

        AlignFilterConfig alignFilter;

        std::string outFilterIntronMotifs,outFilterIntronStrands;
        std::string outFilterType;
        int outFilterBySJoutStage;

        struct {
            std::vector<std::string> type;
            bool yes;
        } outSJ;
        
        struct {
            std::string reads;
            std::vector <int32> countUniqueMin, countTotalMin;
            std::vector <int32> overhangMin;
            std::vector <int32> distToOtherSJmin;
            std::vector <int32> intronMaxVsReadN;
        } outSJfilter;

        std::vector <std::string> outWigType, outWigStrand, outWigNorm;
        std::string outWigReferencesPrefix;
        struct {
            bool yes;
            bool strand;
            int type;
            int format;
            int norm;
        } outWigFlags;

        struct {
            bool yes;
            bool pass2;
            uint64 pass1readsN;
            int pass1readsN_par;
            std::string dir;
            std::string pass1sjFile;
            std::string mode;
        } twoPass;

        struct {
            bool yes;
            bool pass1;
            bool pass2;
            std::string outDir;
        } sjdbInsert;

        struct {
            uint64 genomeGenerateRAM;
            std::vector<uint64> IObufferSize;
            uint64 outSAMoneReadBytes;
            uint64 outSJoneRead, outSJcollapsed;
            uint64 BAMsortRAM;
            uint64 sjdbInsertNsj;
            uint64 nreadsSoft;
        } limit;

        struct {
            intScore gap, gapNoncan, gapGCAG, gapATAC, delBase, delOpen, insBase, insOpen;
            intScore stitchSJshift;
            double genomicLengthLog2scale;
        } score;

        struct {
          bool yes=false;
          std::vector <std::string> mode;

            struct {
                bool yes=false;
                bool bamYes;
                bool indel;
                bool softClip;
                bool singleEnd;
                int bamCompression;
                std::string output;
                std::string bamPrimary;
                bool primaryByReadIndex=false;
            } trSAM;

            struct {
                bool yes=false;
                std::string outFile;
            } geCount;

            struct {
                bool yes=false;
            } geneFull;
          
            struct {
                bool yes=false;
            } geneFull_Ex50pAS;

            struct {
                bool yes=false;
            } geneFull_ExonOverIntron;

            struct {
                bool yes=false;
            } gene;
          
        } quant;

        struct {
            bool yes=false;
            bool heteroOnly=false;
            std::string vcfFile;
        } var;

        struct {
            bool yes=false;
            bool SAMtag;
            std::string outputMode;
        } wasp;

        ParametersSolo pSolo;

        ParametersChimeric pCh;

        uint64 maxNsplit;

        std::array<std::vector<uint64>,2> sjAll;
        NovelJunctionFilter sjNovel;

    InOutStreams *inOut;

    uint64 Lread;

    Parameters();
    explicit Parameters(InOutStreams& borrowedStreams);
    int readParsFromFile(std::ifstream*, std::ofstream*, int);
    int readPars();
    int scanOneLine (std::string &lineIn, int inputLevel, int inputLevelRequested);
    void scanAllLines (std::istream &streamIn, int inputLevel, int inputLevelRequested);
    void inputParameters (int argInN, char* argIn[]);
    void openReadsFiles();
    void readFilesInit();
    void closeReadsFiles();
    void readSAMheader(const std::string commandString, const std::vector<std::string> fileNames);
    void samAttributes();
    void samAttrRequiresBAM(bool attrYes, std::string attrTag);

private:
    // Pass 1 copies still borrow registered value addresses. Share registration
    // lifetime, not the values or CLI-managed streams.
    std::shared_ptr<std::vector<std::unique_ptr<ParameterInfoBase>>> parameterStorage;
    void registerParameters();
    void inputParameters_parseSources(int argInN, char* argIn[]);
    void inputParameters_runtimeSetup();
    void inputParameters_validate();
    void setupTempDirectory();
    void initWigAndDuplicates();
    void runBAMinputMode();
    void openAlignmentOutput();
    void openBAMoutput();
    void validateRunParameters();
    void validateTwoPass();
    void openReadsAndUnmappedFiles();
    void validateMapqAndWASP();
    void validateQuantification();
    void validateAlignEnds();
    void validateSjdbInsert();
    void validateReadAndAlignOptions();
    void validateBuffersAndOutSJ();
    void loadDefaultParameters();
    std::string scanInitialCommandLine(int argInN, char* argIn[]);
    void openMainLog();
    void selectStdOutStream();
    void logInitialCommandLine();
    void readParametersFiles();
    void logFinalParameters(const char *executable);
    void samAttributesReset();
    void samAttributeAdd(const std::string &attr);
    void samAttributesImplied();
    void samAttributesRequireBAM();
    void readFilesInitType();
    void readFilesInitNamesFromIn();
    void readFilesInitReadGroups();
    void readFilesInitManifest();
    void openReadsFilesPlain();
    void openReadsFilesCommand(uint64 imate);
    void writeReadsCommandScript(uint64 imate, const std::string &readsCommandFileName);
    void spawnReadsCommand(uint64 imate, const std::string &readsCommandFileName);
};
#endif
