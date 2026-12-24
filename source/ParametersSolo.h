#ifndef CODE_ParametersSolo
#define CODE_ParametersSolo

#include <array>
#include <unordered_map>
#include <mutex>


#include "IncludeDefine.h"
#include "SoloBarcode.h"
#include "SoloFeatureTypes.h"

class Parameters;
class ParametersSolo;

class UMIdedup {
public:
    const static uint32 tN = 6;
    std::array<std::string,tN> typeNames { {"NoDedup", "Exact", "1MM_All", "1MM_Directional", "1MM_CR", "1MM_Directional_UMItools"} };
    enum typeI : int32 { NoDedup=0, Exact=1, All=2, Directional=3, CR=4, Directional_UMItools=5 };
    
    struct {
        uint32_t N;
        std::array<bool,tN> B;
        bool &NoDedup=B[0], &Exact=B[1], &All=B[2], &Directional=B[3], &CR=B[4], &Directional_UMItools=B[5]; 
    } yes;

    struct {
        std::array<uint32_t,tN> I;
        uint32_t &NoDedup=I[0], &Exact=I[1], &All=I[2], &Directional=I[3], &CR=I[4], &Directional_UMItools=I[5];
        uint32_t main;
    } countInd;
    
    std::vector<std::string> typesIn;
    std::vector<int32> types;
    int32 typeMain;
    
    void initialize(ParametersSolo *pS);
    
};

class MultiMappers {
public:
    const static uint32 tN = 5;
    std::array<std::string,tN> typeNames { {"Unique", "Uniform", "Rescue", "PropUnique", "EM"} };
    enum typeI : int32 { Unique=0, Uniform=1, Rescue=2, PropUnique=3, EM=4 };
    
    struct {
        bool multi;
        uint32_t N;
        std::array<bool,tN> B;
        bool &Unique=B[0], &Uniform=B[1], &Rescue=B[2], &PropUnique=B[3], &EM=B[4] ;
    } yes;

    struct {
        std::array<uint32_t,tN> I;
        uint32_t &Unique=I[0], &Uniform=I[1], &Rescue=I[2], &PropUnique=I[3], &EM=I[4];
        uint32_t main;
    } countInd;
    
    std::vector<std::string> typesIn;
    std::vector<int32> types;
    int32 typeMain;
    
    void initialize(ParametersSolo *pS);
};

class ParametersSolo {
public:
    Parameters *pP;
    bool yes;

    std::string typeStr;
    enum SoloTypes : int32 {None=0, CB_UMI_Simple=1, CB_UMI_Complex=2, CB_samTagOut=3, SmartSeq=4};
    SoloTypes type;
    std::string strandStr;
    int32 strand;   
    
    uint32 barcodeRead, barcodeReadIn;
    uint32 barcodeStart, barcodeEnd;
    bool barcodeReadSeparate;
    
    uint32 cbS, cbL;
    uint32 umiS, umiL;
    uint32 bL, cbumiL;

    std::vector<std::string> cbPositionStr;
    std::string umiPositionStr;
    
    std::vector<SoloBarcode> cbV;
    SoloBarcode umiV;
    bool adapterYes;
    std::string adapterSeq;
    uint32 adapterMismatchesNmax;
    
    std::vector<std::string> samAtrrBarcodeSeq, samAtrrBarcodeQual;
    
    uint64 cbWLsize;
    bool cbWLyes;
    std::vector<std::string> soloCBwhitelist;
    std::vector <uint64> cbWL;    
    std::vector<std::string> cbWLstr;
    
    MultiMappers multiMap;
    
    std::vector<std::string> featureIn;
    std::vector<uint32> features;
    uint32 nFeatures;
    
    int32 featureFirst;
    std::array<bool,SoloFeatureTypes::N> featureYes{};
    std::array<bool,SoloFeatureTypes::N> readInfoYes;
    std::array<bool,SoloFeatureTypes::N> readIndexYes;
    std::array<bool,SoloFeatureTypes::N> readStatsYes;
    std::array<int32,SoloFeatureTypes::N> featureInd;
    
    char QSbase,QSmax;

    #ifdef MATCH_CellRanger
    double cbMinP;
    #else
    float cbMinP;
    #endif
    
    struct {
        std::vector<std::string> type;
        uint32 topCells;
        
        struct {
            double nExpectedCells;
            double maxPercentile;
            double maxMinRatio;
        } knee;
        
        struct {
            uint32 indMin, indMax;
            uint32 umiMin;
            double umiMinFracMedian;
            uint32 candMaxN;
            double FDR;
            uint32 simN;
        } eDcr;
        
    } cellFilter;
      
    struct {
        std::string typeString;
        int32 type;
        std::unordered_map<std::string,uint32> strMap;
        std::mutex *strMtx;
    } CBtype;

    struct {
        std::string type;
        bool mm1;
        bool mm1_multi;
        bool oneExact;
        bool mm1_multi_pc;
        bool mm1_multi_Nbase;
        bool EditDist_2;
    } CBmatchWL;
    
    UMIdedup umiDedup;
    
    struct {
        std::vector<std::string> type;
        bool MultiGeneUMI       = false;
        bool MultiGeneUMI_All   = false;
        bool yes                = false;
        bool MultiGeneUMI_CR    = false;
    } umiFiltering;
    
    std::string clusterCBfile;
    
    std::vector<std::string> outFileNames;    
    struct {
    	std::string featuresGeneField3;
    } outFormat;

    bool samAttrYes;
    int32 samAttrFeature;

    uint32 redistrReadsNfiles;
    
    uint32 umiMaskLow, umiMaskHigh;

    struct {
        std::string type;
        bool yes=false;
    } readStats;

    void initialize(Parameters *pPin);
    void umiSwapHalves(uint32 &umi);
    void complexWLstrings();
    void cellFiltering();

    void init_CBmatchWL();
    bool initSoloType();
    void initCBtype();
    void initBarcodeRead();
    void initStrand();
    void initFeatures();
    void initOutputDirAndMasks();
    void loadCBwhitelist();
    void initReadInfo();
    void initReadStats();
    void initUMIfiltering();
    void initMultiMappers();
};
#endif
