#ifndef H_SoloReadBarcode
#define H_SoloReadBarcode
#include <set>
#include "IncludeDefine.h"
#include "Parameters.h"
#include "SoloReadBarcodeStats.h"
#include "BarcodeHint.h"

class SoloReadBarcode {
private:
    Parameters &P;
    
public:
    ParametersSolo &pSolo;    

    
    uint32 homoPolymer[4];
    uint32 homoPolymerL=0;
    std::string cbSeq, umiSeq, cbQual, umiQual, bSeq, bQual;
    std::vector<std::string> bStrings;
    std::string cbSeqCorrected;
    BarcodeHint hint;
    uint64 umiB;
    int32 cbMatch;
    int32 umiCheck;
    std::string cbMatchString;
    std::vector<uint64> cbMatchInd;
    std::vector<uint32> cbReadCountExact;

    std::array<uint64,256> qualHist;
    SoloReadBarcodeStats stats;

    SoloReadBarcode(Parameters &Pin);
    void getCBandUMI(char **readSeq, char **readQual, uint64 *readLen, const std::string &readNameExtraIn, const uint32 &readFilesIndex, const char *readName);
    void addCounts(const SoloReadBarcode &rfIn);
    void addStats(const SoloReadBarcode &rfIn);
    void statsOut(std::ofstream &streamOut);
    void matchCBtoWL(std::string &cbSeq1, std::string &cbQual1, std::vector<uint64> &cbWL, int32 &cbMatch1, std::vector<uint64> &cbMatchInd1, std::string &cbMatchString1);
    bool convertCheckUMI();
    void setHomoPolymer(uint32 umiLength);
    std::string samTagValue(const std::string &attributes, const std::string &tag, const char *what, const char *option, const char *readName);
    void barcodeFromSAMtags(const std::string &readNameExtraIn, const char *readName);
    void checkBarcodeLength(const char *readName);
    bool cbUMIsimple();
    void cbSamTagOut();
    bool cbUMIcomplex();
    void addStats(const int32 cbMatch1);
    

protected:
    void readNameExtra();
};

#endif
