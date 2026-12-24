#include "SoloReadBarcode.h"
#include "serviceFuns.cpp"
#include "SequenceFuns.h"
#include "ErrorWarning.h"
#include "GlobalVariables.h"
#include <chrono>
#include <thread>
using namespace std;
void SoloReadBarcode::matchCBtoWL(string &cbSeq1, string &cbQual1, vector<uint64> &cbWL, int32 &cbMatch1, vector<uint64> &cbMatchInd1, string &cbMatchString1)
{
    cbMatch1=-1;
    cbMatchString1="";
    cbMatchInd1.clear();
    uint64 cbB1;
    int64 posN=convertNuclStrToInt64(cbSeq1,cbB1);
    const BarcodeHint hint1=hint;
    hint.exact=-2;
    const bool useHint = hint1.exact!=-2 && hint1.key==cbB1 && posN==-1 && &cbWL==&pSolo.cbWL;

    if (!pSolo.cbWLyes) {
        if (posN!=-1) {
            cbMatch1=-2;
        } else {
            cbMatchInd1.push_back(cbB1);//all possible barcodes are accepted. This will overflow if CB is longer than 31b
            cbMatchString1 = to_string(cbB1);
            cbMatch1=0;
        };
        return;
    };

    if (posN==-2) {
        cbMatch1=-2;
        return;
    } else if (posN==-1) {
        int64 cbI=useHint ? hint1.exact : binarySearchExact<uint64>(cbB1,cbWL.data(),cbWL.size());
        if (cbI>=0) {
            cbMatchInd1.push_back((uint64) cbI);
            cbMatchString1 = to_string(cbMatchInd1[0]);
            cbMatch1=0;
            return;
        };
    };
    
    if (!pSolo.CBmatchWL.mm1)
        return;

    cbMatch1=0;
    if (posN>=0) {
        uint32 posNshift=2*(cbSeq1.size()-1-posN);
        bool matched = false;
        for (uint32 jj=0; jj<4; jj++) {
            uint64 cbB11=cbB1^(jj<<posNshift);
            int64 cbI1=binarySearchExact<uint64>(cbB11,cbWL.data(),cbWL.size());
            if (cbI1>=0) {
                if (!pSolo.CBmatchWL.mm1_multi_Nbase && matched) {
                    cbMatchInd1.clear();
                    cbMatch1=-3;
                    break;
                };
                matched = true;
                cbMatchInd1.push_back(cbI1);
                ++cbMatch1;
                cbMatchString1 += ' ' +to_string(cbI1) + ' ' + cbQual1[posN];
            };
        };
    } else {
        for (uint32 ii=0; ii<cbSeq1.size(); ii++) {
            for (uint32 jj=1; jj<4; jj++) {
                if (useHint && !((hint1.mask>>(3*ii+jj-1))&1))
                    continue;
                int64 cbI1=binarySearchExact<uint64>(cbB1^(jj<<(ii*2)),cbWL.data(),cbWL.size());
                if (cbI1>=0) {
                    cbMatchInd1.push_back(cbI1);
                    ++cbMatch1;
                    cbMatchString1 += ' ' +to_string(cbI1) + ' ' + cbQual1.at(cbSeq1.size()-1-ii);
                };
            };
        };
    };
    if (cbMatch1==0) {
        cbMatch1=-1;
    } else if (cbMatch1==1) {
        cbMatchString1 = to_string(cbMatchInd1[0]);
    } else if (!pSolo.CBmatchWL.mm1_multi) {
        cbMatch1=-3;
        cbMatchInd1.clear();
        cbMatchString1="";
    };
};

void SoloReadBarcode::addStats(const int32 cbMatch1)
{
    if (!pSolo.cbWLyes)
        return;
       
    switch (cbMatch1) {
        case 0:
            cbReadCountExact[cbMatchInd[0]]++;
            stats.V[stats.yesWLmatchExact]++;
            break;
        case 1:
            stats.V[stats.yesOneWLmatchWithMM]++;
            break;
        default:
            stats.V[stats.yesMultWLmatchWithMM]++;
            break;            
        case -1 :
            stats.V[stats.noNoWLmatch]++;
            break;
        case -2 :
            stats.V[stats.noNinCB]++;
            break;
        case -3 :
            stats.V[stats.noTooManyWLmatches]++;
            break;
        case -11 :            
            stats.V[stats.noNoCB]++;
            break;
        case -12 :
            stats.V[stats.noTooManyMM]++;            
            break;
        case -23:
            stats.V[stats.noNinUMI]++;
            break;
        case -24:
            stats.V[stats.noUMIhomopolymer]++;            
    };
};

bool SoloReadBarcode::convertCheckUMI()
{
    if (convertNuclStrToInt64(umiSeq,umiB)!=-1) {
        umiCheck=-23;
        return false;
    };
    if (homoPolymerL==0)
        setHomoPolymer((uint32) umiSeq.size());
    if (umiB==homoPolymer[0] || umiB==homoPolymer[1] || umiB==homoPolymer[2] || umiB==homoPolymer[3]) {
        umiCheck=-24;        
        return false;
    };
    return true;
};

void SoloReadBarcode::getCBandUMI(char **readSeq, char **readQual, uint64 *readLen, const string &readNameExtraIn, const uint32 &readFilesIndex, const char *readName)
{
    if (pSolo.type==0)
        return;

    if (pSolo.type==pSolo.SoloTypes::SmartSeq) {
        cbSeq=cbQual=cbSeqCorrected="";
        cbMatch=0;
        cbMatchInd={readFilesIndex};
        cbMatchString=to_string(cbMatchInd[0]);
        addStats(cbMatch);
        return;
    };

    cbMatch=-1;
    cbMatchString="";
    cbMatchInd.clear();

    if (P.readFiles.typeN != 10) {
        bSeq=std::string(readSeq[pSolo.barcodeRead], readLen[pSolo.barcodeRead]);
        bQual=std::string(readQual[pSolo.barcodeRead], readLen[pSolo.barcodeRead]);
    } else {
        barcodeFromSAMtags(readNameExtraIn, readName);
    };
    checkBarcodeLength(readName);

    if ( pSolo.type != pSolo.SoloTypes::CB_UMI_Simple ) {
        for (uint64 ix=0; ix<( P.pSolo.bL>0 ? P.pSolo.bL : bQual.size() ); ix++) {
            qualHist[(uint8)bQual[ix]]++;
        };
    };

    if ( pSolo.type==pSolo.SoloTypes::CB_UMI_Simple ) {
        if (!cbUMIsimple()) return;
    } else if ( pSolo.type==pSolo.SoloTypes::CB_samTagOut ) {
        cbSamTagOut();
    } else if ( pSolo.type==pSolo.SoloTypes::CB_UMI_Complex ) {
        if (!cbUMIcomplex()) return;
    };

    addStats(cbMatch);
};

string SoloReadBarcode::samTagValue(const string &attributes, const string &tag, const char *what, const char *option, const char *readName)
{
    size_t pos1 = attributes.find(tag);
    if ( pos1 == std::string::npos ) {
        ostringstream errOut;
        errOut << "EXITING because of FATAL ERROR in input read file: could not find barcode " << what << " SAM attribute "  << tag << " in read " <<readName <<"\n" ;
        errOut << "with SAM attributes: "<< attributes <<"\n";
        errOut << "SOLUTION: make sure that all reads in the input SAM/BAM have all attributes from " << option << "\n";
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
    };
    pos1 +=6;
    size_t pos2 = attributes.find('\t', pos1);
    return attributes.substr(pos1,pos2-pos1);
}

void SoloReadBarcode::barcodeFromSAMtags(const string &readNameExtraIn, const char *readName)
{
    uint32 pos1 = readNameExtraIn.find_first_not_of(" \t");
    string readNameExtraT;
    if (pos1==0) {
        readNameExtraT = '\t' + readNameExtraIn;
    } else {
        readNameExtraT = readNameExtraIn;
        readNameExtraT[pos1] = '\t';
    };

    bSeq = {};
    bStrings.clear();
    for (auto &tag: pSolo.samAtrrBarcodeSeq) {
        bStrings.push_back(samTagValue(readNameExtraT, tag, "sequence", "--soloInputSAMattrBarcodeSeq", readName));
        bSeq += bStrings.back();
    };

    bQual = {};
    if (pSolo.samAtrrBarcodeQual.size()==0) {
        bQual.resize(bSeq.size(), 'H');
    } else {
        for (auto &tag: pSolo.samAtrrBarcodeQual)
            bQual += samTagValue(readNameExtraT, tag, "qualities", "--soloInputSAMattrBarcodeQual", readName);
    };

    if (bQual.size() != bSeq.size()) {
        ostringstream errOut;
        errOut << "EXITING because of FATAL ERROR in input read file: the total length of barcode qualities is "  << bQual.size() << " not equal to the sequence length " << bSeq.size() <<"\n"  ;
        errOut << "Read ID="<< readName <<" ;  Qualities="<< bQual <<" ;  Sequence="<< bSeq << " ;  Read SAM attributes: "<< readNameExtraT <<"\n";
        errOut << "SOLUTION: make sure correct attributes are listed in --soloInputSAMattrBarcodeQual\n";
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
    };
}

void SoloReadBarcode::checkBarcodeLength(const char *readName)
{
    if ( bSeq.size() == P.pSolo.bL )
        return;
    if (P.pSolo.bL > 0) {
        ostringstream errOut;
        errOut << "EXITING because of FATAL ERROR in input read file: the total length of barcode sequence is "  << bSeq.size() << " not equal to expected " << P.pSolo.bL <<"\n" <<
                  "Read ID=" << readName <<" ;  Sequence=" << bSeq <<'\n' <<
                  "SOLUTION: check the formatting of input read files.\n" <<
                  "If UMI+CB length is not equal to the barcode read length, specify barcode read length with --soloBarcodeReadLength\n" <<
                  "To avoid checking of barcode read length, specify --soloBarcodeReadLength 0" ;
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
    } else if (bSeq.size()<P.pSolo.cbumiL) {
        bSeq.append(P.pSolo.cbumiL-bSeq.size(), 'N');
        bQual.append(P.pSolo.cbumiL-bQual.size(), 'H');
    };
}

bool SoloReadBarcode::cbUMIsimple()
{
    if (pSolo.CBtype.type==1) {
        cbSeq=bSeq.substr(pSolo.cbS-1,pSolo.cbL);
        umiSeq=bSeq.substr(pSolo.umiS-1,pSolo.umiL);
        cbQual=bQual.substr(pSolo.cbS-1,pSolo.cbL);
        umiQual=bQual.substr(pSolo.umiS-1,pSolo.umiL);

        for (uint64 ix=0; ix<cbQual.size(); ix++) {
            qualHist[(uint8)cbQual[ix]]++;
        };
        for (uint64 ix=0; ix<umiQual.size(); ix++) {
            qualHist[(uint8)umiQual[ix]]++;
        };

        matchCBtoWL(cbSeq, cbQual, pSolo.cbWL, cbMatch, cbMatchInd, cbMatchString);
    } else if (pSolo.CBtype.type==2) {
        cbSeq = bStrings[0];
        umiSeq = bStrings[1];
        pSolo.CBtype.strMtx->lock();
        auto cbi = pSolo.CBtype.strMap.find(cbSeq);
        uint32 cb1;
        if (cbi == pSolo.CBtype.strMap.end()) {
            cb1 = pSolo.CBtype.strMap.size();
            pSolo.CBtype.strMap[cbSeq] = cb1;
        } else {
            cb1 = cbi->second;
        };
        pSolo.CBtype.strMtx->unlock();

        cbMatchInd.push_back(cb1);//all possible barcodes are accepted. This will overflow if CB is longer than 31b
        cbMatchString = std::to_string(cb1);
        cbMatch=0;
    };

    if (!convertCheckUMI()) {
        #ifdef MATCH_CellRanger
        // this is what CR does - will not use it to avoid differences with / 2.7.6a
        // this affects <10 reads raw, only 1 UMI count filtered
        if (cbMatch==0)
            cbReadCountExact[cbMatchInd[0]]++; //still need to count it as exact before return, even if UMI is not good
        #endif
        cbMatch=umiCheck;
        cbMatchString="";
        cbMatchInd.clear();
        addStats(cbMatch);
        return false;
    };
    return true;
}

void SoloReadBarcode::cbSamTagOut()
{
    cbSeq=bSeq.substr(pSolo.cbS-1,pSolo.cbL);
    umiSeq=bSeq.substr(pSolo.umiS-1,pSolo.umiL);
    cbQual=bQual.substr(pSolo.cbS-1,pSolo.cbL);
    umiQual=bQual.substr(pSolo.umiS-1,pSolo.umiL);

    matchCBtoWL(cbSeq, cbQual, pSolo.cbWL, cbMatch, cbMatchInd, cbMatchString);

    if ( cbMatch==0 || cbMatch==1 ) {
        if (pSolo.cbWLyes) {
            cbSeqCorrected = pSolo.cbWLstr[cbMatchInd[0]];
        } else {
            cbSeqCorrected = cbSeq;
        };
    } else {
        cbSeqCorrected="-";
    };
}

bool SoloReadBarcode::cbUMIcomplex()
{
    cbSeq="";
    cbQual="";
    umiSeq="";
    umiQual="";

    uint32 adapterStart=0;
    if (pSolo.adapterYes) {
        if (localAlignHammingDist(bSeq, pSolo.adapterSeq, adapterStart) > pSolo.adapterMismatchesNmax) {
            stats.V[stats.noNoAdapter]++;
            cbMatch=-21;
            return false;
        };
    };

    if (!pSolo.umiV.extractBarcode(bSeq, bQual, adapterStart, umiSeq, umiQual)) {
        stats.V[stats.noNoUMI]++;
        cbMatch=-22;
        return false;
    };

    if ( pSolo.umiL == 0 )
        pSolo.umiL = umiSeq.size();

    bool cbMatchGood=true;
    if (!convertCheckUMI()) {
        cbMatchGood = false;
        cbMatch = umiCheck;
    };

    cbMatchInd={0};
    for (auto &cb : pSolo.cbV) {
        string cbSeq1, cbQual1;
        if ( !cb.extractBarcode(bSeq, bQual, adapterStart, cbSeq1, cbQual1)
             || cbSeq1.size() < cb.minLen || cbSeq1.size() >= cb.wl.size() || cb.wl[cbSeq1.size()].size()==0 ) {
            if (cbMatchGood) {
                cbMatch=-11;
                cbMatchGood=false;
            };
        };
        cbSeq  += cbSeq1 + "_";
        cbQual += cbQual1 + "_";

        if (!cbMatchGood)
            continue;

        uint64 cbLen1 = cbSeq1.size();
        if ( pSolo.CBmatchWL.EditDist_2 ) {
            cbMatch=0;
            uintCB cbB1;
            int64 posN=convertNuclStrToInt64(cbSeq1,cbB1);
            if (posN!=-1) {
                cbMatch = -2;
                cbMatchGood = false;
            } else {
                int64 cbI=binarySearchExact<uint64>(cbB1,cb.wl[cbSeq1.size()].data(),cb.wl[cbLen1].size());
                if (cbI>=0) {
                    cbMatchInd[0] += cb.wlFactor*(cbI+cb.wlAdd[cbLen1]);
                } else {
                    cbI=binarySearchExact<uint64>(cbB1,cb.wlEd[cbLen1].data(),cb.wlEd[cbLen1].size());
                    if (cbI>=0) {
                        cbMatch = 1;
                        cbI = cb.wlEdInd[cbLen1][cbI];
                        cbMatchInd[0] += cb.wlFactor*(cbI+cb.wlAdd[cbLen1]);
                    } else {
                        cbMatch = -1;
                        cbMatchGood = false;
                    };
                };
            };
        } else {
            int32 cbMatch1;
            vector<uint64> cbMatchInd1;
            matchCBtoWL(cbSeq1, cbQual1, cb.wl[cbLen1], cbMatch1, cbMatchInd1, cbMatchString);
            if (cbMatch1<0) {
                cbMatchGood=false;
                cbMatch = cbMatch1;
            } else if (cbMatch1>0 && cbMatch>0) {
                cbMatchGood=false;
                cbMatch = -12;
            } else {
                cbMatchInd[0] += cb.wlFactor*(cbMatchInd1[0]+cb.wlAdd[cbLen1]);
                cbMatch=max(cbMatch,cbMatch1);
            };
        };
    };
    cbSeq.pop_back();
    cbQual.pop_back();

    if (cbMatchGood) {
        cbMatchString=to_string(cbMatchInd[0]);
    };
    return true;
}
