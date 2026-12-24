#include "SoloTextIO.h"
#include "SoloFeature.h"
#include "streamFuns.h"
#include "TimeFunctions.h"
#include "serviceFuns.cpp"
#include "SequenceFuns.h"
#include "ErrorWarning.h"
#include "SoloFeatureTypes.h"
#include <filesystem>

#ifdef _WIN32
    #include "wincompat.h"
#else
    #include<unistd.h>
#endif
using namespace std;

namespace {
void writeBatch(std::string &outBatch, std::ostream &out, bool force) {
    if (force || outBatch.size() >= (1u<<20)) {
        out.write(outBatch.data(), (std::streamsize) outBatch.size());
        outBatch.clear();
    };
};
}

void SoloFeature::outputResults(bool cellFilterYes, string outputPrefixMat)
{    
    createDirectory(outputPrefixMat,P.runDirPerm, "Solo output directory", P);
    
    outputFeatures(outputPrefixMat);
    uint64 nCellGeneEntries=outputBarcodes(cellFilterYes, outputPrefixMat);
    outputCountMatrices(cellFilterYes, outputPrefixMat, nCellGeneEntries);
    
    if (pSolo.multiMap.yes.multi && !cellFilterYes
        && (featureType == SoloFeatureTypes::Gene || featureType == SoloFeatureTypes::GeneFull
         || featureType == SoloFeatureTypes::GeneFull_ExonOverIntron || featureType == SoloFeatureTypes::GeneFull_Ex50pAS) ) {
        outputUniqueAndMultMatrices(outputPrefixMat);
    };
};

void SoloFeature::outputFeatures(const string &outputPrefixMat)
{
    switch (featureType) {
        case SoloFeatureTypes::Gene :
        case SoloFeatureTypes::GeneFull :
        case SoloFeatureTypes::GeneFull_Ex50pAS :
        case SoloFeatureTypes::GeneFull_ExonOverIntron :
        case SoloFeatureTypes::Velocyto :
        case SoloFeatureTypes::VelocytoSimple :
        {
            ofstream geneStr = ofstrOpenOwned(outputPrefixMat+pSolo.outFileNames[1],ERROR_OUT, P);
            for (uint32 ii=0; ii<Trans.nGe; ii++) {
                geneStr << Trans.geID[ii] <<"\t"<< (Trans.geName[ii].empty() ? Trans.geID[ii] : Trans.geName[ii]);
                if (pSolo.outFormat.featuresGeneField3!="-") {
                    geneStr <<'\t'<< (pSolo.outFormat.featuresGeneField3 == "+"
                        ? (Trans.geBiotype[ii].empty() ? "MissingGeneType" : Trans.geBiotype[ii])
                        : pSolo.outFormat.featuresGeneField3);
                };
                geneStr << '\n';
            };
            ofstrClose(geneStr, outputPrefixMat+pSolo.outFileNames[1], ERROR_OUT, P);
            break;
        };
        case SoloFeatureTypes::SJ :
            //full path to SJ.out.tab with user-defined prefix; absolute() keeps the POSIX
            //cwd+'/'+prefix form and also recognizes Windows drive-letter prefixes
            const string sjout = std::filesystem::absolute(P.outFileNamePrefix + "SJ.out.tab").string();

            remove((outputPrefixMat+pSolo.outFileNames[1]).c_str());
            if ( symlink(sjout.c_str(), (outputPrefixMat+pSolo.outFileNames[1]).c_str()) != 0 )
                 exitWithError("EXITING because of fatal OUTPUT FILE error: could not sym-link "
                      + sjout + " into " + outputPrefixMat+pSolo.outFileNames[1]
                      + "\nSOLUTION: check the path and permisssions\n",
                       std::cerr, P.inOut->logMain, EXIT_CODE_FILE_OPEN, P);
    };
};

uint64 SoloFeature::outputBarcodes(bool cellFilterYes, const string &outputPrefixMat)
{
    ofstream cbStr = ofstrOpenOwned(outputPrefixMat+pSolo.outFileNames[2],ERROR_OUT, P);
    uint64 nCellGeneEntries=0;
    std::string outBatch;
    if (cellFilterYes) {
        for (uint32 icb=0; icb<nCB; icb++) {
            if (filteredCells.filtVecBool[icb]) {
                outBatch += pSolo.cbWLstr[indCB[icb]]; outBatch += '\n';
                writeBatch(outBatch, cbStr, false);
                nCellGeneEntries += nGenePerCB[icb];
            };
        };
    } else {
        for (uint64 ii=0; ii<pSolo.cbWLsize; ii++) {
            outBatch += pSolo.cbWLstr[ii]; outBatch += '\n';
            writeBatch(outBatch, cbStr, false);
        };
        for (uint32 icb=0; icb<nCB; icb++) {
            nCellGeneEntries += nGenePerCB[icb];
        };
    };
    writeBatch(outBatch, cbStr, true);
    ofstrClose(cbStr, outputPrefixMat+pSolo.outFileNames[2], ERROR_OUT, P);
    return nCellGeneEntries;
};

void SoloFeature::outputCountMatrices(bool cellFilterYes, const string &outputPrefixMat, uint64 nCellGeneEntries)
{
    
    std::string outBatch;
    for (uint32 iCol=1; iCol<countMatStride; iCol++) {

        string matrixFileName=outputPrefixMat;
        if (featureType == SoloFeatureTypes::Velocyto) {
            const array<string,3> velonames = {"spliced.mtx", "unspliced.mtx", "ambiguous.mtx"};
            matrixFileName += velonames[iCol-1];
            
        } else if (iCol>1 && cellFilterYes) {
            break;
            
        } else if (pSolo.umiDedup.types.size()>1) {
            matrixFileName += "umiDedup-" + pSolo.umiDedup.typeNames[pSolo.umiDedup.types[iCol-1]] + ".mtx";
            
        } else {
            matrixFileName += pSolo.outFileNames[3];
        };
        ofstream countMatrixStream = ofstrOpenOwned(matrixFileName,ERROR_OUT, P);
        
        countMatrixStream <<"%%MatrixMarket matrix coordinate integer general\n";
        countMatrixStream <<"%\n";
        countMatrixStream << featuresNumber <<' '<< (cellFilterYes ? filteredCells.nCells : pSolo.cbWLsize) <<' '<< nCellGeneEntries << '\n';
        
        uint32  cbInd1=0;
        for (uint32 icb=0; icb<nCB; icb++) {
            if (cellFilterYes) {
                if (filteredCells.filtVecBool[icb]) {
                    ++cbInd1;
                } else {
                    continue;
                };
            } else {
                cbInd1=indCB[icb]+1;
            };
            for (uint32 ig=0; ig<nGenePerCB[icb]; ig++) {
                
                uint32 indG1=countCellGeneUMIindex[icb]+ig*countMatStride;
                
                appendNumber(outBatch, countCellGeneUMI[indG1]+1); outBatch += ' ';
                appendNumber(outBatch, cbInd1); outBatch += ' ';
                appendNumber(outBatch, countCellGeneUMI[indG1+iCol]); outBatch += '\n';
                writeBatch(outBatch, countMatrixStream, false);
            };
        };
        writeBatch(outBatch, countMatrixStream, true);

        ofstrClose(countMatrixStream, matrixFileName, ERROR_OUT, P);
    };
};

void SoloFeature::outputUniqueAndMultMatrices(const string &outputPrefixMat)
{
    nUMIperCBmulti.resize(nCB);
    nGenePerCBmulti.resize(nCB);
    bool nGeneUMIperCBmultiFill = true;

    for (const auto &iMult: pSolo.multiMap.types) {               
        for (uint32 iDed=0; iDed<pSolo.umiDedup.yes.N; iDed++) {
            string matrixFileName=outputPrefixMat + "UniqueAndMult-" + pSolo.multiMap.typeNames[iMult];
            if (pSolo.umiDedup.types.size()>1) {
                matrixFileName += "_umiDedup-" + pSolo.umiDedup.typeNames[pSolo.umiDedup.types[iDed]];
            };
            matrixFileName += ".mtx";

            uint32 mIndex = pSolo.multiMap.countInd.I[iMult] + iDed;
                
            std::ostringstream matOutStringStream;
                
            uint64 nCellGeneEntries = 0;
                
            for (uint32 icb=0; icb<nCB; icb++)
                nCellGeneEntries += uniqueAndMultCellCounts(icb, iDed, mIndex, nGeneUMIperCBmultiFill, matOutStringStream);
            nGeneUMIperCBmultiFill = false;


            ofstream countMatrixStream = ofstrOpenOwned(matrixFileName, ERROR_OUT, P);
            
            countMatrixStream <<"%%MatrixMarket matrix coordinate real general\n";
            countMatrixStream <<"%\n";
            countMatrixStream << featuresNumber <<' '<< pSolo.cbWLsize <<' '<< nCellGeneEntries << '\n';
            countMatrixStream << matOutStringStream.str();

            ofstrClose(countMatrixStream, matrixFileName, ERROR_OUT, P);
        };
    };
};

uint64 SoloFeature::uniqueAndMultCellCounts(uint32 icb, uint32 iDed, uint32 mIndex, bool nGeneUMIperCBmultiFill, std::ostringstream &matOutStringStream)
{
    uint64 nCellGeneEntries = 0;
    uint32  cbInd1=indCB[icb]+1;
    
    {
        auto igm1 = countCellGeneUMIindex[icb];
        auto igm2 = countMatMult.i[icb];
        while ( igm1<countCellGeneUMIindex[icb+1] || igm2<countMatMult.i[icb+1] ) {
            uint32 g1,c1=0,g2;
            double c2=0;
            
            if (igm1<countCellGeneUMIindex[icb+1]) {
                g1 = countCellGeneUMI[igm1];
                c1 = countCellGeneUMI[igm1+1+iDed];
            } else {
                g1 = (uint32)-1;
            };
            
            if (igm2<countMatMult.i[icb+1]) {
                g2 = countMatMult.m[igm2];
                c2 = countMatMult.m[igm2+mIndex];                                
            } else {
                g2 = (uint32)-1;
            };
            
            if (g1<g2) {
                matOutStringStream << g1+1 <<' '<< cbInd1 <<' '<< c1 <<'\n';
                igm1 += countMatStride;
            } else if (g1>g2) {
                matOutStringStream << g2+1 <<' '<< cbInd1 <<' '<< c2 <<'\n';
                igm2 += countMatMult.s;
                if (nGeneUMIperCBmultiFill) {
                    nUMIperCBmulti[icb] += c2;
                    nGenePerCBmulti[icb]++;
                };
            } else {
                matOutStringStream << g1+1 <<' '<< cbInd1 <<' '<< c1+c2 <<'\n';
                igm1 += countMatStride;
                igm2 += countMatMult.s;
                if (nGeneUMIperCBmultiFill) {
                    nUMIperCBmulti[icb] += c2;
                };                                
            };
            
            ++nCellGeneEntries;
        };
    };
    return nCellGeneEntries;
};
