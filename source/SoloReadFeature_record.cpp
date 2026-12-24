#include "SoloReadFeature.h"
#include "serviceFuns.cpp"
#include "SequenceFuns.h"
#include "ReadAnnotations.h"
#include "SoloReadBarcode.h"
#include "SoloTextIO.h"
using namespace std;
class ReadSoloFeatures {
public:
    uint32 gene;
    vector<uint32> geneMult;
    vector<array<uint64,2>> sj;
    bool sjAnnot;
    uint32 indAnnotTr;
    Transcript **alignOut;
};

uint32 outputReadCB(fstream *streamOut, const uint64 iRead, const int32 featureType, SoloReadBarcode &soloBar, 
                    const ReadSoloFeatures &reFe, const ReadAnnotations &readAnnot, const SoloReadFlagClass &readFlag);

void SoloReadFeature::record(SoloReadBarcode &soloBar, uint64 nTr, Transcript **alignOut, uint64 iRead, ReadAnnotations &readAnnot)
{
    if (pSolo.type==0)
        return;

    recordReadFlags(soloBar, nTr, alignOut, readAnnot);

    if (soloBar.cbMatch<0)
        return;

       
    ReadSoloFeatures reFe;
    reFe.alignOut=alignOut;
    reFe.indAnnotTr = 0;    

    uint32 nFeat=0;
    if (nTr==0) {
        stats.V[stats.noUnmapped]++;
        
    } else {
        switch (featureType) {
            case SoloFeatureTypes::Gene :
            case SoloFeatureTypes::GeneFull :
            case SoloFeatureTypes::GeneFull_Ex50pAS :
            case SoloFeatureTypes::GeneFull_ExonOverIntron :
                nFeat = recordGene(soloBar, nTr, iRead, readAnnot, reFe);
                break;
        
            case SoloFeatureTypes::SJ : 
                nFeat = recordSJ(soloBar, nTr, alignOut, iRead, readAnnot, reFe);
                break;
        
            case SoloFeatureTypes::Transcript3p : 
                nFeat = recordTranscript3p(soloBar, iRead, readAnnot, reFe);
                break;

            case SoloFeatureTypes::Velocyto :
                nFeat = recordVelocyto(iRead, readAnnot);
                break;
                
        };
    };
    
    if ( nFeat==0 && (readInfoYes | pSolo.readStatsYes[featureType]) ) {
        outputReadCB(streamReads, iRead, (uint32)-1, soloBar, reFe, readAnnot, readFlag);
    };
    
    if (nFeat==0)
        return;
    
    addCBreadCount(soloBar, nFeat);

    return;
};

void SoloReadFeature::recordReadFlags(SoloReadBarcode &soloBar, uint64 nTr, Transcript **alignOut, ReadAnnotations &readAnnot)
{
    if (!pSolo.readStatsYes[featureType])
        return;

    if (nTr==1) {
        readFlag.setBit(readFlag.genomeU);
    } else if (nTr>1) {
        readFlag.setBit(readFlag.genomeM);
    };

    for (uint64 itr=0; itr<nTr; itr++) {
        if (P.pGe.chrSet.mito.count(alignOut[itr]->Chr) == 1) {
            readFlag.setBit(readFlag.mito);
        };
    };

    switch (readAnnot.annotFeatures[featureType].ovType) {
        case ReadAnnotFeature::overlapTypes::exonic : 
        case ReadAnnotFeature::overlapTypes::exonic50p :
            readFlag.setBit(readFlag.exonic);
            break;
        case ReadAnnotFeature::overlapTypes::intronic : 
            readFlag.setBit(readFlag.intronic);
            break;
        case ReadAnnotFeature::overlapTypes::exonicAS : 
        case ReadAnnotFeature::overlapTypes::exonic50pAS :
            readFlag.setBit(readFlag.exonicAS);            
            break;
        case ReadAnnotFeature::overlapTypes::intronicAS :
            readFlag.setBit(readFlag.intronicAS);            
    };

    if (soloBar.cbMatch<0 && pSolo.cbWLyes) {
        if (readAnnot.annotFeatures[featureType].fSet.size()==1) {
            readFlag.setBit(readFlag.featureU);
        } else if (readAnnot.annotFeatures[featureType].fSet.size()>1){
            readFlag.setBit(readFlag.featureM);
        };
        readFlag.setBit(readFlag.cbMatch);
        readFlag.countsAddNoCB();
    };
};

uint32 SoloReadFeature::recordGene(SoloReadBarcode &soloBar, uint64 nTr, uint64 iRead, ReadAnnotations &readAnnot, ReadSoloFeatures &reFe)
{
    uint32 nFeat=0;
    auto *readGe = &readAnnot.annotFeatures[featureType].fSet;

    if (soloBar.pSolo.type==soloBar.pSolo.SoloTypes::SmartSeq) {
        for (int32 itr=nTr-1; itr>=0; itr--) {
            if (readAnnot.annotFeatures[featureType].fAlign[itr].size() > 0) {
                reFe.indAnnotTr = itr;
                break;
                      //ambiguous for reads that map to the same gene multiple times: the *last* align is used, as in earlier versions
            };
        };
    };
        
    if (readGe->size()==0) {
        stats.V[stats.noNoFeature]++;
    } else if (readGe->size()>1) {
        stats.V[stats.MultiFeature]++;
        readFlag.setBit(readFlag.featureM);
        if (nTr>1)
            stats.V[stats.subMultiFeatureMultiGenomic]++;
            
        if (pSolo.multiMap.yes.multi) {
            reFe.geneMult.resize(readGe->size());
            uint32 ii=0;
            for (auto &g: *readGe) {
                reFe.geneMult[ii] = g | geneMultMark;
                ++ii;
            };
                
            nFeat = outputReadCB(streamReads, iRead, featureType, soloBar, reFe, readAnnot, readFlag);
        };
    } else {
        reFe.gene = *readGe->begin();
        readFlag.setBit(readFlag.featureU);
        nFeat = outputReadCB(streamReads, (readIndexYes ? iRead : (uint64)-1), featureType, soloBar, reFe, readAnnot, readFlag);
    };
    return nFeat;
};

uint32 SoloReadFeature::recordSJ(SoloReadBarcode &soloBar, uint64 nTr, Transcript **alignOut, uint64 iRead, ReadAnnotations &readAnnot, ReadSoloFeatures &reFe)
{
    uint32 nFeat=0;
    if (nTr>1) {
        stats.V[stats.subMultiFeatureMultiGenomic]++;
        stats.V[stats.MultiFeature]++;
    } else {
        alignOut[0]->extractSpliceJunctions(reFe.sj, reFe.sjAnnot);
        if ( reFe.sj.empty() ) {
            stats.V[stats.noNoFeature]++;
        } else {
            readFlag.setBit(readFlag.featureU);
            nFeat = outputReadCB(streamReads, (readIndexYes ? iRead : (uint64)-1), featureType, soloBar, reFe, readAnnot, readFlag);
        };
    };                  
    return nFeat;
};

uint32 SoloReadFeature::recordTranscript3p(SoloReadBarcode &soloBar, uint64 iRead, ReadAnnotations &readAnnot, ReadSoloFeatures &reFe)
{
    uint32 nFeat=0;
    if (readAnnot.transcriptConcordant.size()==0 || soloBar.cbMatch>1) {
        stats.V[stats.noNoFeature]++;
    } else {
        nFeat = outputReadCB(streamReads, iRead, featureType, soloBar, reFe, readAnnot, readFlag);
    };                
    if (readAnnot.transcriptConcordant.size()==1 && readAnnot.transcriptConcordant[0][1] < transcriptDistCount.size()) {
        transcriptDistCount[readAnnot.transcriptConcordant[0][1]]++;
    };
    return nFeat;
};

uint32 SoloReadFeature::recordVelocyto(uint64 iRead, ReadAnnotations &readAnnot)
{
    uint32 nFeat=0;
    if (readAnnot.trVelocytoType.size()>0) {
        
        sort(readAnnot.trVelocytoType.begin(), readAnnot.trVelocytoType.end(),
             [](const trTypeStruct &t1, const trTypeStruct &t2) {return t1.tr < t2.tr;});

        {
            std::string line;
            appendNumber(line, iRead); line+=' '; appendNumber(line, readAnnot.trVelocytoType.size());
            for (auto &tt: readAnnot.trVelocytoType) {
                line+=' '; appendNumber(line, tt.tr); line+=' '; appendNumber(line, (uint32) tt.type);
            };
            line+='\n';
            streamReads->write(line.data(), (std::streamsize) line.size());
        };
        nFeat=1;
    } else {
        stats.V[stats.noNoFeature]++;
    };
    return nFeat;
};

void SoloReadFeature::addCBreadCount(SoloReadBarcode &soloBar, uint32 nFeat)
{
    if (pSolo.cbWLyes) {
        for (auto &cbi : soloBar.cbMatchInd)
            cbReadCount[cbi] += nFeat;
    } else {
        cbReadCountMap[soloBar.cbMatchInd[0]] += nFeat;
    };
    
};

uint32 outputReadCB(fstream *streamOut, const uint64 iRead, const int32 featureType, SoloReadBarcode &soloBar, 
                    const ReadSoloFeatures &reFe, const ReadAnnotations &readAnnot, const SoloReadFlagClass &readFlag)
{   
    
    if (soloBar.pSolo.type==soloBar.pSolo.SoloTypes::SmartSeq && featureType!=-1) {
        soloBar.umiB=reFe.alignOut[reFe.indAnnotTr]->chrStartLengthExtended();
    };
    
    uint64 nout=1;

    thread_local std::string line;
    auto readPrefix = [&](uint64 iReadOut, bool alwaysIRead) {
        line.clear();
        appendNumber(line, soloBar.umiB); line+=' ';
        if ( alwaysIRead || iReadOut != (uint64)-1 ) {
            appendNumber(line, iReadOut); line+=' '; appendNumber(line, readFlag.flag); line+=' ';
        };
    };
    auto cbSuffix = [&]() {
        appendNumber(line, soloBar.cbMatch); line+=' '; line+=soloBar.cbMatchString; line+='\n';
        streamOut->write(line.data(), (std::streamsize) line.size());
    };

    switch (featureType) {
        case -1 :
            readPrefix(iRead, true);
            line+="-1 ";
            cbSuffix();
            break;

        case SoloFeatureTypes::Gene :
        case SoloFeatureTypes::GeneFull :
        case SoloFeatureTypes::GeneFull_Ex50pAS :
        case SoloFeatureTypes::GeneFull_ExonOverIntron :
            if (reFe.geneMult.size()==0) {
                readPrefix(iRead, false);
                appendNumber(line, reFe.gene); line+=' ';
                cbSuffix();
            } else {
                for (auto &g : reFe.geneMult) {
                    readPrefix(iRead, true);
                    appendNumber(line, g); line+=' ';
                    cbSuffix();
                };
                nout = reFe.geneMult.size();
            };
            break;

        case SoloFeatureTypes::SJ :
            for (auto &sj : reFe.sj) {
                readPrefix(iRead, false);
                appendNumber(line, sj[0]); line+=' '; appendNumber(line, sj[1]); line+=' ';
                cbSuffix();
                streamOut->flush();
            };
            nout=reFe.sj.size();
            break;

        case SoloFeatureTypes::Transcript3p :
            line.clear();
            line+=soloBar.cbMatchString; line+=' ';
            appendNumber(line, soloBar.umiB); line+=' ';
            appendNumber(line, readAnnot.transcriptConcordant.size());
            for (auto &tt: readAnnot.transcriptConcordant) {
                line+=' '; appendNumber(line, tt[0]); line+=' '; appendNumber(line, tt[1]);
            };
            if ( iRead != (uint64)-1 ) {
                line+=' '; appendNumber(line, iRead);
            };
            line+='\n';
            streamOut->write(line.data(), (std::streamsize) line.size());
            nout=1;

            break;
    };

    return nout;
};
