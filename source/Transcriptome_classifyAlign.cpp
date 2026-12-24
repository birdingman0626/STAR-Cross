#include "Transcriptome.h"
#include "ReadAlign.h"
#include "serviceFuns.cpp"
#include "AlignVsTranscript.h"
#include "ReadAnnotations.h"
#include <bitset>
using namespace std;
int alignToTranscript(Transcript &aG, uint64 trS1, uint16 exN1, uint32 *exSE1, uint32 *exLenCum1, array<uint32,2> &distTrEnds) 
{    
    bool alignIntronic      =false;
    bool alignExonic        =false;
    bool alignSpansExonIntr =false;
    bool alignSJconcordant  =true;
    
    for (uint32 iab=0, ex1=0, bS=0, bE=0, eE=0, enS=0;  iab<aG.nExons;  iab++) {

        uint64 bEprev=bE;

        if (aG.exons[iab][EX_G] < trS1)
            return -1;
    
        bS=(uint32) (aG.exons[iab][EX_G]-trS1);
        bE=bS+aG.exons[iab][EX_L]-1;

        if (iab==0 || aG.canonSJ[iab-1]==-3) {
            if (!binarySearch_leLeft<uint32>(bS, exSE1, 2*exN1, ex1))
                return -1;
            ex1 = ex1/2;
        } else if (aG.canonSJ[iab-1]>=0) {
            if (bEprev == eE && bS == enS) {
                ++ex1;
            } else {
                alignSJconcordant = false;
                if (!binarySearch_leLeft<uint32>(bS, exSE1, 2*exN1, ex1))
                    return -1;
                ex1 = ex1/2;
            };
        };

        eE  = exSE1[2*ex1+1];
        enS = ex1+1<exN1 ? exSE1[2*(ex1+1)] : 0;

        if (bS <= eE) {
            if (bE > eE) {
                alignSpansExonIntr = true;
            };
            alignExonic = true;
            
            if (iab==0) {
                distTrEnds[0]=exLenCum1[ex1]+bS-exSE1[2*ex1];
            };
            distTrEnds[1] = eE - bE + (  ex1==(uint32)exN1-1 ?  0  :  exSE1[2*exN1-1]-exSE1[2*exN1-2]+1 + exLenCum1[exN1-1]-exLenCum1[ex1+1]  );
            
        } else {
            if (bE >= enS) {
                alignSpansExonIntr = true;
            };
            alignIntronic = true;
        };
    };

    if (!alignSJconcordant)
        return -1;

    if (alignSpansExonIntr) {
        return AlignVsTranscript::ExonIntronSpan;
        
    } else if (!alignIntronic) {
        return AlignVsTranscript::Concordant;
        
    } else {
        if (alignExonic) {
            return AlignVsTranscript::ExonIntron;
        } else {
            return AlignVsTranscript::Intron;
        };
    };
};

int alignToTranscriptMinOverlap(Transcript &aG, uint64 trS1, uint32 *exSE1, uint16 exN1, uint32 minOverlapMinusOne) 
{
    bool alignIntronic      =false;
    bool alignExonic        =false;
    bool alignSpansExonIntr =false;
    bool alignSJconcordant  =true;
    
    for (uint32 iab=0; iab<aG.nExons; iab++) {
              
        uint32 bS=(uint32) (aG.exons[iab][EX_G]-trS1);

        uint32 ex1=binarySearch1<uint32>(bS, exSE1, 2*exN1) / 2;
        if ((uint16)ex1==exN1-1) {
            //we assume that the end of align is < end of transcript was checked before this function was called
            //ex1 is positive since align is entirely inside this transcript
            alignExonic=true;
            break;
        };                    
        
        while (iab < aG.nExons-1  &&  aG.canonSJ[iab] > -3  &&  aG.canonSJ[iab] < 0) {
            ++iab;
        };
            
        uint32 bE=(uint32) (aG.exons[iab][EX_G] - trS1 + aG.exons[iab][EX_L] - 1);
        
        if ( bE-bS < minOverlapMinusOne)
            continue;
        
        
        uint32 eE  = exSE1[2*ex1+1];
        uint32 enS = exSE1[2*ex1+2];
        uint32 enE = exSE1[2*ex1+3];

        if (bS+minOverlapMinusOne <= eE) {
            if (bE<=eE+minOverlapMinusOne) {
                alignExonic=true;
            } else {
                alignSpansExonIntr = true;
            };
            
        } else if (bS+minOverlapMinusOne < enS) {
            if (bE>=enS+minOverlapMinusOne) {
                alignSpansExonIntr = true;
            } else if (bE>eE+minOverlapMinusOne) {
                if (enS-eE>1000000) {//too large introns are not marked as intronic, to match velocyto.py logic
                    return -1;
                };
                alignIntronic=true;
            };
            
        } else {
            if (bE>enE+minOverlapMinusOne) {
                alignSpansExonIntr = true;
            } else if (bE>=enS+minOverlapMinusOne) {
                alignExonic=true;
            };
        };
    
        if (aG.sjYes && (alignIntronic || alignSpansExonIntr)) {
            alignSJconcordant=false;
            break;
        };
    };
    
    if (!alignSJconcordant)
        return -1;
    
    if (alignSpansExonIntr) {
        return AlignVsTranscript::ExonIntronSpan;
    } else if (!alignIntronic) {
        return AlignVsTranscript::Concordant;
     } else {
        if (alignExonic) {
            return AlignVsTranscript::ExonIntron;
        } else {
            return AlignVsTranscript::Intron;
        };
    };
};

void Transcriptome::classifyAlign (Transcript **alignG, uint64 nAlignG, ReadAnnotations &readAnnot) 
{


    ReadAnnotFeature &annFeat = readAnnot.annotFeatures[SoloFeatureTypes::Gene];

    annFeat.fAlign.resize(nAlignG);    
    uint32 reGe=(uint32)-2;
    std::bitset<velocytoTypeGeneBits> reAnn;
       
    for (uint64 iag=0; iag<nAlignG; iag++) {
        
        Transcript &aG=*alignG[iag];

        uint32 tr1=binarySearch1a<uint64>(aG.exons[0][EX_G], trS, nTr);
        if (tr1==(uint32) -1) 
            continue;

        uint64 aGend=aG.exons[aG.nExons-1][EX_G]+aG.exons[aG.nExons-1][EX_L]-1;

        ++tr1;
        do {
            --tr1;
            if ( aGend>trE[tr1] ||
                 (P.pSolo.strand >= 0 && (trStr[tr1]==1 ? aG.Str : 1-aG.Str) != (uint32)P.pSolo.strand) )
                     continue;
                 
            array<uint32, 2> distTrEnds;     
            int aStatus=alignToTranscript(aG, trS[tr1], trExN[tr1], exSE+2*trExI[tr1], exLenCum+trExI[tr1], distTrEnds);
            
            if (aStatus==AlignVsTranscript::Concordant) {

                uint64 distTTS = (uint64) ( trStr[tr1]==1 ? distTrEnds[1] : distTrEnds[0] );
                readAnnot.transcriptConcordant.push_back({tr1,(uint32) distTTS});

                annFeat.fSet.insert(trGene[tr1]);
                annFeat.fAlign[iag].insert(trGene[tr1]);
            };
            
            if ((P.pSolo.featureYes[SoloFeatureTypes::Velocyto] || P.pSolo.featureYes[SoloFeatureTypes::VelocytoSimple]) && nAlignG==1) {
                
                aStatus=alignToTranscriptMinOverlap(aG, trS[tr1], exSE+2*trExI[tr1], trExN[tr1], 6);
                
                if (aStatus<0)
                    continue;
                
                if (reGe!=(uint32)-1) {

                    if (reGe==(uint32)-2)
                        reGe=trGene[tr1];

                    if (reGe!=trGene[tr1]) {
                        reGe=(uint32)-1;
                    } else {
                        if (aStatus!=AlignVsTranscript::ExonIntronSpan) {
                            reAnn.set(AlignVsTranscript::ExonIntronSpan, true);
                            reAnn.set(aStatus, true);
                        };
                    };
                };
                
                uint8 reAnn1=0;
                reAnn1 = 1 << aStatus;
                if (aStatus==AlignVsTranscript::ExonIntronSpan) {
                    reAnn1 = reAnn1 | (1 << AlignVsTranscript::Intron);
                    reAnn1 = reAnn1 | (1 << AlignVsTranscript::Concordant);
                };
                readAnnot.trVelocytoType.push_back({tr1, reAnn1});
            };
        } while (trEmax[tr1]>=aGend && tr1>0);
    };
    
    if ( annFeat.fSet.size()>0 )
        annFeat.ovType = ReadAnnotFeature::overlapTypes::exonic;
    readAnnot.geneVelocytoSimple[0]=(reGe+2==0 ? (uint32)-1 : reGe);
    readAnnot.geneVelocytoSimple[1]=reAnn.to_ulong();
};
