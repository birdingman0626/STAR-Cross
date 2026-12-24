#include "ReadAlign.h"
#include "GlobalVariables.h"
#include "ErrorWarning.h"
#include <chrono>
using namespace std;
void ReadAlign::outputAlignments() {
  
    outBAMbytes=0;
        
    readAnnot.reset();
    auto oTick=std::chrono::steady_clock::now();
    auto oLap=[&](AlignPhase k){auto n=std::chrono::steady_clock::now(); alignPhaseSeconds[k]+=std::chrono::duration<double>(n-oTick).count(); oTick=n;};
    
    if (mapGen.pGe.gType==101) {
        ReadAlign::spliceGraphWriteSAM();
        return;
    };    

    ReadAlign::outFilterBySJout();
    
    if (outFilterBySJoutPass) {
        if (unmapType<0) {

            auto nTr1 = nTr;
            auto trOut1 = trMult[0];

            if (P.pGe.transform.outYes) {
                nTr1 = alignsGenOut.alN;
                trOut1 = alignsGenOut.alMult[0];
            };

            if (nTr1>1) {
                statsRA.mappedReadsM++;
                unmapType = -2;
            } else if (nTr1==1) {
                statsRA.mappedReadsU++;
                statsRA.transcriptStats(*trOut1, Lread);
            };

            if (P.pGe.transform.outSAM && (!P.twoPass.yes || P.twoPass.pass2) ) {
                ReadAlign::recordSJ(alignsGenOut.alN, alignsGenOut.alMult, chunkOutSJ);
            } else {
                ReadAlign::recordSJ(nTr, trMult, chunkOutSJ);
            };            
            
            oLap(AlignPhase::otherOutput);
            ReadAlign::alignedAnnotation();
            oLap(AlignPhase::annot);
        };

        oLap(AlignPhase::otherOutput);
        soloRead->readBar->getCBandUMI(Read0, Qual0, readLengthOriginal, readNameExtra[0], readFilesIndex, readName);
        oLap(AlignPhase::cbumi);

        //transcripts: need to be run after CB/UMI are obtained to output CR/UR tags
        if ( P.quant.trSAM.yes && unmapType<0) {
            if (P.pGe.transform.outQuant) {
                quantTranscriptome(chunkTr, alignsGenOut.alN,  alignsGenOut.alMult,  alignTrAll);
            } else {
                quantTranscriptome(chunkTr, nTr, trMult,  alignTrAll);
            };
        };        
        
        oLap(AlignPhase::otherOutput);
        soloRead->record((unmapType<0 ? nTr : 0), trMult, iReadAll, readAnnot);
        oLap(AlignPhase::soloRecord);

        if (P.pGe.transform.outSAM) {
            serializeAlignments({alignsGenOut.alN, alignsGenOut.alMult, alignsGenOut.alBest});
        } else {
            serializeAlignments({nTr, trMult, trBest});
        };
    };    

    if (unmapType>=0) {
        statsRA.unmappedAll++;
        ReadAlign::outReadsUnmapped();
    };    
};


void ReadAlign::recordSJ(uint64 nTrO, Transcript **trO, OutSJ *cSJ)
{
    if (!P.outSJ.yes)
        return;
    
    if ( P.outSJfilter.reads=="All" || nTrO==1 ) {
        uint64 sjReadStartN=cSJ->N;
        for (uint64 iTr=0; iTr<nTrO; iTr++) {
            outputTranscriptSJ (*(trO[iTr]), nTrO, cSJ, sjReadStartN);
        };
    };
};

void ReadAlign::outFilterBySJout()
{
    outFilterBySJoutPass=true;
    
    if (unmapType>0 || P.outFilterBySJoutStage!=1)
        return;
   
    for (uint64 iTr=0;iTr<nTr;iTr++) {
        for (uint64 iex=0;iex<trMult[iTr]->nExons-1;iex++) {
            if (trMult[iTr]->canonSJ[iex]>=0 && trMult[iTr]->sjAnnot[iex]==0) {
                outFilterBySJoutPass=false;
                break;
            };
        };
        if (!outFilterBySJoutPass) 
            break;
    };
    
    if (!outFilterBySJoutPass) {
        unmapType=-3;
        statsRA.readN--;
        statsRA.readBases -= readLength[0]+readLength[1];

        for (uint64 im=0;im<P.readNends;im++) {
            chunkOutFilterBySJoutFiles[im] << readNameMates[im] <<" "<< iReadAll <<" "<< readFilter <<" "<< readFilesIndex;
            if (!readNameExtra[im].empty())
                chunkOutFilterBySJoutFiles[im]<<" "<< readNameExtra[im];
            chunkOutFilterBySJoutFiles[im] <<"\n";
            chunkOutFilterBySJoutFiles[im] << Read0[im] <<"\n";
            if (readFileType==2) {
                chunkOutFilterBySJoutFiles[im] << "+\n";
                chunkOutFilterBySJoutFiles[im] << Qual0[im] <<"\n";
            };
        };
    };
    
    //SJ output for all reads, including those not passed bySJout filtering. This only needs to be at the 1st stage of BySJout filtering
    ReadAlign::recordSJ(nTr, trMult, chunkOutSJ1);
         
};

void ReadAlign::outReadsUnmapped()
{
    if (P.outReadsUnmapped=="Fastx" ) {
       for (uint64 im=0;im<P.readNends;im++) {
           chunkOutUnmappedReadsStream[im] << readNameMates[im]  <<" "<<im<<":"<< readFilter <<": "<< readNameExtra[im];
           if (P.readNmates>1)
               chunkOutUnmappedReadsStream[im] <<" "<< int(mateMapped[0]) <<  int(mateMapped[1]);
           chunkOutUnmappedReadsStream[im] <<"\n";
           chunkOutUnmappedReadsStream[im] << Read0[im] <<"\n";
            if (readFileType==2) {
                chunkOutUnmappedReadsStream[im] << "+\n";
                chunkOutUnmappedReadsStream[im] << Qual0[im] <<"\n";
            };
       };
    };
};

void ReadAlign::spliceGraphWriteSAM()
{
    outBAMbytes=0;
    uint64 nTrOutSAM = nTr;
    if (mapGen.genomeOut.convYes) {
        nTrOutSAM=0;
        for (uint32 iTr=0; iTr<nTrOutSAM; iTr++) {
            *alignsGenOut.alMult[nTrOutSAM] = *trMult[iTr];
            if (trMult[iTr]->convertGenomeCigar(*mapGen.genomeOut.g, *alignsGenOut.alMult[nTrOutSAM])) {
                ++nTrOutSAM;
                trMult[nTrOutSAM-1] = alignsGenOut.alMult[nTrOutSAM-1];
            };
        };
    };

    for (uint64 iTr=0; iTr<nTrOutSAM; iTr++) {
        outBAMbytes += outputSpliceGraphSAM(*(trMult[iTr]), nTrOutSAM, iTr, outSAMstream);
    };
};

void ReadAlign::alignedAnnotation()
{
    if ( P.quant.geCount.yes ) {
        if (P.pGe.transform.outQuant) {
            chunkTr->geneCountsAddAlign(alignsGenOut.alN, alignsGenOut.alMult, readAnnot.geneExonOverlap);
        } else {
            chunkTr->geneCountsAddAlign(nTr, trMult, readAnnot.geneExonOverlap);
        };        
    };
    if ( P.quant.geneFull.yes ) {
        chunkTr->geneFullAlignOverlap(nTr, trMult, P.pSolo.strand, readAnnot.annotFeatures[SoloFeatureTypes::GeneFull]);
    };   
    if ( P.quant.gene.yes ) {
        chunkTr->classifyAlign(trMult, nTr, readAnnot);
    };
    if ( P.quant.geneFull_ExonOverIntron.yes ) {
        chunkTr->geneFullAlignOverlap_ExonOverIntron(nTr, trMult, P.pSolo.strand, readAnnot.annotFeatures[SoloFeatureTypes::GeneFull_ExonOverIntron], readAnnot.annotFeatures[SoloFeatureTypes::Gene]);
    };
    if ( P.quant.geneFull_Ex50pAS.yes ) {
        chunkTr->alignExonOverlap(nTr, trMult, P.pSolo.strand, readAnnot.annotFeatures[SoloFeatureTypes::GeneFull_Ex50pAS]);
    };    
};
