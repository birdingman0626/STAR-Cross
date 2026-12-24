#include "GTF.h"
#include "streamFuns.h"
#include "genomeParametersWrite.h"
using namespace std;
void GTF::superTranscript() {
    if (P.pGe.gTypeString!="Transcriptome" && P.pGe.gTypeString!="SuperTranscriptome") {
        return;
    };

    superTranscriptWriteFullGenome();
    if (P.legacyIn=="None")
        superTranscriptFillMinusStrand();

    SuperTranscriptLayout layout;
    layout.nMinusStrandOffset=genome.nGenome;
    superTranscriptConvertMinusStrand(layout);
    superTranscriptCondenseGenome(layout);
    superTranscriptMergeTranscripts(layout);
    superTranscriptSequences(layout);
    superTranscriptNormalSequences();
    superTranscriptJunctions(layout);

    superTranscriptReplaceGenome(layout);
    superTranscriptWriteConversion(layout);
}

void GTF::superTranscriptWriteFullGenome() {
    mkdir((genome.pGe.gDir+"/fullGenome").c_str(), P.runDirPerm);
    genomeParametersWrite(genome.pGe.gDir+"/fullGenome/genomeParameters.txt", P, ERROR_OUT, genome);
    genome.writeChrInfo(genome.pGe.gDir+"/fullGenome/");
    genome.writeGenomeSequence(genome.pGe.gDir+"/fullGenome/");
}

// (-)strand exons are read from the reverse-complement half of G, which genome generation
// otherwise fills only later (defineSuffixArray). Without this, (-)strand transcripts consist
// of spacer bytes: absent from the (Super)Transcriptome genome and printed out of range.
// --legacy keeps that upstream 2.7.11b behavior.
void GTF::superTranscriptFillMinusStrand() {
    char *G=genome.G;
    const uint64 nGenome=genome.nGenome;
    for (uint64 ii=0;ii<nGenome;ii++) {
        G[2*nGenome-1-ii]=G[ii]<4 ? 3-G[ii] : G[ii];
    };
}

void GTF::superTranscriptConvertMinusStrand(const SuperTranscriptLayout &layout) {
    const uint64 nMinusStrandOffset=layout.nMinusStrandOffset;
    for(uint64 i = 0; i < exonLoci.size(); i++) {
        uint64 transId = exonLoci[i][exT];
        if(transcriptStrand[transId] == 2) {
            uint64 temp = exonLoci[i][exS];
            exonLoci[i][exS] = 2*nMinusStrandOffset - 1 - exonLoci[i][exE];
            exonLoci[i][exE] = 2*nMinusStrandOffset - 1 - temp;
        };
    };
}

void GTF::superTranscriptCondenseGenome(SuperTranscriptLayout &layout) {
    vector<array<uint64,2>> &mergedIntervals=layout.mergedIntervals;
    {
        sort(exonLoci.begin(), exonLoci.end(),
             [](const array<uint64, exL>& e1, const array<uint64, exL>& e2) {
                 return e1[exS] < e2[exS];
             });

        uint64 gapValue = exonLoci[0][exS];
        array<uint64,2> curr = {exonLoci[0][exS], exonLoci[0][exE]};
        exonLoci[0][exS] = 0;
        exonLoci[0][exE] -= gapValue;

        for(uint64 i = 1; i < exonLoci.size(); ++i) {
            if(exonLoci[i][exS] <= curr[1]+1) {
                curr[1] = max(curr[1], exonLoci[i][exE]);
            } else {
                gapValue += exonLoci[i][exS] - curr[1] - 1;
                mergedIntervals.push_back(curr);
                curr = {exonLoci[i][exS], exonLoci[i][exE]};
            };
            exonLoci[i][exS] -= gapValue;
            exonLoci[i][exE] -= gapValue;
        };
        mergedIntervals.push_back(curr);

        for(const auto& p: mergedIntervals) {
            for(uint64 j = p[0]; j <= p[1]; ++j) {
                superTrome.seqConcat.push_back((uint8) genome.G[j]);
            };
        };
        P.inOut->logMain << "SuperTranscriptome (condensed) genome length = " << superTrome.seqConcat.size() <<endl;
    };
}

void GTF::superTranscriptMergeTranscripts(SuperTranscriptLayout &layout) {
    const vector<array<uint64,2>> &mergedIntervals=layout.mergedIntervals;
    transcriptStartEnd.resize(transcriptID.size(), {(uint64)-1, 0});
    for(uint64 i = 0 ; i < exonLoci.size(); i++) {
        uint64 transId = exonLoci[i][exT];
        transcriptStartEnd[transId][0] = min(transcriptStartEnd[transId][0], exonLoci[i][exS]);
        transcriptStartEnd[transId][1] = max(transcriptStartEnd[transId][1], exonLoci[i][exE]);
    };

    vector<array<uint64,2>> &superTrStartEnd=layout.superTrStartEnd;
    vector<uint64> &mergedIntervalsSuperTrIndex=layout.mergedIntervalsSuperTrIndex;
    mergedIntervalsSuperTrIndex.resize(mergedIntervals.size());
    uint64 miI=0, miLen=0;
    {
        vector<array<uint64,2>> transcriptStartEndSorted = transcriptStartEnd;
        sort(transcriptStartEndSorted.begin(), transcriptStartEndSorted.end(),
             [](const array<uint64,2>& t1, const array<uint64,2>& t2) {
                 return t1[0] < t2[0];
             });
        auto curr = transcriptStartEndSorted.front();
        for(const auto& p: transcriptStartEndSorted) {

            while (miLen<curr[1]) {
                miLen += mergedIntervals[miI][1]-mergedIntervals[miI][0]+1;
                mergedIntervalsSuperTrIndex[miI]=superTrStartEnd.size();
                miI++;
            };
            curr[1]=max(curr[1],miLen-1);

            if(p[0] <= curr[1]) {
                curr[1] = max(curr[1], p[1]);
            } else {
                superTrStartEnd.push_back(curr);
                curr = p;
            };
        };
        superTrStartEnd.push_back(curr);
    };
}

void GTF::superTranscriptSequences(const SuperTranscriptLayout &layout) {
    const vector<array<uint64,2>> &superTrStartEnd=layout.superTrStartEnd;
    uint64 maxSTlen=0;
    for(const auto& p: superTrStartEnd) {
        superTrome.seq.push_back(vector<uint8>(superTrome.seqConcat.begin()+p[0], superTrome.seqConcat.begin()+p[1]+1));
        maxSTlen=max(maxSTlen,p[1]-p[0]);
    };
    P.inOut->logMain << "Number of superTranscripts = " << superTrStartEnd.size() <<";   max length = " <<maxSTlen <<endl;

    superTrome.trIndex.resize(transcriptID.size());
    uint64 ist=0;
    for (auto &ee: exonLoci) {
        if (ee[exS]>superTrStartEnd[ist][1])
            ++ist;
        superTrome.trIndex[ee[exT]]=ist;
    };

    superTrome.trStartEnd.resize(transcriptID.size());
    for(uint64 i = 0; i < transcriptStartEnd.size(); i++) {
        superTrome.trStartEnd[i][0] = transcriptStartEnd[i][0] - superTrStartEnd[superTrome.trIndex[i]][0];
        superTrome.trStartEnd[i][1] = transcriptStartEnd[i][1] - superTrStartEnd[superTrome.trIndex[i]][0];
    };
}

void GTF::superTranscriptNormalSequences() {
    sort(exonLoci.begin(), exonLoci.end(),
         [](const array<uint64, exL>& e1, const array<uint64, exL>& e2) {
             return (e1[exT] < e2[exT]) || ((e1[exT] == e2[exT]) && (e1[exS] < e2[exS]));
         });

    transcriptSeq.resize(transcriptID.size());
    for(uint64 i = 0; i < exonLoci.size(); i++) {
        transcriptSeq[exonLoci[i][exT]].insert(
                                               transcriptSeq[exonLoci[i][exT]].end(),
                                               superTrome.seqConcat.begin()+exonLoci[i][exS],
                                               superTrome.seqConcat.begin()+exonLoci[i][exE] + 1
                                              );
    };

    vector<char> numToCharConverter{'A','C','G','T','N'};
    const auto baseChar = [&numToCharConverter](uint8 b) {
        return b<numToCharConverter.size() ? numToCharConverter[b] : 'N';
    };
    auto trSeqOut = ofstrOpenOwned(P.pGe.gDir+"/transcriptSequences.fasta",ERROR_OUT, P);
    for (uint64 ii = 0; ii < transcriptSeq.size(); ii++) {
        trSeqOut << ">" << transcriptID[ii] << "\n";
        for(uint64 jj = 0; jj < transcriptSeq[ii].size(); jj++) {
            trSeqOut << baseChar(transcriptSeq[ii][jj]);
        };
        trSeqOut << "\n";
    };
    ofstrClose(trSeqOut, P.pGe.gDir+"/transcriptSequences.fasta", ERROR_OUT, P);
    auto sutrSeqOut = ofstrOpenOwned(P.pGe.gDir+"/superTranscriptSequences.fasta",ERROR_OUT, P);
    for (uint64 ii = 0; ii < superTrome.seq.size(); ii++) {
        sutrSeqOut << ">st" << to_string(ii) << "\n";
        for(uint64 jj = 0; jj < superTrome.seq[ii].size(); jj++) {
            sutrSeqOut << baseChar(superTrome.seq[ii][jj]);
        };
        sutrSeqOut << "\n";
    };
    ofstrClose(sutrSeqOut, P.pGe.gDir+"/superTranscriptSequences.fasta", ERROR_OUT, P);
}

void GTF::superTranscriptJunctions(const SuperTranscriptLayout &layout) {
    const vector<array<uint64,2>> &superTrStartEnd=layout.superTrStartEnd;
    for(uint64 i = 1; i < exonLoci.size(); i++) {
        if (exonLoci[i][exT]==exonLoci[i-1][exT]) {
            if (exonLoci[i][exS] > (exonLoci[i-1][exE]+1)) {
                uint64 sti=superTrome.trIndex[exonLoci[i][exT]];
                uint64 sts=superTrStartEnd[sti][0];
                superTrome.sj.emplace_back();
                superTrome.sj.back().start = (uint32)(exonLoci[i-1][exE]-sts);
                superTrome.sj.back().end = (uint32)(exonLoci[i]  [exS]-sts);
                superTrome.sj.back().tr = exonLoci[i][exT];
                superTrome.sj.back().super = sti;
            };
        };
    };
    superTrome.sjCollapse();
}

void GTF::superTranscriptReplaceGenome(const SuperTranscriptLayout &layout) {
    const vector<array<uint64,2>> &superTrStartEnd=layout.superTrStartEnd;
    if (P.pGe.gTypeString=="Transcriptome") {
        genome.concatenateChromosomes(transcriptSeq, transcriptID, genome.genomeChrBinNbases);
        gtfYes=false;
        P.sjdbInsert.yes=false;
    } else if (P.pGe.gTypeString=="SuperTranscriptome") {
        vector<string> superTranscriptID(superTrStartEnd.size());
        for (uint64 ii=0; ii<superTranscriptID.size(); ii++)
            superTranscriptID[ii]="st" + to_string(ii);

        genome.concatenateChromosomes(superTrome.seq, superTranscriptID, genome.genomeChrBinNbases);

        transcriptStrand.resize(superTrStartEnd.size(),1);

        sort(exonLoci.begin(), exonLoci.end(),
            [](const array<uint64, exL>& e1, const array<uint64, exL>& e2)
            {
                return e1[exS] < e2[exS];
            }
        );
        uint64 ist=0;
        for (auto &ee: exonLoci) {
            if (ee[exS]>superTrStartEnd[ist][1])
                ++ist;
            ee[exS]+=genome.chrStart[ist]-superTrStartEnd[ist][0];
            ee[exE]+=genome.chrStart[ist]-superTrStartEnd[ist][0];
        };
    };
}

void GTF::superTranscriptWriteConversion(const SuperTranscriptLayout &layout) {
    const vector<array<uint64,2>> &mergedIntervals=layout.mergedIntervals;
    const vector<array<uint64,2>> &superTrStartEnd=layout.superTrStartEnd;
    auto convStream = ofstrOpenOwned(P.pGe.gDir+"/fullGenome/conversionToFullGenome.tsv",ERROR_OUT, P);
    convStream << mergedIntervals.size() <<'\t'<< layout.nMinusStrandOffset <<'\n';

    uint64 condGstart=0;
    for (uint64 ib=0; ib<mergedIntervals.size(); ib++) {
        auto b=mergedIntervals[ib];
        uint64 len1 = b[1]-b[0]+1;
        uint64 iSuTr=layout.mergedIntervalsSuperTrIndex[ib];

        convStream << genome.chrStart[iSuTr]+condGstart-superTrStartEnd[iSuTr][0] <<'\t'<< len1<<'\t'<< b[0] <<'\n';
        condGstart+=len1;
    };
    ofstrClose(convStream, P.pGe.gDir+"/fullGenome/conversionToFullGenome.tsv", ERROR_OUT, P);
}

void Genome::concatenateChromosomes(const vector<vector<uint8>> &vecSeq, const vector<string> &vecName, const uint64 padBin)
{
    nChrReal=vecSeq.size();
    chrLength.resize(nChrReal,0);
    chrStart.resize(nChrReal+1,0);
    chrName=vecName;
    chrNameIndex.clear();
    for (uint32 ii=0; ii<nChrReal; ii++) {
        chrLength[ii]=vecSeq[ii].size();
        chrStart[ii+1]=chrStart[ii]+((chrLength[ii]+1)/padBin+1)*padBin;
        chrNameIndex[chrName[ii]]=ii;
    };

    nGenome=chrStart.back();
    sequenceStorage=genomeSequenceAllocate(nGenome, nG1alloc, G, G1);
    for (uint32 ii=0; ii<nChrReal; ii++) {
        memcpy(G+chrStart[ii],vecSeq[ii].data(),vecSeq[ii].size());
    };
    
    for (uint64 ii=0;ii<nGenome;ii++) {
        G[2*nGenome-1-ii]=G[ii]<4 ? 3-G[ii] : G[ii];
    };    
};
