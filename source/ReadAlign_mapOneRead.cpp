#include "ReadAlign.h"
#include "SequenceFuns.h"
#include "Stats.h"
#include "serviceFuns.cpp"
#include "SeedDiagnostics.h"
#include "SeedRounds.h"
#include <chrono>
using namespace std;
int ReadAlign::mapOneRead() {
    #ifdef STAR_CAPTURE_SEEDS
    seedTrace::beginRead(iReadAll);
    seedTrace::Timer diagnostic(&seedTrace::Worker::mapNs);
    #endif

    #ifdef OFF_BEFORE_SEEDING
        #warning OFF_BEFORE_SEEDING
        nW=0;
        return 0;
    #endif

    revertStrand = false;

    if (preparedSeedSummary) {
        Nsplit=preparedSeedSummary->splits;
        if(!Nsplit) splitR[1][0]=preparedSeedSummary->longestSplit;
    } else if (Lread>0) {
        Nsplit=qualitySplit(Read1[0], Lread, P.maxNsplit, P.seed.splitMin, splitR);
    } else {
        Nsplit=0;
    };

    resetN();

    initReadTranscript();

    if(preparedSeeds) {
        loadPreparedSeeds();
    } else {
        searchSeeds();
    }
    #ifdef OFF_AFTER_SEEDING
        #warning OFF_AFTER_SEEDING
        return 0;
    #endif

    #ifdef STAR_CAPTURE_SEEDS
    seedTrace::finalSeeds(nP,PC);
    #endif

    if (Lread<P.alignFilter.matchMin) {
        mapMarker=MARKER_READ_TOO_SHORT;
        trBest->rLength=0;
        nW=0;
    } else if (Nsplit==0) {
        mapMarker=MARKER_NO_GOOD_PIECES;
        trBest->rLength=splitR[1][0];
        nW=0;
    } else if (Nsplit>0 && nA==0) {
        mapMarker=MARKER_ALL_PIECES_EXCEED_seedMultimapNmax;
        trBest->rLength=seedStats.multNminL;
        nW=0;
    } else if (Nsplit>0 && nA>0) {
        auto spStart=std::chrono::steady_clock::now();
        stitchPieces(Read1, Lread);
        alignPhaseSeconds[AlignPhase::stitchPieces]+=std::chrono::duration<double>(std::chrono::steady_clock::now()-spStart).count();
    };

    preparedHits=nullptr;
    return 0;
};

void ReadAlign::initReadTranscript()
{
    trInit->reset();
    trInit->Chr=0;    trInit->Str=0; trInit->roStr=0;    trInit->cStart=0;     trInit->gLength=0;
    trInit->iRead=iRead;
    trInit->Lread=Lread;
    trInit->nExons=0;
    trInit->readLengthOriginal=readLengthOriginal;
    trInit->readLengthPairOriginal=readLengthPairOriginal;
    trInit->readLength=readLength;
    trInit->readNmates=readNmates;
    trInit->readName=readName;

    trBest=trInit;
};

void ReadAlign::loadPreparedSeeds()
{
    const auto* seeds=std::exchange(preparedSeeds,nullptr);
    if(const auto* summary=std::exchange(preparedSeedSummary,nullptr)) {
        nP=summary->pieces;nA=summary->alignments;nUM[0]=summary->unique;nUM[1]=summary->multiple;
        seedStats.uniqLmax=summary->uniqLmax;seedStats.uniqLmaxInd=summary->uniqLmaxInd;
        seedStats.multLmax=summary->multLmax;seedStats.multLmaxN=summary->multLmaxN;
        seedStats.multNmin=summary->multNmin;seedStats.multNminL=summary->multNminL;
        seedStats.multNmax=summary->multNmax;seedStats.multNmaxL=summary->multNmaxL;
        if(nP!=seeds->size() || nP>P.seed.perReadNmax) throw std::logic_error("invalid consolidated GPU seeds");
        for(size_t i=0;i<seeds->size();++i) {
            const auto& seed=(*seeds)[i];
            PC[i][PC_rStart]=seed.direction==0 ? seed.start : seed.start+1-seed.match.length;
            PC[i][PC_Length]=seed.match.length;PC[i][PC_Dir]=seed.direction;
            PC[i][PC_Nrep]=seed.match.multiplicity;PC[i][PC_SAstart]=seed.match.lower;
            PC[i][PC_SAend]=seed.match.upper;PC[i][PC_iFrag]=seed.fragment;
        }
    } else for(const auto& seed:*seeds) {
        uint64 bounds[2]={seed.match.lower,seed.match.upper};
        storeAligns(seed.direction,seed.start,seed.match.multiplicity,seed.match.length,bounds,seed.fragment);
    }
};

void ReadAlign::searchSeeds()
{
    // Lread==0 (read fully clipped) leaves Nsplit==0 and skips the loop below; Lread-1 would
    // wrap there and overflow the double->uint64 conversion.
    uint64 searchStartLmax=P.seed.searchStartLmax;
    if (Lread>0)
        searchStartLmax=min(searchStartLmax, (uint64) (P.seed.searchStartLmaxOverLread*(Lread-1)));
    for (uint64 ip=0; ip<Nsplit; ip++) {


        uint64 Nstart = P.seed.searchStartLmax>0 && searchStartLmax<splitR[1][ip] ? splitR[1][ip]/searchStartLmax+1 : 1;
        uint64 Lstart = splitR[1][ip]/Nstart;
        bool flagDirMap=true;

        for (uint64 iDir=0; iDir<2; iDir++) {

            uint64 Lmapped, L;

            for (uint64 istart=0; istart<Nstart; istart++) {

                if (flagDirMap || istart>0) {
                    Lmapped=0;

                    while ( istart*Lstart + Lmapped + P.seed.mapMin < splitR[1][ip] ) {

                        uint64 Shift = iDir==0 ? ( splitR[0][ip] + istart*Lstart + Lmapped ) : \
                                   ( splitR[0][ip] + splitR[1][ip] - istart*Lstart-1-Lmapped);

                        uint64 seedLength=splitR[1][ip] - Lmapped - istart*Lstart;
                        maxMappableLength2strands(Shift, seedLength, iDir, 0, mapGen.nSA-1, L, splitR[2][ip]);
                        if (iDir==0 && istart==0 && Lmapped==0 && Shift+L == splitR[1][ip] ) {
                            flagDirMap=false;
                        };
                        Lmapped+=L;
                    };
                };

                if (P.seed.searchLmax>0) {
                    uint64 Shift = iDir==0 ? ( splitR[0][ip] + istart*Lstart ) : \
                                   ( splitR[0][ip] + splitR[1][ip] - istart*Lstart-1);
                    uint64 seedLength = min(P.seed.searchLmax, iDir==0 ? (splitR[0][ip] + splitR[1][ip]-Shift):(Shift+1) );
                    maxMappableLength2strands(Shift, seedLength, iDir, 0, mapGen.nSA-1, L, splitR[2][ip]);
                };

            };
        };
    };
};
