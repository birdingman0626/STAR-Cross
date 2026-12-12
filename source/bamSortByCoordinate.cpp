#include "bamSortByCoordinate.h"
#include "BAMfunctions.h"
#include "BAMbinSortByCoordinate.h"
#include "BAMbinSortUnmapped.h"
#include "ErrorWarning.h"
#include "bam_cat.h"
#include "uninitArray.h"
#include <algorithm>
#include <chrono>
using namespace std;
void bamSortByCoordinate (Parameters &P, ReadAlignChunk **RAchunk, Genome &genome, Solo &solo) {
    if (P.outBAMcoord) {//sort BAM if needed
        *P.inOut->logStdOut << timeMonthDayTime() << " ..... started sorting BAM\n" <<flush;
        P.inOut->logMain << timeMonthDayTime() << " ..... started sorting BAM\n" <<flush;
        uint32 nBins=P.outBAMcoordNbins;

        //check max size needed for sorting
        uint64 maxMem=0;
        for (uint32 ibin=0; ibin<nBins-1; ibin++) {//check all bins
            uint64 binS=0;
            for (int it=0; it<P.runThreadN; it++) {//collect sizes from threads
                binS += RAchunk[it]->chunkOutBAMcoord->binTotalBytes[ibin]+24*RAchunk[it]->chunkOutBAMcoord->binTotalN[ibin];
            };
            if (binS>maxMem) maxMem=binS;
        };

        uint64 unmappedReadsN = 0;
        for (int it=0; it<P.runThreadN; it++)
            unmappedReadsN += RAchunk[it]->chunkOutBAMcoord->binTotalN[nBins-1];

        P.inOut->logMain << "Max memory needed for sorting = "<<maxMem<<endl;
        // External: each sorting thread holds at most an equal share of the
        // limit, so no bin waits for RAM and none is too big to sort.
        const uint64 externalShare = std::max<uint64>(P.limit.BAMsortRAM / std::max(P.outBAMsortingThreadNactual, 1), 1);
        if (P.outBAMsortExternal)
            P.inOut->logMain << "External BAM sorting: " << externalShare << " bytes per sorting thread" << endl;
        if (maxMem>P.limit.BAMsortRAM && !P.outBAMsortExternal) {
            ostringstream errOut;
            errOut <<"EXITING because of fatal ERROR: not enough memory for BAM sorting: \n";
            errOut <<"SOLUTION: re-run STAR with at least --limitBAMsortRAM " <<maxMem+1000000000;
            exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
        } else if(maxMem==0 && unmappedReadsN==0) {//both mapped and unmapped reads are absent
            P.inOut->logMain << "WARNING: nothing to sort - no output alignments" <<endl;
            BGZF *bgzfOut;
            bgzfOut=bgzf_open(P.outBAMfileCoordName.c_str(),("w"+to_string((long long) P.output.bamCompression)).c_str());
            if (bgzfOut==NULL) {
                ostringstream errOut;
                errOut <<"EXITING because of fatal ERROR: could not open output bam file: " << P.outBAMfileCoordName << "\n";
                errOut <<"SOLUTION: check that the disk is not full, increase the max number of open files with Linux command ulimit -n before running STAR";
                exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_FILE_OPEN, P);
            };
            const bool headerOk=outBAMwriteHeader(bgzfOut,P.samHeaderSortedCoord,genome.chrNameAll,genome.chrLengthAll);
            const int closeStatus=bgzf_close(bgzfOut);
            if (!headerOk || closeStatus!=0)
                exitBAMwriteError("the sorted BAM file " + P.outBAMfileCoordName, P);
        } else {//sort
            uint64 totalMem=0;
            std::vector<double> binSeconds(nBins, 0.0); //sort+compress time of each bin, for Log.out
            #pragma omp parallel num_threads(P.outBAMsortingThreadNactual)
            #pragma omp for schedule (dynamic,1)
            for (int ibin1=0; ibin1<(int)nBins; ibin1++) {
                uint32 ibin=nBins-1-ibin1;//reverse order to start with the last bin - unmapped reads

                uint64 binN=0, binS=0;
                for (int it=0; it<P.runThreadN; it++) {//collect sizes from threads
                    binN += RAchunk[it]->chunkOutBAMcoord->binTotalN[ibin];
                    binS += RAchunk[it]->chunkOutBAMcoord->binTotalBytes[ibin];
                };

                if (binS==0) continue; //empty bin

                const auto binStart=std::chrono::steady_clock::now();
                if (ibin == nBins-1) {//last bin for unmapped reads
                    BAMbinSortUnmapped(ibin,P.runThreadN,P.outBAMsortTmpDir, P, genome, solo);
                } else if (P.outBAMsortExternal) {
                    if (binS+binN*24 <= externalShare)
                        BAMbinSortByCoordinate(ibin,binN,binS,P.runThreadN,P.outBAMsortTmpDir, P, genome, solo);
                    else
                        BAMbinSortByCoordinateExternal(ibin,binN,binS,P.runThreadN,P.outBAMsortTmpDir, P, genome, solo, externalShare);
                } else {
                    uint64 newMem=binS+binN*24;
                    bool boolWait=true;
                    while (boolWait) {
                        #pragma omp critical
                        // Match the inclusive preflight limit; subtract to avoid overflow.
                        if (totalMem<=P.limit.BAMsortRAM && newMem<=P.limit.BAMsortRAM-totalMem) {
                            boolWait=false;
                            totalMem+=newMem;
                        };
                        if (boolWait) sleep(1); // wait only when admission failed
                    };
                    BAMbinSortByCoordinate(ibin,binN,binS,P.runThreadN,P.outBAMsortTmpDir, P, genome, solo);
                    #pragma omp critical
                    totalMem-=newMem;//"release" RAM
                };
                binSeconds[ibin]=std::chrono::duration<double>(std::chrono::steady_clock::now()-binStart).count();
            };
            {
                uint32 slowest=0;
                double binSum=0;
                for (uint32 ibin=0; ibin<nBins; ibin++) {
                    binSum += binSeconds[ibin];
                    if (binSeconds[ibin]>binSeconds[slowest]) slowest=ibin;
                };
                P.inOut->logMain << timeMonthDayTime() << " ... finished sorting " << nBins << " bins with " << P.outBAMsortingThreadNactual
                                 << " threads: sum of bin times " << binSum << " s, slowest bin " << slowest << " " << binSeconds[slowest] << " s" << endl;
            };

            //concatenate all BAM files, using bam_cat
            auto bamBinNames=makeUninitArray<char*>(nBins);
            vector <string> bamBinNamesV;
            for (uint32 ibin=0; ibin<nBins; ibin++) {

                bamBinNamesV.push_back(P.outBAMsortTmpDir+"/b"+std::to_string((uint64) ibin));
                struct stat buffer;
                if (stat (bamBinNamesV.back().c_str(), &buffer) != 0) {//check if file exists
                    bamBinNamesV.pop_back();
                };
            };
            for (uint32 ibin=0; ibin<bamBinNamesV.size(); ibin++) {
                    bamBinNames[ibin] = (char*) bamBinNamesV.at(ibin).c_str();
            };
            if (bam_cat(bamBinNamesV.size(), bamBinNames.get(), 0, P.outBAMfileCoordName.c_str()) != 0)
                exitBAMwriteError("the sorted BAM file " + P.outBAMfileCoordName + " (merging the sorted bins failed)", P);
            P.inOut->logMain << timeMonthDayTime() << " ... finished merging the sorted bins" << endl;
        };
    };    
};
