#include "Genome.h"
#include "HugePages.h"
#include "SuffixArrayFuns.h"
#include "PackedArray.h"
#include "ErrorWarning.h"
#include "streamFuns.h"
#include "SharedMemory.h"
#include "genomeScanFastaFiles.h"
#include <atomic>
#include <chrono>
#include <thread>
#include "uninitArray.h"
#include <filesystem>

namespace {
// STAR read the index files without checking how much arrived: a copy cut short loaded and mapped
// with exit code 0, hung, or crashed. Each file must now hold what its recorded size or header says.
void exitDamagedIndex(Parameters &P, const std::string &file, const std::string &what, uint64 expected, uint64 found) {
    std::ostringstream errOut;
    errOut << "EXITING because of FATAL ERROR: genome file " << file << " is damaged: " << what
           << " should be " << expected << " bytes, found " << found << "\n"
           << "SOLUTION: copy the genome directory again, or re-generate it with --runMode genomeGenerate\n";
    exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_GENOME_FILES, P);
}
}
using namespace std;

// Size fields at the start of the shared genome are written by the loading job
// and read by other processes; access them atomically (8-byte aligned).
static_assert(std::atomic_ref<uint64>::is_always_lock_free, "cross-process atomics must be lock-free");
static uint64 shmLoadAcquire(uint64 *p) {
    return std::atomic_ref<uint64>(*p).load(std::memory_order_acquire);
}
///addresses with respect to shmStart of several genome values
#define SHM_sizeG 0
#define SHM_sizeSA 8
#define SHM_startG 16

void Genome::genomeLoad(){//allocate and load Genome

    time_t rawtime;
    time ( &rawtime );
    *(P.inOut->logStdOut) << timeMonthDayTime(rawtime) << " ..... loading genome\n" <<flush;

    uint64 *shmNG=NULL, *shmNSA=NULL;   //pointers to shm stored values
    const uint64 L=200,K=6;

    Parameters P1(*P.inOut);
    readGenomeParameters(P1);

    P.inOut->logMain << "Started loading the genome: " << timeMonthDayTime(rawtime) <<"\n"<<flush;

    ifstream GenomeIn, SAin, SAiIn;

    if (pGe.gFileSizes.size() < 2) {//no size info available
        pGe.gFileSizes.push_back(0);
        pGe.gFileSizes.push_back(0);
    };
    nGenome = OpenStream("Genome",GenomeIn,pGe.gFileSizes.at(0));
    nSAbyte = OpenStream("SA",SAin,pGe.gFileSizes.at(1));
    OpenStream("SAindex",SAiIn,1); //we do not need SAiIn siz, using a dummy value here to prevent from reading its size from the disk

    uint64 SAiInBytes=0;
    const std::string SAiFile=pGe.gDir+"/SAindex";
    SAiInBytes += fstreamReadBig(SAiIn,(char*) &pGe.gSAindexNbases, sizeof(pGe.gSAindexNbases));
    if (SAiInBytes!=sizeof(pGe.gSAindexNbases))
        exitDamagedIndex(P, SAiFile, "its header", sizeof(pGe.gSAindexNbases), SAiInBytes);
    if (pGe.gSAindexNbases>32) {//past any genome; a damaged header would allocate 4^Nbases entries
        std::ostringstream errOut;
        errOut << "EXITING because of FATAL ERROR: genome file " << SAiFile << " is damaged: its header gives genomeSAindexNbases="
               << pGe.gSAindexNbases << "\nSOLUTION: copy the genome directory again, or re-generate it with --runMode genomeGenerate\n";
        exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_GENOME_FILES, P);
    };
    allocateSAindexStarts(pGe.gSAindexNbases+1);
    const uint64 startsBytes=sizeof(genomeSAindexStart[0])*(pGe.gSAindexNbases+1);
    const uint64 startsRead=fstreamReadBig(SAiIn,(char*) genomeSAindexStart, startsBytes);
    if (startsRead!=startsBytes)
        exitDamagedIndex(P, SAiFile, "the file", SAiInBytes+startsBytes, SAiInBytes+startsRead);
    SAiInBytes += startsBytes;
    nSAi=genomeSAindexStart[pGe.gSAindexNbases];
    P.inOut->logMain << "Read from SAindex: pGe.gSAindexNbases=" << pGe.gSAindexNbases <<"  nSAi="<< nSAi <<endl;

    defineIndexBits();
    {//the whole SAindex is read later, possibly into shared memory: check its size before allocating
        std::error_code ec;
        const uint64 SAiFileBytes=std::filesystem::file_size(SAiFile, ec);
        if (!ec && SAiFileBytes<SAiInBytes+SAi.lengthByte)
            exitDamagedIndex(P, SAiFile, "the file", SAiInBytes+SAi.lengthByte, SAiFileBytes);
    };

    uint64 shmSize=SA.lengthByte + nGenome+L+L+SHM_startG+8;
    shmSize+= SAi.lengthByte;

    if ((pGe.gLoad=="LoadAndKeep" ||
         pGe.gLoad=="LoadAndRemove" ||
         pGe.gLoad=="LoadAndExit" ||
         pGe.gLoad=="Remove") && sharedMemory == NULL) {
        attachSharedGenome(shmSize, L, shmNG, shmNSA);
    } else if (pGe.gLoad=="NoSharedMemory") {// simply allocate memory, do not use shared memory
        allocatePrivateGenome(L);
    };

    G=G1+L;

    bool isAllocatorProcess = sharedMemory != NULL && sharedMemory->IsAllocator();

    if (pGe.gLoad=="NoSharedMemory" || isAllocatorProcess) {//load genome and SAs from files
        readIndexFiles(GenomeIn, SAin, SAiIn, SAiInBytes, L, K);
    };

    SAiIn.close();

    if ((pGe.gLoad=="LoadAndKeep" ||
         pGe.gLoad=="LoadAndRemove" ||
         pGe.gLoad=="LoadAndExit") && isAllocatorProcess )
    {
        //record sizes. NG, stored last with release order, marks the end of genome loading
        std::atomic_ref<uint64>(*shmNSA).store(nSAbyte, std::memory_order_relaxed);
        std::atomic_ref<uint64>(*shmNG).store(nGenome, std::memory_order_release);
        sharedMemory->LoaderFinished();
    };

    time ( &rawtime );
    P.inOut->logMain << "Finished loading the genome: " << timeMonthDayTime(rawtime) <<"\n"<<flush;

    #ifdef COMPILE_FOR_MAC
    {
        uint64 sum1=0;
        for (uint64 ii=0;ii<nGenome; ii++) sum1 +=  (uint64) (unsigned char) G[ii];
        P.inOut->logMain << "Sum of all Genome bytes: " <<sum1 <<"\n"<<flush;
        sum1=0;
        for (uint64 ii=0;ii<SA.lengthByte; ii++) sum1 +=  (uint64) (unsigned char) SA.charArray[ii];
        P.inOut->logMain << "Sum of all SA bytes: " <<sum1 <<"\n"<<flush;
        sum1=0;
        for (uint64 ii=0;ii<SAi.lengthByte; ii++) sum1 +=  (uint64) (unsigned char) SAi.charArray[ii];
        P.inOut->logMain << "Sum of all SAi bytes: " <<sum1 <<"\n"<<flush;
    };
    #endif

    if (pGe.gLoad=="LoadAndExit") {
	for (uint64 ii=0;ii<shmSize;ii++) (void)shmStart[ii]; // touch shared memory to verify accessibility
        P.inOut->logMain << "pGe.gLoad=LoadAndExit: completed, the genome is loaded and kept in RAM, EXITING now.\n"<<flush;
        releaseSharedMemory(); // the genome stays loaded; only this job detaches
        exit(0); // returning would start mapping with no reads
    };

    Genome::insertSequences();

    Genome::chrBinFill();

    Genome::loadSJDB(pGe.gDir);

    adjustWindowParameters();

    loadOutputGenome(P1);

    if (P.pGe.gLoad=="LoadAndExit" || P.pGe.gLoad=="Remove") {
        exit(0);
    };
};

void Genome::readGenomeParameters(Parameters &P1)
{//genomeParameters.txt and chrInfo: check compatibility and copy generation-time parameters into P
    //some initializations before reading the parameters
    GstrandBit=0;

    ifstream parFile((pGe.gDir+("/genomeParameters.txt")).c_str());
    if (parFile.good()) {
        P.inOut->logMain << "Reading genome generation parameters:\n";

        //read genome internal parameters
        while (parFile.good()) {
            string word1;
            parFile >> word1;
            if (word1=="###") {
                parFile >> word1;
                if (word1=="GstrandBit") {
                    uint64 gsb1=0;
                    parFile >> gsb1;
                    GstrandBit=(uint8) gsb1;
                    P.inOut->logMain << "### GstrandBit=" << (uint64) GstrandBit <<"\n";
                } else {
                    P.inOut->logMain << "### " <<word1;
                    getline(parFile,word1);
                    P.inOut->logMain <<word1<<"\n";
                };
            };
        };
        parFile.clear();
        parFile.seekg(0,ios::beg);//rewind


        P1.scanAllLines(parFile,3,-1);
        parFile.close();
    } else {
        ostringstream errOut;
        errOut << "EXITING because of FATAL ERROR: could not open genome file "<< pGe.gDir+("/genomeParameters.txt") << endl;
        errOut << "SOLUTION: check that the path to genome files, specified in --genomeDir is correct and the files are present, and have user read permsissions\n" <<flush;
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_GENOME_FILES, P);
    };

    //check genome version
    if (P1.versionGenome.size()==0) {//
        ostringstream errOut;
        errOut << "EXITING because of FATAL ERROR: read no value for the versionGenome parameter from genomeParameters.txt file\n";
        errOut << "SOLUTION: please re-generate genome from scratch with the latest version of STAR\n";
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_GENOME_FILES, P);
    } else if (P1.versionGenome == P.versionGenome) {//
        P.inOut->logMain << "Genome version is compatible with current STAR\n";
    } else {
        ostringstream errOut;
        errOut << "EXITING because of FATAL ERROR: Genome version: " << P1.versionGenome << " is INCOMPATIBLE with running STAR version: "<< STAR_VERSION <<"\n";
        errOut << "SOLUTION: please re-generate genome from scratch with running version of STAR, or with version: " << P.versionGenome <<"\n";
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_GENOME_FILES, P);
    };

    //find chr starts from files
    chrInfoLoad();

    //check if sjdbInfo.txt exists => genome was generated with junctions
    bool sjdbInfoExists=false;
    struct stat sjdb1;
    if ( stat( (pGe.gDir+"/sjdbInfo.txt").c_str(), &sjdb1) == 0 ) {//file exists
        sjdbInfoExists=true;
    };

    if ( P.sjdbInsert.yes && sjdbInfoExists && P1.pGe.sjdbInsertSave=="") {
        //if sjdbInsert, and genome had junctions, and genome is old - it should be re-generated with new STAR
        ostringstream errOut;
        errOut << "EXITING because of FATAL ERROR: old Genome is INCOMPATIBLE with on the fly junction insertion\n";
        errOut << "SOLUTION: please re-generate genome from scratch with the latest version of STAR\n";
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_GENOME_FILES, P);
    };

    //record required genome parameters in P
    pGe.gSAindexNbases=P1.pGe.gSAindexNbases;
    pGe.gChrBinNbits=P1.pGe.gChrBinNbits;
    genomeChrBinNbases=1LLU<<pGe.gChrBinNbits;
    pGe.gSAsparseD=P1.pGe.gSAsparseD;

    if (P1.pGe.gFileSizes.size()>0){//genomeFileSize was recorded in the genomeParameters file, copy the values to P
        pGe.gFileSizes = P1.pGe.gFileSizes;
    };

    if (P.parArray.at(pGe.sjdbOverhang_par)->inputLevel==0 && P1.pGe.sjdbOverhang>0) {
        //if --sjdbOverhang was not defined by user and it was defined >0 at the genome generation step, then use pGe.sjdbOverhang from the genome generation step
        pGe.sjdbOverhang=P1.pGe.sjdbOverhang;
        P.inOut->logMain << "--sjdbOverhang = " << pGe.sjdbOverhang << " taken from the generated genome\n";
    } else if (sjdbInfoExists && P.parArray.at(pGe.sjdbOverhang_par)->inputLevel>0 && pGe.sjdbOverhang!=P1.pGe.sjdbOverhang) {
        //if pGe.sjdbOverhang was defined at the genome generation step,the mapping step value has to agree with it
        ostringstream errOut;
        errOut << "EXITING because of fatal PARAMETERS error: present --sjdbOverhang="<<pGe.sjdbOverhang << " is not equal to the value at the genome generation step ="<< P1.pGe.sjdbOverhang << "\n";
        errOut << "SOLUTION: \n" <<flush;
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_GENOME_FILES, P);
    };
    sjdbOverhang = pGe.sjdbOverhang;
    sjdbLength = pGe.sjdbOverhang==0 ? 0 : pGe.sjdbOverhang*2+1;

    pGe.gType=1;
    if (P1.pGe.gTypeString=="SuperTranscriptome")
        pGe.gType=101;

    if (pGe.gType==101 && (P.outBAMunsorted || P.outBAMcoord || P.outCRAMbool)) {
        exitWithError("EXITING because SuperTranscriptome mapping does not implement BAM/CRAM output.\n"
                      "SOLUTION: use --outSAMtype None for experimental graph diagnostics, or a Full genome for supported BAM/CRAM mapping.\n",
                      std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
    }
};

void Genome::defineIndexBits()
{//all array sizes are known: packed SA/SAi widths and SAi mark bits
    if (GstrandBit==0) {//not defined before
        GstrandBit = (uint64) floor(log(nGenome)/log(2))+1;
        if (GstrandBit<32)
            GstrandBit=32; //TODO: use simple access function for SA
    };

    GstrandMask = ~(1LLU<<GstrandBit);
    nSA=(nSAbyte*8)/(GstrandBit+1);
    SA.defineBits(GstrandBit+1,nSA);

    SAiMarkNbit=GstrandBit+1;
    SAiMarkAbsentBit=GstrandBit+2;

    SAiMarkNmaskC=1LLU << SAiMarkNbit;
    SAiMarkNmask=~SAiMarkNmaskC;
    SAiMarkAbsentMaskC=1LLU << SAiMarkAbsentBit;
    SAiMarkAbsentMask=~SAiMarkAbsentMaskC;

    SAi.defineBits(GstrandBit+3,nSAi);

    P.inOut->logMain << "nGenome=" << nGenome << ";  nSAbyte=" << nSAbyte <<endl<< flush;
    P.inOut->logMain <<"GstrandBit="<<int(GstrandBit)<<"   SA number of indices="<<nSA<<endl<<flush;
};

void Genome::attachSharedGenome(uint64 shmSize, uint64 L, uint64 *&shmNG, uint64 *&shmNSA)
{//attach (or allocate) the shared-memory genome; non-allocators wait for the loader to publish the sizes
    bool unloadLast = pGe.gLoad=="LoadAndRemove";
    try {
        sharedMemoryStorage.reset(new SharedMemory(shmKey, unloadLast));
        sharedMemory = sharedMemoryStorage.get();
        sharedMemory->SetErrorStream(P.inOut->logStdOut);

        if (!sharedMemory->NeedsAllocation())
            P.inOut->logMain <<"Found genome in shared memory\n"<<flush;

        if (pGe.gLoad=="Remove") {//kill the genome and exit
            if (sharedMemory->NeedsAllocation()) {//did not find genome in shared memory, nothing to kill
                ostringstream errOut;
                errOut << "EXITING: Did not find the genome in memory, did not remove any genomes from shared memory\n";
                releaseSharedMemory(); // drop this job's counter attachment before exit
                exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_GENOME_FILES, P);
            } else {
                sharedMemory->Clean();
                P.inOut->logMain <<"DONE: removed the genome from shared memory\n"<<flush;
                releaseSharedMemory();
                exit(0); // returning would start mapping with no reads
            };
        };

        if (sharedMemory->NeedsAllocation()){
            P.inOut->logMain <<"Allocating shared memory for genome\n"<<flush;
            sharedMemory->Allocate(shmSize);
        };
    } catch (const SharedMemoryException & exc){
        HandleSharedMemoryException(exc, shmSize);
    };

    shmStart = (char*) sharedMemory->GetMapped();
    shmNG= (uint64*) (shmStart+SHM_sizeG);
    shmNSA= (uint64*) (shmStart+SHM_sizeSA);

    if (!sharedMemory->IsAllocator()) {
        // The genome is in shared memory or being loaded: wait until the
        // loading job publishes the sizes (NG last, with release order).
        // NG != 0 marks a finished load; an older STAR build stored NG
        // before NSA, so wait for NSA too when NG already matches.
        const uint64 pollSeconds=1, logEveryPolls=60, maxPolls=100*60;
        for (uint64 iwait=0; ; iwait++) {
            const uint64 ng = shmLoadAcquire(shmNG);
            if (ng!=0 && (ng!=nGenome || shmLoadAcquire(shmNSA)!=0))
                break;
            if (sharedMemory->GetLoaderState()==SharedMemory::LoaderState::Exited && shmLoadAcquire(shmNG)==0) {
                ostringstream errOut;
                errOut << "EXITING because of FATAL ERROR: the job that was loading this genome into shared memory exited before it finished\n";
                errOut << "SOLUTION: remove the incomplete shared memory genome by running STAR with --genomeDir " << pGe.gDir << " --genomeLoad Remove, and restart STAR" <<flush;
                exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_SHM, P);
            };
            if (iwait==maxPolls) {
                ostringstream errOut;
                errOut << "EXITING because of FATAL ERROR: waited too long for the other job to finish loading the genome\n";
                errOut << "SOLUTION: remove the shared memory chunk by running STAR with --genomeLoad Remove, and restart STAR" <<flush;
                exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_GENOME_LOADING_WAITED_TOO_LONG, P);
            };
            if (iwait%logEveryPolls==0)
                P.inOut->logMain <<"Another job is still loading the genome, waiting\n" <<flush;
            std::this_thread::sleep_for(std::chrono::seconds(pollSeconds));
        };
        if (nGenome!=shmLoadAcquire(shmNG)) {
            ostringstream errOut;
            errOut << "EXITING because of FATAL ERROR: the genome size did not match what we found in shared memory" << "\n" << flush;
            errOut << "SOLUTION: remove the shared memory chunk by running STAR with --genomeLoad Remove, and restart STAR" << flush;
            exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_INCONSISTENT_DATA, P);
        };
        if (nSAbyte!=shmLoadAcquire(shmNSA)){
            ostringstream errOut;
            errOut << "EXITING because of FATAL ERROR: the SA file size did not match what we found in shared memory" << "\n" << flush;
            errOut << "SOLUTION: remove the shared memory chunk by running STAR with --genomeLoad Remove, and restart STAR" << flush;
            exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_INCONSISTENT_DATA, P);
        };
        P.inOut->logMain << "Using shared memory for genome. key=0x" <<hex<<shmKey<<dec<< ";   shmid="<< sharedMemory->GetId() <<endl<<flush;
    };
    G1=shmStart+SHM_startG;
    SA.pointArray(G1+nGenome+L+L);
    char* shmNext=SA.charArray+nSAbyte;

    SAi.pointArray(shmNext);
};

void Genome::allocatePrivateGenome(uint64 L)
{//private genome copy, with room for sequence and junction insertion
    genomeInsertL=0;
    genomeInsertChrIndFirst=nChrReal;
    if (pGe.gFastaFiles.at(0)!="-") {//will insert sequences in the genome, now estimate the extra size
       uint64 oldlen=chrStart.back();//record the old length
       genomeInsertL=genomeScanFastaFiles(P, G, false, *this)-oldlen;
    };

    try {
        if (P.sjdbInsert.pass1 || P.sjdbInsert.pass2) {
            //reserve extra memory for insertion at the 1st and/or 2nd step
            nGenomeInsert=nGenome+genomeInsertL;
            nSAinsert=nSA+2*genomeInsertL;

            nGenomePass1=nGenomeInsert;
            nSApass1=nSAinsert;
            if (P.sjdbInsert.pass1) {
                nGenomePass1+=P.limit.sjdbInsertNsj*sjdbLength;
                nSApass1+=2*P.limit.sjdbInsertNsj*sjdbLength;
            };

            nGenomePass2=nGenomePass1;
            nSApass2=nSApass1;
            if (P.sjdbInsert.pass2) {
                nGenomePass2+=P.limit.sjdbInsertNsj*sjdbLength;
                nSApass2+=2*P.limit.sjdbInsertNsj*sjdbLength;
            };

            sequenceStorage=makeUninitArray<char>(nGenomePass2+L+L);
            G1=sequenceStorage.get();
            adviseHugePages(G1,nGenomePass2+L+L);

            SApass2.defineBits(GstrandBit+1,nSApass2);
            SApass2.allocateArray();

            SApass1.defineBits(GstrandBit+1,nSApass1);
            SApass1.pointArray(SApass2.charArray+SApass2.lengthByte-SApass1.lengthByte);

            SAinsert.defineBits(GstrandBit+1,nSAinsert);
            SAinsert.pointArray(SApass1.charArray+SApass1.lengthByte-SAinsert.lengthByte);

            SA.pointArray(SAinsert.charArray+SAinsert.lengthByte-SA.lengthByte);
        } else {//no sjdb insertions
            if (genomeInsertL==0) {// no sequence insertion, simple allocation
                sequenceStorage=makeUninitArray<char>(nGenome+L+L);
                G1=sequenceStorage.get();
                adviseHugePages(G1,nGenome+L+L);
                SA.allocateArray();
            } else {
                sequenceStorage=makeUninitArray<char>(nGenome+L+L+genomeInsertL);
                G1=sequenceStorage.get();
                adviseHugePages(G1,nGenome+L+L+genomeInsertL);
                SAinsert.defineBits(GstrandBit+1,nSA+2*genomeInsertL);//TODO: re-define GstrandBit if necessary
                SAinsert.allocateArray();
                SA.pointArray(SAinsert.charArray+SAinsert.lengthByte-SA.lengthByte);
            };
        };
        SAi.allocateArray();
        P.inOut->logMain <<"Shared memory is not used for genomes. Allocated a private copy of the genome.\n"<<flush;
    } catch (exception & exc) {
        ostringstream errOut;
        errOut <<"EXITING: fatal error trying to allocate genome arrays, exception thrown: "<<exc.what()<<endl;
        errOut <<"Possible cause 1: not enough RAM. Check if you have enough RAM " << nGenome+L+L+SA.lengthByte+SAi.lengthByte+2000000000 << " bytes\n";
        errOut <<"Possible cause 2: not enough virtual memory allowed with ulimit. SOLUTION: run ulimit -v " <<  nGenome+L+L+SA.lengthByte+SAi.lengthByte+2000000000<<endl <<flush;
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_MEMORY_ALLOCATION, P);
    };
};

void Genome::readIndexFiles(ifstream &GenomeIn, ifstream &SAin, ifstream &SAiIn, uint64 SAiInBytes, uint64 L, uint64 K)
{//read Genome, SA and the rest of SAindex into the allocated arrays
    P.inOut->logMain <<"Genome file size: "<<nGenome <<" bytes; state: good=" <<GenomeIn.good()\
            <<" eof="<<GenomeIn.eof()<<" fail="<<GenomeIn.fail()<<" bad="<<GenomeIn.bad()<<"\n"<<flush;
    P.inOut->logMain <<"Loading Genome ... " << flush;
    uint64 genomeReadBytesN=fstreamReadBig(GenomeIn,G,nGenome);
    if (genomeReadBytesN!=nGenome)
        exitDamagedIndex(P, pGe.gDir+"/Genome", "the file", nGenome, genomeReadBytesN);
    P.inOut->logMain <<"done! state: good=" <<GenomeIn.good()\
                     <<" eof="<<GenomeIn.eof()<<" fail="<<GenomeIn.fail()<<" bad="<<GenomeIn.bad()<<"; loaded "<<genomeReadBytesN<<" bytes\n" << flush;
    GenomeIn.close();

    for (uint64 ii=0;ii<L;ii++) {// attach a tail with the largest symbol
        G1[ii]=K-1;
        G[nGenome+ii]=K-1;
    };

    P.inOut->logMain <<"SA file size: "<<SA.lengthByte <<" bytes; state: good=" <<SAin.good()\
            <<" eof="<<SAin.eof()<<" fail="<<SAin.fail()<<" bad="<<SAin.bad()<<"\n"<<flush;
    P.inOut->logMain <<"Loading SA ... " << flush;
    genomeReadBytesN=fstreamReadBig(SAin,SA.charArray, SA.lengthByte);
    if (genomeReadBytesN!=SA.lengthByte)
        exitDamagedIndex(P, pGe.gDir+"/SA", "the file", SA.lengthByte, genomeReadBytesN);
    P.inOut->logMain <<"done! state: good=" <<SAin.good()\
            <<" eof="<<SAin.eof()<<" fail="<<SAin.fail()<<" bad="<<SAin.bad()<<"; loaded "<<genomeReadBytesN<<" bytes\n" << flush;
    SAin.close();

    P.inOut->logMain <<"Loading SAindex ... " << flush;
    const uint64 SAiReadBytes=fstreamReadBig(SAiIn,SAi.charArray, SAi.lengthByte);
    if (SAiReadBytes!=SAi.lengthByte)
        exitDamagedIndex(P, pGe.gDir+"/SAindex", "the file", SAiInBytes+SAi.lengthByte, SAiInBytes+SAiReadBytes);
    SAiInBytes += SAiReadBytes;
    P.inOut->logMain <<"done: "<<SAiInBytes<<" bytes\n" << flush;
};

void Genome::adjustWindowParameters()
{//window bin sizes follow the max intron / mate gap and the genome size
    if (P.align.intronMax==0 && P.align.matesGapMax==0) {
        P.inOut->logMain << "alignIntronMax=alignMatesGapMax=0, the max intron size will be approximately determined by (2^winBinNbits)*winAnchorDistNbins=" \
                << (1LLU<<P.win.binNbits)*P.win.anchorDistNbins <<endl;
    } else {
        //redefine winBinNbits
        P.win.binNbits = (uint64) floor( log2( max( max(4LLU,P.align.intronMax), (P.align.matesGapMax==0 ? 1000LLU : P.align.matesGapMax) ) /4 ) + 0.5);
        P.win.binNbits = max( P.win.binNbits, (uint64) floor(log2(nGenome/40000+1)+0.5) );
        //ISSUE - to be fixed in STAR3: if alignIntronMax>0 but alignMatesGapMax==0, winBinNbits will be defined by alignIntronMax
        P.inOut->logMain << "To accommodate alignIntronMax="<<P.align.intronMax<<" redefined winBinNbits="<< P.win.binNbits <<endl;
    };

    if (P.win.binNbits > pGe.gChrBinNbits) {
       P.inOut->logMain << "winBinNbits=" <<P.win.binNbits <<" > " << "pGe.gChrBinNbits=" << pGe.gChrBinNbits << "   redefining:\n";
       P.win.binNbits=pGe.gChrBinNbits;
       P.inOut->logMain << "winBinNbits=" <<P.win.binNbits <<endl;
    };

    if (!(P.align.intronMax==0 && P.align.matesGapMax==0)) {
        //redefine winFlankNbins,winAnchorDistNbins
        P.win.flankNbins=max(P.align.intronMax,P.align.matesGapMax)/(1LLU<<P.win.binNbits)+1;
        P.win.anchorDistNbins=2*P.win.flankNbins;
        P.inOut->logMain << "To accommodate alignIntronMax="<<P.align.intronMax<<" and alignMatesGapMax="<<P.align.matesGapMax<<\
                ", redefined winFlankNbins="<<P.win.flankNbins<<" and winAnchorDistNbins="<<P.win.anchorDistNbins<<endl;
    };

    P.win.binChrNbits=pGe.gChrBinNbits-P.win.binNbits;
    P.win.binN = nGenome/(1LLU << P.win.binNbits)+1;//this may be changed later
};

void Genome::loadOutputGenome(Parameters &P1)
{//SuperTranscriptome or transformed genome: load the genome that output coordinates are converted to
    if (pGe.gType==101) {//SuperTranscriptome
        superTranscriptomeStorage.reset(new SuperTranscriptome(P));
        superTr = superTranscriptomeStorage.get();
        superTr->load(G, chrStart, chrLength);

        //genomeOut
        P.pGeOut.gDir=pGe.gDir+"/fullGenome/";
        genomeOut.convYes=true;
        genomeOut.gapsAreJunctions=true;
        genomeOut.convFile=pGe.gDir+"/fullGenome/conversionToFullGenome.tsv";

        outputGenomeStorage.reset(new Genome(P,P.pGeOut));
        genomeOut.g = outputGenomeStorage.get();
        genomeOut.g->genomeOut=genomeOut;
        genomeOut.g->genomeOutLoad();
    };

    if (P1.pGe.transform.typeString=="Haploid") {
        pGe.transform.type=1;
    } else if (P1.pGe.transform.typeString=="Diploid") {
        pGe.transform.type=2;
    } else {//TODO check for wrong values
        pGe.transform.type=0;
    };

    if (pGe.transform.outYes) {
        if (pGe.transform.type == 0) {
            exitWithError("EXITING because of FATAL INPUT ERROR: outTransformOutput is set, but the genome " +pGe.gDir + " was generated without transformation\n"
                           + "SOLUTION: use the default--outTransformOutput None, or re-generate the genome with transformation options.\n"
                          ,std::cerr, P.inOut->logMain, EXIT_CODE_MEMORY_ALLOCATION, P);

        } else {//transform genome coordinates
            //genomeOut
            P.pGeOut.gDir=pGe.gDir+"/OriginalGenome/";
            genomeOut.convYes=true;
            genomeOut.gapsAreJunctions=false;
            genomeOut.convFile=pGe.gDir+"/transformGenomeBlocks.tsv";

            outputGenomeStorage.reset(new Genome(P,P.pGeOut));
            genomeOut.g = outputGenomeStorage.get();
            genomeOut.g->genomeOut=genomeOut;
            genomeOut.g->genomeOutLoad();
        };
    };
};

void Genome::loadSJDB(string &genDir)
{
    //splice junctions database
    if (nGenome==chrStart[nChrReal]) {//no sjdb
        sjdbN=0;
        sjGstart=chrStart[nChrReal]+1; //not sure why I need that
    } else {//there are sjdb chromosomes
        ifstream sjdbInfo((genDir+"/sjdbInfo.txt").c_str());
        if (sjdbInfo.fail()) {
            ostringstream errOut;
            errOut << "EXITING because of FATAL error, could not open file " << (genDir+"/sjdbInfo.txt") <<"\n";
            errOut << "SOLUTION: check that the path to genome files, specified in --genomeDir is correct and the files are present, and have user read permsissions\n" <<flush;
            exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
        };


        sjdbInfo >> sjdbN >> pGe.sjdbOverhang;
        P.inOut->logMain << "Processing splice junctions database sjdbN=" <<sjdbN<<",   pGe.sjdbOverhang=" <<pGe.sjdbOverhang <<" \n";

        sjChrStart=nChrReal;
        sjGstart=chrStart[sjChrStart];

        //fill the sj-db to genome translation array
        allocateJunctionAnnotations(sjdbN);
        allocateJunctionCoordinates(sjdbN);

        for (uint64 ii=0;ii<sjdbN;ii++) {//get the info about junctions from sjdbInfo.txt
            {
                uint16 d1,d2,d3,d4;
                sjdbInfo >> sjdbStart[ii] >> sjdbEnd[ii] >> d1 >> d2 >> d3 >> d4;
                sjdbMotif[ii]      = (uint8) d1;
                sjdbShiftLeft[ii]  = (uint8) d2;
                sjdbShiftRight[ii] = (uint8) d3;
                sjdbStrand[ii] = (uint8) d4;
            };
            sjDstart[ii]   = sjdbStart[ii]  - pGe.sjdbOverhang;
            sjAstart[ii]   = sjdbEnd[ii] + 1;
            if (sjdbMotif[ii]==0) {//shinon-canonical junctions back to their true coordinates
                sjDstart[ii] += sjdbShiftLeft[ii];
                sjAstart[ii] += sjdbShiftLeft[ii];
            };
        };
    };
};
