#include "Genome.h"
#include "SuffixArrayFuns.h"
#include "PackedArray.h"
#include "ErrorWarning.h"
#include "streamFuns.h"
#include "SharedMemory.h"
#include "genomeScanFastaFiles.h"
#include "systemFunctions.h"

#include <time.h>
#include <cmath>
#ifdef _WIN32
    #include "wincompat.h"
#else
    #include <unistd.h>
#endif
#include <sys/stat.h>
#include "uninitArray.h"
using namespace std;
Genome::Genome (Parameters &P, ParametersGenome &pGe): shmStart(NULL), P(P), pGe(pGe), sharedMemory(NULL)
{
#ifdef _WIN32
    // st_ino is always 0 on Windows NTFS; derive shmKey from path hash instead
    shmKey = 0;
    for (size_t i = 0; i < pGe.gDir.size(); i++)
        shmKey = shmKey * 31 + pGe.gDir[i];
#else
    struct stat stbuf{};
    stat(pGe.gDir.c_str(), &stbuf);
    shmKey=stbuf.st_ino;
#endif
    genomeOut.g=this;//will change if genomeOut is different from genomeMain
    genomeOut.convYes=false;
    sjdbOverhang = pGe.sjdbOverhang; //will be re-defined later if another value was used for the generated genome
    sjdbLength = pGe.sjdbOverhang==0 ? 0 : pGe.sjdbOverhang*2+1;
};

Genome::Genome(const Genome& s, Snapshot)
    : shmKey(s.shmKey), shmStart(s.shmStart), P(s.P), pGe(s.pGe), sharedMemory(s.sharedMemory),
      G(s.G), G1(s.G1), nGenome(s.nGenome), nG1alloc(s.nG1alloc),
      SA(s.SA), SAinsert(s.SAinsert), SApass1(s.SApass1), SApass2(s.SApass2), SAi(s.SAi), Var(s.Var),
      nGenomeInsert(s.nGenomeInsert), nGenomePass1(s.nGenomePass1), nGenomePass2(s.nGenomePass2),
      nSAinsert(s.nSAinsert), nSApass1(s.nSApass1), nSApass2(s.nSApass2),
      chrStart(s.chrStart), chrLength(s.chrLength), chrLengthAll(s.chrLengthAll),
      genomeChrBinNbases(s.genomeChrBinNbases), chrBinN(s.chrBinN), chrBin(s.chrBin),
      chrName(s.chrName), chrNameAll(s.chrNameAll), chrNameIndex(s.chrNameIndex),
      genomeSAindexStart(s.genomeSAindexStart), nSA(s.nSA), nSAbyte(s.nSAbyte), nChrReal(s.nChrReal),
      nGenome2(s.nGenome2), nSA2(s.nSA2), nSAbyte2(s.nSAbyte2), nChrReal2(s.nChrReal2), nSAi(s.nSAi),
      GstrandBit(s.GstrandBit), SAiMarkNbit(s.SAiMarkNbit), SAiMarkAbsentBit(s.SAiMarkAbsentBit),
      GstrandMask(s.GstrandMask), SAiMarkAbsentMask(s.SAiMarkAbsentMask), SAiMarkAbsentMaskC(s.SAiMarkAbsentMaskC),
      SAiMarkNmask(s.SAiMarkNmask), SAiMarkNmaskC(s.SAiMarkNmaskC), sjdbOverhang(s.sjdbOverhang), sjdbLength(s.sjdbLength),
      sjChrStart(s.sjChrStart), sjdbN(s.sjdbN), sjGstart(s.sjGstart),
      sjDstart(s.sjDstart), sjAstart(s.sjAstart), sjStr(s.sjStr), sjdbStart(s.sjdbStart), sjdbEnd(s.sjdbEnd),
      sjdbMotif(s.sjdbMotif), sjdbShiftLeft(s.sjdbShiftLeft), sjdbShiftRight(s.sjdbShiftRight), sjdbStrand(s.sjdbStrand),
      genomeInsertL(s.genomeInsertL), genomeInsertChrIndFirst(s.genomeInsertChrIndFirst),
      superTr(s.superTr), genomeOut(s.genomeOut)
{}

void Genome::releaseSharedMemory() {
    sharedMemoryStorage.reset();
    sharedMemory=nullptr;
    shmStart=nullptr;
}

void Genome::freeMemory(){//free big chunks of memory used by genome and suffix array

    if (pGe.gLoad=="NoSharedMemory") {//can deallocate only for non-shared memory
        sequenceStorage.reset();
        G=G1=nullptr;
        SA.deallocateArray();
        SAinsert.deallocateArray();
        SApass1.deallocateArray();
        SApass2.deallocateArray();
        SAi.deallocateArray();

        P.inOut->logMain << "RAM after freeing genome index memory:\n"
                         <<  linuxProcMemory() << flush;

    };
};

uint64 Genome::OpenStream(string name, ifstream & stream, uint64 size)
{
    stream.open((pGe.gDir+ "/" +name).c_str(), ios::binary);
    if (!stream.good()) {
        ostringstream errOut;
        errOut << "EXITING because of FATAL ERROR: could not open genome file: "<< pGe.gDir << "/" << name <<"\n";
        errOut << "SOLUTION: check that the path to genome files, specified in --genomeDir is correct and the files are present, and have user read permissions\n" <<flush;
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_GENOME_FILES, P);
    };


    if (size>0) {
        P.inOut->logMain << name << ": size given as a parameter = " << size <<"\n";
    } else {
        P.inOut->logMain << "Checking " << name << " size";
        stream.seekg (0, ios::end);
        int64 size1 = stream.tellg();
        if (size1<=0) {
            ostringstream errOut;
            errOut << "EXITING because of FATAL ERROR: failed reading from genome file: "<< pGe.gDir << "/" << name <<"\n";
            errOut << "SOLUTION: re-generate the genome index\n";
            exitWithError(errOut.str(),std::cerr, P.inOut->logMain, 1, P);
        };
        size=(uint64) size1;
        stream.clear();
        stream.seekg (0, ios::beg);
        P.inOut->logMain << "file size: "<< size <<" bytes; state: good=" <<stream.good()\
                <<" eof="<<stream.eof()<<" fail="<<stream.fail()<<" bad="<<stream.bad()<<"\n"<<flush;
    };

    return size;
};



void Genome::HandleSharedMemoryException(const SharedMemoryException & exc, uint64 shmSize)
{
    ostringstream errOut;
    errOut << "Shared memory error: " << exc.GetErrorCode() << ", errno: " << strerror(exc.GetErrorDetail()) << "(" << errno << ")" << endl;

    int exitCode = EXIT_CODE_SHM;
    switch (exc.GetErrorCode())
    {
        case EOPENFAILED:
            errOut << "EXITING because of FATAL ERROR: problems with shared memory: error from shmget() or shm_open()." << endl << flush;
            errOut << "SOLUTION: check shared memory settings as explained in STAR manual, OR run STAR with --genomeLoad NoSharedMemory to avoid using shared memory" << endl << flush;
            break;
        case EEXISTS:
            errOut << "EXITING: fatal error from shmget() trying to allocate shared memory piece." << endl;
            errOut << "Possible cause 1: not enough RAM. Check if you have enough RAM of at least " << shmSize+2000000000 << " bytes" << endl;
            errOut << "Possible cause 2: not enough virtual memory allowed with ulimit. SOLUTION: run ulimit -v " <<  shmSize+2000000000 << endl;
            errOut << "Possible cause 3: allowed shared memory size is not large enough. SOLUTIONS: (i) consult STAR manual on how to increase shared memory allocation; " \
            "(ii) ask your system administrator to increase shared memory allocation; (iii) run STAR with --genomeLoad NoSharedMemory" << endl<<flush;
            break;
        case EFTRUNCATE:
            errOut << "EXITING: fatal error from ftruncate() error shared memory."  << endl;
            errOut << "Possible cause 1: not enough RAM. Check if you have enough RAM of at least " << shmSize+2000000000 << " bytes" << endl << flush;
            exitCode = EXIT_CODE_MEMORY_ALLOCATION;
            break;
        case EMAPFAILED:
            errOut << "EXITING because of FATAL ERROR: problems with shared memory: error from shmat() while trying to get address of the shared memory piece." << endl << flush;
            errOut << "SOLUTION: check shared memory settings as explained in STAR manual, OR run STAR with --genomeLoad NoSharedMemory to avoid using shared memory" << endl << flush;
            break;
        case ECLOSE:
            errOut << "EXITING because of FATAL ERROR: could not close the shared memory object." << endl << flush;
            break;
        case EUNLINK:
            #ifdef POSIX_SHARED_MEM
            errOut << "EXITING because of FATAL ERROR:  could not delete the shared object." << endl << flush;
            #else
            errOut << "EXITING because of FATAL ERROR: problems with shared memory: error from shmctl() while trying to remove shared memory piece." << endl << flush;
            errOut << "SOLUTION: check shared memory settings as explained in STAR manual, OR run STAR with --genomeLoad NoSharedMemory to avoid using shared memory" << endl << flush;
            #endif
            break;
        case EKEYCOLLISION:
            errOut << "EXITING because of FATAL ERROR: the shared memory key of this genome (0x" << hex << shmKey << dec << ", the inode number of --genomeDir) "
                   << "collides with the usage counter of another genome directory whose inode number is one lower (or vice versa)." << endl;
            errOut << "SOLUTION: copy the genome to a new directory (it gets a new inode number), OR run STAR with --genomeLoad NoSharedMemory" << endl << flush;
            break;
        case ELOCK:
            errOut << "EXITING because of FATAL ERROR: could not use the SysV semaphore that coordinates jobs sharing this genome (semget/semop)." << endl;
            errOut << "SOLUTION: check the SysV semaphore limits (kernel.sem on Linux, kern.sysv.sem* on macOS) and permissions, OR run STAR with --genomeLoad NoSharedMemory" << endl << flush;
            break;
        default:
            errOut << "EXITING because of FATAL ERROR: There was an issue with the shared memory allocation. Try running STAR with --genomeLoad NoSharedMemory to avoid using shared memory.";
            break;
    }

    try
    {
        releaseSharedMemory(); // a failed attach is not authority to remove another job's data
    }
    catch(const std::exception& error)
    {// report it with the original failure, which stays the exit reason
        errOut << "Releasing the shared memory also failed: " << error.what() << endl;
    }
    catch(...)
    {}

    exitWithError(errOut.str(),std::cerr, P.inOut->logMain, exitCode, P);
};

//////////////////////////////////////////////////////////////////////////////////////////
// One number per line of a chromosome table; STAR read them with >> unchecked, so a non-number or a
// missing line loaded as 0 or garbage and mapped, or crashed.
static void readChrTable(Parameters &P, std::ifstream &in, const std::string &file, std::vector<uint64> &values, uint64 n) {
    for (uint64 ii=0; ii<n; ii++) {
        if (!(in >> values[ii])) {
            std::ostringstream errOut;
            errOut << "EXITING because of FATAL ERROR: genome file " << file << " is damaged: it should hold " << n
                   << " numbers, one per line, but number " << ii+1 << " is missing or not a number\n"
                   << "SOLUTION: copy the genome directory again, or re-generate it with --runMode genomeGenerate\n";
            exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_GENOME_FILES, P);
        };
    };
}

void Genome::chrInfoLoad() {//find chrStart,Length,nChr from Genome G

    //load chr names
    ifstream chrStreamIn ( (pGe.gDir+"/chrName.txt").c_str() );
    if (chrStreamIn.fail()) {
        ostringstream errOut;
        errOut << "EXITING because of FATAL error, could not open file " << (pGe.gDir+"/chrName.txt") <<"\n";
        errOut << "SOLUTION: re-generate genome files with STAR --runMode genomeGenerate\n";
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
    };

    char chrInChar[1000];

    while (chrStreamIn.good()) {
        string chrIn;
        chrStreamIn.getline(chrInChar,1000);
        chrIn=chrInChar;
        if (chrIn=="") break;
        chrName.push_back(chrIn);
    };
    chrStreamIn.close();
    nChrReal=chrName.size();

    P.inOut->logMain << "Number of real (reference) chromosomes= " << nChrReal <<"\n"<<flush;
    chrStart.resize(nChrReal+1);
    chrLength.resize(nChrReal);

    //load chr lengths
    chrStreamIn.open( (pGe.gDir+"/chrLength.txt").c_str() );
    if (chrStreamIn.fail()) {
        ostringstream errOut;
        errOut << "EXITING because of FATAL error, could not open file " << (pGe.gDir+"/chrLength.txt") <<"\n";
        errOut << "SOLUTION: re-generate genome files with STAR --runMode genomeGenerate\n";
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
    };

    readChrTable(P, chrStreamIn, pGe.gDir+"/chrLength.txt", chrLength, nChrReal);
    chrStreamIn.close();

    //load chr starts
    chrStreamIn.open( (pGe.gDir+"/chrStart.txt").c_str() );
    if (chrStreamIn.fail()) {
        ostringstream errOut;
        errOut << "EXITING because of FATAL error, could not open file " << (pGe.gDir+"/chrStart.txt") <<"\n";
        errOut << "SOLUTION: re-generate genome files with STAR --runMode genomeGenerate\n";
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
    };

    readChrTable(P, chrStreamIn, pGe.gDir+"/chrStart.txt", chrStart, nChrReal+1);
    chrStreamIn.close();

    //log
    for (uint64 ii=0; ii<nChrReal;ii++) {
        P.inOut->logMain << ii+1 <<"\t"<< chrName[ii] <<"\t"<<chrLength[ii]<<"\t"<<chrStart[ii]<<"\n"<<flush;
        chrNameIndex[chrName[ii]]=ii;
    };

    //chr sets
    for (auto &cm: pGe.chrSet.mitoStrings) {
        uint64 ind1 = std::find(chrName.begin(), chrName.end(), cm) - chrName.begin();
        pGe.chrSet.mito.insert(ind1);
    };

};

//////////////////////////////////////////////////////////
void Genome::chrBinFill() {
    chrBinN = chrStart[nChrReal]/genomeChrBinNbases+1;
    chromosomeBinStorage.emplace_back(makeUninitArray<uint64>(chrBinN));
    chrBin = chromosomeBinStorage.back().get();
    for (uint64 ii=0, ichr=1; ii<chrBinN; ++ii) {
        if (ii*genomeChrBinNbases>=chrStart[ichr]) ichr++;
        chrBin[ii]=ichr-1;
    };
};

//////////////////////////////////////////////////////////
void Genome::initializeVariation(bool enabled) {
    variationStorage.reset(new Variation(P, chrStart, chrNameIndex, enabled));
    Var = variationStorage.get();
}

void Genome::allocateSAindexStarts(uint64 count) {
    suffixIndexStartStorage.emplace_back(makeUninitArray<uint64>(count));
    genomeSAindexStart = suffixIndexStartStorage.back().get();
}

void Genome::allocateJunctionAnnotations(uint64 count) {
    // Retain prior tables while insertion-time snapshots still borrow them.
    auto storage = std::make_unique<JunctionStorage>();
    storage->start=makeUninitArray<uint64>(count);
    storage->end=makeUninitArray<uint64>(count);
    storage->motif=makeUninitArray<uint8>(count);
    storage->shiftLeft=makeUninitArray<uint8>(count);
    storage->shiftRight=makeUninitArray<uint8>(count);
    storage->strand=makeUninitArray<uint8>(count);
    junctionStorage.push_back(std::move(storage));
    auto& current = *junctionStorage.back();
    sjdbStart=current.start.get(); sjdbEnd=current.end.get();
    sjdbMotif=current.motif.get(); sjdbShiftLeft=current.shiftLeft.get();
    sjdbShiftRight=current.shiftRight.get(); sjdbStrand=current.strand.get();
}

void Genome::allocateJunctionCoordinates(uint64 count) {
    auto& current = *junctionStorage.back();
    current.donor=makeUninitArray<uint64>(count); current.acceptor=makeUninitArray<uint64>(count);
    sjDstart=current.donor.get(); sjAstart=current.acceptor.get();
}

std::unique_ptr<char[]> Genome::genomeSequenceAllocate(uint64 nGenomeIn, uint64 &nG1allocOut, char*& Gout, char*& G1out)
{
    nG1allocOut=(nGenomeIn + 100)*2; //extra 100 bytes at the beginning, just in case
    
    if (P.limit.genomeGenerateRAM < (nG1allocOut+nG1allocOut/3)) {//allocate nG1alloc/3 for SA generation
        ostringstream errOut;
        errOut <<"EXITING because of FATAL PARAMETER ERROR: limitGenomeGenerateRAM="<< (P.limit.genomeGenerateRAM) <<"is too small for your genome\n";
        errOut <<"SOLUTION: please specify --limitGenomeGenerateRAM not less than "<< nG1allocOut+nG1allocOut/3 <<" and make that much RAM available \n";
        exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
    };    
    
    auto storage=makeUninitArray<char>(nG1allocOut);
    G1out=storage.get();
    Gout=G1out+100;

    memset(G1out,GENOME_spacingChar,nG1allocOut);//initialize to K-1 all bytes
    return storage;
};
