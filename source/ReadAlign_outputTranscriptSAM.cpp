#include "ReadAlign.h"
#include "SequenceFuns.h"
#include "ErrorWarning.h"
using namespace std;

uint64 ReadAlign::outputTranscriptSAM(Transcript const &trOut, uint64 nTrOut, uint64 iTrOut, uint64 mateChr, uint64 mateStart, char mateStrand, int unmapTypeArg, bool *mateMap, ostream *outStream) {

    if (P.outSAMmode=="None") return 0;

    uint64 outStreamPos0=(uint64)outStream->tellp();

    if (unmapTypeArg>=0) {
        samUnmappedMates(trOut, unmapTypeArg, mateMap, outStream);
        return (uint64)outStream->tellp()-outStreamPos0;
    };

    bool flagPaired = P.readNmates==2;

    uint64 iExMate;
    uint64 nMates=1;
    for (iExMate=0;iExMate<trOut.nExons-1;iExMate++) {
        if (trOut.canonSJ[iExMate]==-3){
            nMates=2;
            break;
        };
    };

    uint64 samFlagCommon=0;
    if (flagPaired) {
        samFlagCommon=0x0001;
        if (iExMate==trOut.nExons-1) {
            if (mateChr>genOut.nChrReal) samFlagCommon+=0x0008;
        } else {
            if (P.align.endsProtrude.concordantPair ||
                ( (trOut.exons[0][EX_G] <= trOut.exons[iExMate+1][EX_G]+trOut.exons[0][EX_R]) &&
                   (trOut.exons[iExMate][EX_G]+trOut.exons[iExMate][EX_L] <= trOut.exons[trOut.nExons-1][EX_G]+Lread-trOut.exons[trOut.nExons-1][EX_R]) )  ) {
                samFlagCommon+=0x0002;
            };
        };
    };

    if (readFilter=='Y') samFlagCommon+=0x200;

    uint64 Str= trOut.Str;
    uint64 leftMate= flagPaired ? Str : 0;

    if (P.outSAMattrPresent.MC) {
        calcCIGAR(trOut, nMates, iExMate, leftMate);
    };

    for (uint64 imate=0;imate<nMates;imate++) {
        uint64 samFLAG=samFlagCommon;

        uint64 iEx1 = (imate==0 ? 0 : iExMate+1);
        uint64 iEx2 = (imate==0 ? iExMate : trOut.nExons-1);
        uint64 Mate=trOut.exons[iEx1][EX_iFrag];

        if (Mate==0) {
            samFLAG|= Str*0x10;
            if (nMates==2) samFLAG|= (1-Str)*0x20;
        } else {
            samFLAG|= (1-Str)*0x10;
            if (nMates==2) samFLAG|= Str*0x20;
        };

        if (flagPaired) {
            samFLAG|= (Mate==0 ? 0x0040 : 0x0080);
            if (nMates==1 && mateStrand==1) samFLAG|=0x20;
        };

        if (!trOut.primaryFlag) samFLAG|=0x100;

        string CIGAR, SJmotif, SJintron;
        samCIGARandJunctions(trOut, iEx1, iEx2, Mate, leftMate, CIGAR, SJmotif, SJintron);

        char seqMate[DEF_readSeqLengthMax+1], qualMate[DEF_readSeqLengthMax+1];
        char *seqOut=NULL, *qualOut=NULL;

        if ( Mate==Str)  {
            seqOut=Read0[Mate];
            qualOut=Qual0[Mate];
        } else {
            revComplementNucleotides(Read0[Mate], seqMate, readLengthOriginal[Mate]);
            seqMate[readLengthOriginal[Mate]]=0;
            for (uint64 ii=0;ii<readLengthOriginal[Mate]; ii++) qualMate[ii]=Qual0[Mate][readLengthOriginal[Mate]-1-ii];
            qualMate[readLengthOriginal[Mate]]=0;
            seqOut=&seqMate[0];
            qualOut=&qualMate[0];
        };

        int MAPQ=P.output.uniqueMapq;
        if (nTrOut>=5) {
            MAPQ=0;
        } else if (nTrOut>=3) {
            MAPQ=1;
        } else if (nTrOut==2) {
            MAPQ=3;
        };

        *outStream << readName+1 <<"\t"<< ((samFLAG & P.outSAMflagAND) | P.outSAMflagOR) <<"\t"<< genOut.chrName[trOut.Chr] <<"\t"<< trOut.exons[iEx1][EX_G] + 1 - genOut.chrStart[trOut.Chr]
                <<"\t"<< MAPQ <<"\t"<< CIGAR;

        if (nMates>1) {
            *outStream <<"\t"<< "=" <<"\t"<< trOut.exons[(imate==0 ? iExMate+1 : 0)][EX_G]+  1 - genOut.chrStart[trOut.Chr]
                     <<"\t"<< (imate==0? "":"-") << trOut.exons[trOut.nExons-1][EX_G]+trOut.exons[trOut.nExons-1][EX_L]-trOut.exons[0][EX_G];
        } else if (mateChr<genOut.nChrReal){
            *outStream <<"\t"<< genOut.chrName[mateChr] <<"\t"<< mateStart+1-genOut.chrStart[mateChr] <<"\t"<< 0;
        } else {
            *outStream <<"\t"<< "*" <<"\t"<< 0 <<"\t"<< 0;
        };

        *outStream <<"\t"<< seqOut;

        if (readFileType==2 && P.outSAMmode != "NoQS") {
            *outStream <<"\t"<< qualOut ;
        } else {
            *outStream <<"\t"<< "*";
        };

        uint64 tagNM=0;
        string tagMD("");
        if (P.outSAMattrPresent.NM || P.outSAMattrPresent.MD) samTextNM_MD(trOut, iEx1, iEx2, tagNM, tagMD);

        samAttributes(trOut, nTrOut, iTrOut, imate, nMates, SJmotif, SJintron, tagNM, tagMD, outStream);

        if (P.readFiles.typeN==10 && !readNameExtra[imate].empty()) {
             *outStream << "\t" << readNameExtra.at(imate);
        };

        *outStream << "\n";
    };

    return (uint64)outStream->tellp()-outStreamPos0;
};

void ReadAlign::samUnmappedMates(Transcript const &trOut, int unmapTypeArg, bool *mateMap, ostream *outStream)
{
    for (uint64 imate=0;imate<P.readNmates;imate++) {
        if (mateMap[imate]) continue;
        uint16 samFLAG=0x4;
        if (P.readNmates==2) {
            samFLAG|=0x1 + (imate==0 ? 0x40 : 0x80);
            if (mateMap[1-imate]) {
                if ( trOut.Str != (1-imate) ) {
                    samFLAG|=0x20;
                };
            } else {
                samFLAG|=0x8;
            };
        };

        if (readFilter=='Y')
            samFLAG|=0x200;

        if (mateMap[1-imate] && !trOut.primaryFlag && P.outSAMunmapped.keepPairs) {
            samFLAG|=0x100;
        };

        *outStream << readName+1 <<"\t"<< samFLAG
                <<"\t"<< '*' <<"\t"<< '0' <<"\t"<< '0' <<"\t"<< '*';

        if (mateMap[1-imate]) {
            *outStream <<"\t"<< genOut.chrName[trOut.Chr] <<"\t"<< trOut.exons[0][EX_G] + 1 - genOut.chrStart[trOut.Chr];
        } else {
            *outStream <<"\t"<< '*' <<"\t"<< '0';
        };

        *outStream <<"\t"<< '0' <<"\t"<< Read0[imate] <<"\t"<< (readFileType==2 ? Qual0[imate]:"*")
                <<"\tNH:i:0" <<"\tHI:i:0" <<"\tAS:i:"<<trOut.maxScore <<"\tnM:i:"<<trOut.nMM<<"\tuT:A:" <<unmapTypeArg;
        if (!P.outSAMattrRG.empty()) *outStream<< "\tRG:Z:" <<P.outSAMattrRG.at(readFilesIndex);

        if (P.readFiles.typeN==10 && !readNameExtra[imate].empty()) {
            *outStream << "\t" <<readNameExtra[imate];
        };
        *outStream <<"\n";
    };
}

void ReadAlign::samCIGARandJunctions(Transcript const &trOut, uint64 iEx1, uint64 iEx2, uint64 Mate, uint64 leftMate, string &CIGAR, string &SJmotif, string &SJintron)
{
    samStreamCIGAR.str(std::string());
    samStreamSJmotif.str(std::string());
    samStreamSJintron.str(std::string());

    const uint64 trimL=leftClip(Mate, trOut.Str);
    uint64 trimL1 = trimL + trOut.exons[iEx1][EX_R] - (trOut.exons[iEx1][EX_R]<readLength[leftMate] ? 0 : readLength[leftMate]+1);
    if (trimL1>0) {
        samStreamCIGAR << trimL1 << "S";
    };

    for (uint64 ii=iEx1;ii<=iEx2;ii++) {
        if (ii>iEx1) {
            uint64 gapG=trOut.exons[ii][EX_G]-(trOut.exons[ii-1][EX_G]+trOut.exons[ii-1][EX_L]);
            uint64 gapR=trOut.exons[ii][EX_R]-trOut.exons[ii-1][EX_R]-trOut.exons[ii-1][EX_L];
            if (gapR>0){
                samStreamCIGAR << gapR << "I";
            };
            if (trOut.canonSJ[ii-1]>=0 || trOut.sjAnnot[ii-1]==1) {
                samStreamCIGAR << gapG << "N";
                samStreamSJmotif <<','<< trOut.canonSJ[ii-1] + (trOut.sjAnnot[ii-1]==0 ? 0 : SJ_SAM_AnnotatedMotifShift);
                samStreamSJintron <<','<< trOut.exons[ii-1][EX_G] + trOut.exons[ii-1][EX_L] + 1 - genOut.chrStart[trOut.Chr] <<','
                               << trOut.exons[ii][EX_G] - genOut.chrStart[trOut.Chr];
            } else if (gapG>0) {
                samStreamCIGAR << gapG << "D";
            };
        };
        samStreamCIGAR << trOut.exons[ii][EX_L] << "M";
    };

    SJmotif = samStreamSJmotif.str();
    SJintron = samStreamSJintron.str();
    if (SJmotif.length()==0) {
        SJmotif=",-1";
        SJintron=",-1";
    };

    uint64 trimR1=(trOut.exons[iEx1][EX_R]<readLength[leftMate] ?
        readLengthOriginal[leftMate] : readLength[leftMate]+1+readLengthOriginal[Mate])
        - trOut.exons[iEx2][EX_R]-trOut.exons[iEx2][EX_L] - trimL;
    if ( trimR1 > 0 ) {
        samStreamCIGAR << trimR1 << "S";
    };
    CIGAR=samStreamCIGAR.str();
}

void ReadAlign::samTextNM_MD(Transcript const &trOut, uint64 iEx1, uint64 iEx2, uint64 &tagNM, string &tagMD)
{
    char* R=Read1[trOut.roStr==0 ? 0:2];
    uint64 matchN=0;
    for (uint64 iex=iEx1;iex<=iEx2;iex++) {
        for (uint64 ii=0;ii<trOut.exons[iex][EX_L];ii++) {
            char r1 = R[ii+trOut.exons[iex][EX_R]];
            char g1 = genOut.G[ii+trOut.exons[iex][EX_G]];
            if ( r1!=g1 || r1==4 || g1==4) {
                ++tagNM;
                tagMD+=to_string(matchN);
                tagMD+=P.genomeNumToNT[(uint8) g1];
                matchN=0;
            } else {
                matchN++;
            };
        };
        if (iex<iEx2) {
            if (trOut.canonSJ[iex]==-1) {
                tagNM+=trOut.exons[iex+1][EX_G]-(trOut.exons[iex][EX_G]+trOut.exons[iex][EX_L]);
                tagMD+=to_string(matchN) + "^";
                for (uint64 ii=trOut.exons[iex][EX_G]+trOut.exons[iex][EX_L];ii<trOut.exons[iex+1][EX_G];ii++) {
                    tagMD+=P.genomeNumToNT[(uint8) genOut.G[ii]];
                };
                matchN=0;
            } else if (trOut.canonSJ[iex]==-2) {
                tagNM+=trOut.exons[iex+1][EX_R]-trOut.exons[iex][EX_R]-trOut.exons[iex][EX_L];
            };
        };
    };
    tagMD+=to_string(matchN);
}

void ReadAlign::samAttributes(Transcript const &trOut, uint64 nTrOut, uint64 iTrOut, uint64 imate, uint64 nMates, const string &SJmotif, const string &SJintron,
                              uint64 tagNM, const string &tagMD, ostream *outStream)
{
    for (uint64 ii=0;ii<P.outSAMattrOrder.size();ii++) {
        switch (P.outSAMattrOrder[ii]) {
            case ATTR_NH:
                *outStream <<"\tNH:i:" << nTrOut;
                break;
            case ATTR_HI:
                *outStream <<"\tHI:i:"<<iTrOut+P.outSAMattrIHstart;
                break;
            case ATTR_AS:
                *outStream<<"\tAS:i:"<<trOut.maxScore;
                break;
            case ATTR_nM:
                *outStream<<"\tnM:i:"<<trOut.nMM;
                break;
            case ATTR_jM:
                *outStream<<"\tjM:B:c"<< SJmotif;
                break;
            case ATTR_jI:
                *outStream<<"\tjI:B:i"<< SJintron;
                break;
            case ATTR_XS:
                if (trOut.sjMotifStrand==1) {
                    *outStream<<"\tXS:A:+";
                } else if (trOut.sjMotifStrand==2) {
                    *outStream<<"\tXS:A:-";
                };
                break;
            case ATTR_NM:
                *outStream<< "\tNM:i:" <<tagNM;
                break;
            case ATTR_MD:
                *outStream<< "\tMD:Z:" <<tagMD;
                break;
            case ATTR_RG:
                *outStream<< "\tRG:Z:" <<P.outSAMattrRG.at(readFilesIndex);
                break;
            case ATTR_MC:
                if (nMates>1) {
                    *outStream<< "\tMC:Z:" <<matesCIGAR[1-imate];
                };
                break;
            case ATTR_ha:
                if (mapGen.pGe.transform.type==2) {
                    *outStream<< "\tha:i:" <<trOut.haploType;
                };
                break;

            case ATTR_ch:
            case ATTR_CR:
            case ATTR_CY:
            case ATTR_UR:
            case ATTR_UY:
            case ATTR_CB:
            case ATTR_UB:
            case ATTR_sM:
            case ATTR_sS:
            case ATTR_sQ:
            case ATTR_rB:
            case ATTR_vG:
            case ATTR_vA:
            case ATTR_GX:
            case ATTR_GN:
                break;
            case ATTR_vW:
                if (waspType!=-1)
                    *outStream << "\tvW:i:" << (int32) waspType;
                break;
            default:
                ostringstream errOut;
                errOut <<"EXITING because of FATAL error: unknown/unimplemented SAM atrribute (tag): "<<P.outSAMattrOrder[ii] <<"\n";
                errOut <<"SOLUTION: contact Alex Dobin at dobin@cshl.edu\n";
                exitWithError(errOut.str(), std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
        };
    };
}
