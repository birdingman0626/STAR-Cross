#include "samHeaders.h"
#include <iostream>
#include "BAMfunctions.h"
using namespace std;
void samHeaders(Parameters &P, Genome &genomeOut, Transcriptome &transcriptomeMain) 
{
    if ( P.quant.trSAM.bamYes) {
        ostringstream samHeaderStream;
        vector <uint64> trlength;
        for (uint32 ii=0;ii<transcriptomeMain.trID.size();ii++) {
            uint32 iex1=transcriptomeMain.trExI[ii]+transcriptomeMain.trExN[ii]-1;
            trlength.push_back(transcriptomeMain.exLenCum[iex1]+transcriptomeMain.exSE[2*iex1+1]-transcriptomeMain.exSE[2*iex1]+1);
            samHeaderStream << "@SQ\tSN:"<< transcriptomeMain.trID.at(ii) <<"\tLN:"<<trlength.back()<<"\n";
        };
        for (uint32 ii=0;ii<P.outSAMattrRGlineSplit.size();ii++) {
            samHeaderStream << "@RG\t" << P.outSAMattrRGlineSplit.at(ii) <<"\n";
        };
        requireBAMreferenceLengths(transcriptomeMain.trID, trlength, P.outQuantBAMfileName, P);
        if (!outBAMwriteHeader(P.inOut->outQuantBAMfile,samHeaderStream.str(),transcriptomeMain.trID,trlength))
            exitBAMwriteError("the BAM header of " + P.outQuantBAMfileName, P);
    };
    
    if (P.outSAMmode == "None" || P.outSAMtype[0] == "None") {
        return;
    };
    
    ostringstream samHeaderStream;
    
    for (uint64 ii=0;ii<genomeOut.nChrReal;ii++) {
        samHeaderStream << "@SQ\tSN:"<< genomeOut.chrName.at(ii) <<"\tLN:"<<genomeOut.chrLength[ii]<<"\n";
    };

    genomeOut.chrNameAll=genomeOut.chrName;
    genomeOut.chrLengthAll=genomeOut.chrLength;
    {
        ifstream extrastream (P.pGe.gDir + "/extraReferences.txt");
        while (extrastream.good()) {
            string line1;
            getline(extrastream,line1);
            istringstream stream1 (line1);
            string field1;
            stream1 >> field1;

            if (field1!="") {
                samHeaderStream << line1 <<"\n";

                stream1 >> field1;
                genomeOut.chrNameAll.push_back(field1.substr(3));
                stream1 >> field1;
                genomeOut.chrLengthAll.push_back((uint64) stoll(field1.substr(3)));
            };
        };
        extrastream.close();
    };

    if (P.outSAMheaderPG.at(0)!="-") {
        samHeaderStream << P.outSAMheaderPG.at(0);
        for (uint64 ii=1;ii<P.outSAMheaderPG.size(); ii++) {
            samHeaderStream << "\t" << P.outSAMheaderPG.at(ii);
        };
        samHeaderStream << "\n";
    };

    samHeaderStream << "@PG\tID:STAR\tPN:STAR\tVN:" << STAR_VERSION <<"\tCL:" << P.commandLineFull <<"\n";

    if (P.outSAMheaderCommentFile!="-") {
        ifstream comstream (P.outSAMheaderCommentFile);
        while (comstream.good()) {
            string line1;
            getline(comstream,line1);
            if (line1.find_first_not_of(" \t\n\v\f\r")!=std::string::npos) {
                samHeaderStream << line1 <<"\n";
            };
        };
        comstream.close();
    };


    for (uint32 ii=0;ii<P.outSAMattrRGlineSplit.size();ii++) {
        samHeaderStream << "@RG\t" << P.outSAMattrRGlineSplit.at(ii) <<"\n";
    };


    samHeaderStream <<  "@CO\t" <<"user command line: " << P.commandLine <<"\n";

    samHeaderStream << P.samHeaderExtra;

    if (P.outSAMheaderHD.at(0)!="-") {
        P.samHeaderHD = P.outSAMheaderHD.at(0);
        for (uint64 ii=1;ii<P.outSAMheaderHD.size(); ii++) {
            P.samHeaderHD +="\t" + P.outSAMheaderHD.at(ii);
        };
    } else {
        P.samHeaderHD = "@HD\tVN:1.4";
    };


    P.samHeader=P.samHeaderHD+"\n"+samHeaderStream.str();
    P.samHeaderSortedCoord=P.samHeaderHD + (P.outSAMheaderHD.size()==0 ? "" : "\tSO:coordinate") + "\n" + samHeaderStream.str();

    if (P.outSAMbool) {
        *P.inOut->outSAM << P.samHeader;
    };
    if (P.outBAMunsorted || P.outBAMcoord) //the sorted header is written after mapping; check before it starts
        requireBAMreferenceLengths(genomeOut.chrNameAll, genomeOut.chrLengthAll, P.outBAMunsorted ? P.outBAMfileUnsortedName : P.outBAMfileCoordName, P);
    if (P.outBAMunsorted){
        if (!outBAMwriteHeader(P.inOut->outBAMfileUnsorted,P.samHeader,genomeOut.chrNameAll,genomeOut.chrLengthAll))
            exitBAMwriteError("the BAM header of " + P.outBAMfileUnsortedName, P);
    };
};