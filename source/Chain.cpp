#include "Chain.h"
#include "streamFuns.h"
#include "serviceFuns.cpp"
using namespace std;
Chain::Chain(Parameters &Pin, string chainFileNameIn) : P(Pin), chainFileName(chainFileNameIn)
{
    chainLoad();
};

void Chain::chainLoad()
{
    ifstream streamIn = ifstrOpenOwned(chainFileName, ERROR_OUT, "SOLUTION: check path and permission for the chain file" + chainFileName, P);

    string chr1;

    while (streamIn.good())
    {
        string line1;
        getline(streamIn,line1);
        istringstream line1str(line1);

        vector <string>  fields(13);

        for (int ii=0;ii<4;ii++)
            line1str >> fields[ii];
        if (fields[0]=="")
        {
        } else if (fields[1]=="")
        {
            chrChains[chr1].bLen.push_back(std::stoi(fields[0]));
            chrChains[chr1].bN=chrChains[chr1].bLen.size();
        } else if (fields[3]=="")
        {
            chrChains[chr1].bLen.push_back(std::stoi(fields[0]));

            uint64 s=chrChains[chr1].bStart1.back() + chrChains[chr1].bLen.back() + std::stoi(fields[1]);
            chrChains[chr1].bStart1.push_back(s);

            s=chrChains[chr1].bStart2.back() + chrChains[chr1].bLen.back() + std::stoi(fields[2]);
            chrChains[chr1].bStart2.push_back(s);
        } else
        {

            for (int ii=4;ii<13;ii++)
                line1str >> fields[ii];

            chr1=fields[2];
            chrChains[chr1].chr1=chr1;
            chrChains[chr1].chr2=fields[7];
            chrChains[chr1].bStart1.push_back(std::stoi(fields[5]));
            chrChains[chr1].bStart2.push_back(std::stoi(fields[10]));
        };
    };
};

void Chain::liftOverGTF(string gtfFileName, string outFileName)
{
    ifstream streamIn = ifstrOpenOwned(gtfFileName, ERROR_OUT, "SOLUTION: check path and permission for the GTF file" + gtfFileName, P);
    ofstream streamOut = ofstrOpenOwned(outFileName, ERROR_OUT, P);
    ofstream streamOutUnlifted = ofstrOpenOwned(outFileName+".unlifted", ERROR_OUT, P);

    while (streamIn.good())
    {
        string line1;
        getline(streamIn,line1);
        istringstream line1str(line1);

        string chr1;
        line1str >> chr1;

        if (chr1=="" || chr1.substr(0,1)=="#")
            continue;

        if (chrChains.count(chr1)==0)
            exitWithError("GTF contains chromosome " + chr1 + " not present in the chain file " + chainFileName,std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);

        OneChain *ch1 = & chrChains[chr1];

        string str1,str2;
        line1str >> str1 >> str2;

        uint64 c1, c2[2];

        for (int ii=0;ii<2;ii++)
        {
            line1str >> c1;
            int32 i1 = binarySearch1a <uint64> (c1, ch1->bStart1.data(), ch1->bN);

            c2[ii]=(uint64) -1;

            if (i1>=0 && c1 < ch1->bStart1[i1]+ch1->bLen[i1])
            {
                c2[ii]=ch1->bStart2[i1] + c1 - ch1->bStart1[i1];
            } else
            {
                if (ii==0 && i1 < (int32) ch1->bN-1)
                {
                        c2[ii]=ch1->bStart2[i1+1];
                } else if (ii==1 && i1 >= 0)
                {
                    c2[ii]=ch1->bStart2[i1]+ch1->bLen[i1]-1;
                };
            };
        };
        if (c2[0]!=(uint64) -1 && c2[1]!=(uint64) -1 && c2[1]>=c2[0])
        {
            streamOut << ch1->chr2 <<"\t"<< str1 <<"\t"<< str2 <<"\t"<<c2[0] <<"\t"<< c2[1] << line1str.rdbuf() << "\n";
        } else {
            streamOutUnlifted << line1 <<"\n";
        };
    };
    ofstrClose(streamOutUnlifted, outFileName+".unlifted", ERROR_OUT, P);
    ofstrClose(streamOut, outFileName, ERROR_OUT, P);
};

