#include "Transcript.h"
bool Transcript::convertGenomeCigar(Genome &genOut, Transcript & A)
{
    auto &coBl=genOut.genomeOut.convBlocks;    
    auto cBit=coBl.begin();
    cBit = std::upper_bound(cBit, coBl.end(), std::array<uint64,3> {gStart,0,0},
                               [](const std::array<uint64,3> &t1, const std::array<uint64,3> &t2)
                               {
                                  return t1[0] < t2[0];
                               });
    --cBit;
using namespace std;
    uint64 icB = cBit-coBl.begin();
    
    A.gStart=gStart-coBl[icB][0]+coBl[icB][2];
    
    A.cigar.clear();
    A.cigar.reserve(cigar.size()+100);
    
    uint64 gEnd=gStart;
    for (uint32 iC=0; iC<cigar.size(); iC++) {
        auto cc=cigar[iC];        
        if (cc[0]==BAM_CIGAR_M || cc[0]==BAM_CIGAR_D || cc[0]==BAM_CIGAR_N) {
            uint64 gStart1=gEnd;
            gEnd += cc[1];
            uint64 bE;
            while (( bE=coBl[icB][0]+coBl[icB][1] ) <= gEnd) {
                uint32 len1 = (uint32)( bE-gStart1);
                
                A.cigar.push_back({cc[0], len1});
                
                len1 = (uint32)( coBl[icB+1][2]-coBl[icB][2]-coBl[icB][1] );
                
                A.cigar.push_back({BAM_CIGAR_N, len1});
                
                gStart1=bE;
                ++icB;
            };
            
            if (gEnd>gStart1)
                A.cigar.push_back({ cc[0], (uint32) (gEnd-gStart1) });
              
            if (gEnd<coBl[icB][0])
                --icB;
                
        } else {
            A.cigar.push_back(cc);
        };        
    };
    
    {
        auto c0=A.cigar.begin();
        for (auto c1=A.cigar.begin()+1; c1!=A.cigar.end(); c1++) {
            if ( c1[0][0]==c0[0][0] ) {
                c0[0][1] += c1[0][1];
            } else if ( c1[0][0]==BAM_CIGAR_N && c0[0][0]==BAM_CIGAR_I && c0[-1][0]==BAM_CIGAR_N){
                //NIN : add junction to the junction before I, since I placement does not matter
                //relying on I operation not being the first one, so c0 is at least cigar.begin+1
                c0[-1][1] += c1[0][1];
            } else{
                c0++;
                *c0=*c1;
            };
        };
        A.cigar.resize(c0+1-A.cigar.begin());
    };
     
    {
        if (A.cigar.back()[0] == BAM_CIGAR_N) {
            A.cigar.pop_back(); 
        };
        if (A.cigar.back()[0] == BAM_CIGAR_S && (*(A.cigar.end()-2))[0] == BAM_CIGAR_N) {
            A.cigar.erase(A.cigar.end()-2);
        };
    };
    
    {
        array<uint32,5> nOp={0,0,0,0,0};
        for (auto c1=A.cigar.begin(); c1!=A.cigar.end(); c1++) {
            nOp[(*c1)[0]] += (*c1)[1];
            if ( (*c1)[0] == BAM_CIGAR_M ) {
                if (nOp[BAM_CIGAR_M] >= genOut.P.align.SJDBoverhangMin)
                    break;
            } else if ( (*c1)[0]==BAM_CIGAR_N) {
                c1++;
                while ( (*c1)[0]!=BAM_CIGAR_M ) {
                    nOp[(*c1)[0]] += (*c1)[1];
                    c1++;
                };
                A.cigar.erase(A.cigar.begin(), c1-1);
                A.cigar.at(0)={BAM_CIGAR_S, nOp[BAM_CIGAR_M]+nOp[BAM_CIGAR_S]+nOp[BAM_CIGAR_I]};
                A.gStart += nOp[BAM_CIGAR_M]+nOp[BAM_CIGAR_D]+nOp[BAM_CIGAR_N];
                break;
            };
        };
    };
    
    {
        array<uint32,5> nOp={0,0,0,0,0};
        for (auto c1=A.cigar.end()-1; c1!=A.cigar.begin(); c1--) {
            nOp[(*c1)[0]] += (*c1)[1];
            if ( (*c1)[0] == BAM_CIGAR_M ) {
                if (nOp[BAM_CIGAR_M] >= genOut.P.align.SJDBoverhangMin)
                    break;
            } else if ( (*c1)[0]==BAM_CIGAR_N) {
                c1--;
                while ( (*c1)[0]!=BAM_CIGAR_M ) {
                    nOp[(*c1)[0]] += (*c1)[1];
                    c1--;
                };
                A.cigar.erase(c1+1, A.cigar.end());
                A.cigar.push_back({BAM_CIGAR_S, nOp[BAM_CIGAR_M]+nOp[BAM_CIGAR_S]+nOp[BAM_CIGAR_I]});
                break;
            };
        };
    };
    
    A.gLength=0;
    for (const auto &cc : A.cigar)
        if (cc[0]==BAM_CIGAR_M || cc[0]==BAM_CIGAR_D || cc[0]==BAM_CIGAR_N)
            A.gLength += cc[1];
        
    A.Str = Str;
    if (A.gStart >= genOut.genomeOut.nMinusStrandOffset) {
        A.Str = 1-A.Str;
        A.gStart = 2*genOut.genomeOut.nMinusStrandOffset - (A.gStart+A.gLength);
        std::reverse(A.cigar.begin(), A.cigar.end());
    };
        
    A.Chr = genOut.chrBin[A.gStart >> genOut.pGe.gChrBinNbits];
    
    return (true);
};
