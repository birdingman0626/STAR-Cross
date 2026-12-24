#include "SoloBarcode.h"
#include <array>
using namespace std;
bool SoloBarcode::extractBarcode(string &seqIn, string &qualIn, const uint32 adapterStart, string &bSeq, string &bQual)
{
    array<int32,2> pos={0,0};
    for (uint32 ii=0; ii<2; ii++) {
        switch (anchorType[ii]) {
            case 0:
                pos[ii]=0;
                break;
            case 1:
                pos[ii]=seqIn.size()-1;
                break;
            case 2:
                pos[ii]=(int32)adapterStart;
                break;
            case 3:
                pos[ii]=(int32)adapterStart+adapterLength-1;
                break;
        };
        pos[ii]+=anchorDist[ii];
    };
                
    bSeq="";
    bQual="";
    if (pos[0]<0 || pos[1]>(int32)seqIn.size() || pos[0]>pos[1])
        return false;

    bSeq =seqIn.substr(pos[0],pos[1]-pos[0]+1);
    bQual=qualIn.substr(pos[0],pos[1]-pos[0]+1);
    return true;
};
