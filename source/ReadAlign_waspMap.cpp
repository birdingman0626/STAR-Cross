#include "ReadAlign.h"
using namespace std;
void ReadAlign::waspMap() {

    if (!P.wasp.yes) {
        waspType=-1;
        return;  
    };

    auto nTr1 = nTr;
    auto align1 = trBest;
    auto Var1 = mapGen.Var;

    if (P.pGe.transform.outYes) {
        nTr1 = alignsGenOut.alN;
        align1 = alignsGenOut.alMult[0];
        Var1 = genOut.Var;
        align1->variationAdjust(genOut, Read1[align1->Str==0 ? 0:2]);
    };

    if (align1->varAllele.size()==0) {
        waspType=-1;
        return;
    } else if (nTr1>1) {
        waspType=2;
        return;
    } else if (align1->varAllele.size()>10) {
        waspType=7;
        return;
    };


    waspRA->copyRead(*this);

    vector <char> vA=align1->varAllele;

    for (const auto& a : vA) {
        if (a>3) {
            waspType=3;
            return;
        };
    };

    vector<vector<char>> vvA {{}};
    for (const auto& u : vA) {
        (void) u;
        vector<vector<char>> r;
        for (const auto& x : vvA) {
            for (const auto& y:{1,2}) {
                r.push_back(x);
                r.back().push_back(y);
            };
        };
        vvA=std::move(r);
    };


    for (const auto& vA1 : vvA) {

            if (vA1==vA)
                continue;

            for (uint64 iv=0; iv<vA1.size(); ++iv) {

                char nt2=Var1->snp.nt[align1->varInd.at(iv)][vA1.at(iv)];
                uint64 vr=align1->varReadCoord.at(iv);

                if (align1->Str==1) {
                    nt2=3-nt2;
                    vr=Lread-1-vr;
                };
                waspRA->Read1[0][vr]        =nt2;
                waspRA->Read1[1][vr]        =3-nt2;
                waspRA->Read1[2][Lread-1-vr]=3-nt2;
            };

            waspRA->mapOneRead();
            waspRA->multMapSelect();
            waspRA->mappedFilter();

            auto align2 = waspRA->trBest;
            auto nTr2 = waspRA->nTr;

            if (P.pGe.transform.outYes) {
                waspRA->transformGenome();
                nTr2 = waspRA->alignsGenOut.alN;
                align2 = waspRA->alignsGenOut.alMult[0];
            };            

            if (waspRA->unmapType!=-1) {
                waspType=4;
                return;
            } else if (nTr2>1) {
                waspType=5;
                return;
            } else if (align2->nExons!=align1->nExons) {
                waspType=6;
                return;
            } else {
                for (uint64 ii=0; ii<align1->nExons; ii++) {
                    for (uint64 jj=0; jj<=2; jj++) {
                        if (align1->exons[ii][jj]!=align2->exons[ii][jj]) {
                            waspType=6;
                            return;
                        };
                    };
                };
            };
    };
    waspType=1;
    return;
};

void ReadAlign::copyRead(ReadAlign &r) {
    Lread=r.Lread;
    readLength[0]=r.readLength[0];readLength[1]=r.readLength[1];
    readLengthOriginal[0]=r.readLengthOriginal[0];readLengthOriginal[1]=r.readLengthOriginal[1];
    readLengthPairOriginal=r.readLengthPairOriginal;
    outFilterMismatchNmaxTotal=r.outFilterMismatchNmaxTotal;
    readName=r.readName;
    iReadAll=r.iReadAll;
    readFilter=r.readFilter;
    readFilesIndex=r.readFilesIndex;
    
    for (uint64 ii=0;ii<=2;ii++)
        memcpy(Read1[ii],r.Read1[ii],Lread);
};
