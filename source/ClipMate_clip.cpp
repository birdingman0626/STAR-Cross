#include "ParametersClip.h"
#include "Parameters.h"
#include "SequenceFuns.h"
using namespace std;
uint32 ClipMate::clip(uint64 &Lread, char *seqNum)
{
	clippedN=0;

	if (type<0)
		return 0;

	uint64 LreadOld=Lread;

	if (N>0) {
		if (Lread>N) {
			Lread -= N;
			clippedN += N;
			if (type==0 || type==10) {//5p: Hamming, or CellRanger4, whose TSO clip below starts after these N bases
				memmove(seqNum, seqNum+N, Lread);
			};
		} else {
			Lread=0;
			clippedN=LreadOld;
		}
	};

	if (adSeq.length()>0) {
        switch (type) {
            case 1: {
                clippedAdN = Lread-localSearch(seqNum, Lread, adSeqNum.data(), adSeqNum.size(), adMMp);
                break;
            };
            case 10: {
                clippedAdN = min( (uint32)clippedInfo, (uint32)Lread );
                memmove(seqNum, seqNum+clippedAdN, Lread-clippedAdN);
                break;
            };
            case 11: {
                clippedAdN = ClipCR4::polyTail3p(seqNum, Lread);
            };
		};

		Lread -= clippedAdN;
		clippedN += clippedAdN;
	};

    if (NafterAd>0) {
    	if (Lread > NafterAd) {
    		Lread -= NafterAd;
    		clippedN += NafterAd;
			if (type==0 || type==10) {
				memmove(seqNum, seqNum+NafterAd, Lread);
			};
    	} else {
    		Lread=0;
			clippedN=LreadOld;
    	};
    };
    
    return clippedN;
};
