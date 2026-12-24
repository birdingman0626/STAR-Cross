#include "binarySearch2.h"
using namespace std;
int binarySearch2(uint64 x, uint64 y, const uint64 *X, const uint64 *Y, int N) {
    if (N==0 || x>X[N-1] || x<X[0]) return -1;

    int i1=0, i2=N-1, i3=N/2;
    while (i2>i1+1) {
        i3=(i1+i2)/2;
        if (X[i3]>x) {
            i2=i3;
        } else {
            i1=i3;
        };
    };

    if (x==X[i1]) {
        i3=i1;
    } else if (x==X[i2]) {
        i3=i2;
    } else {
        return -1;
    };

    for (int jj=i3;jj>=0;jj--) {
        if (x!=X[jj]) {
            break;
        } else if (y==Y[jj]) {
            return jj;
        };
    };

    for (int jj=i3;jj<N;jj++) {
        if (x!=X[jj]) {
            return -1;
        } else if (y==Y[jj]) {
            return jj;
        };
    };

    return -2;
};
