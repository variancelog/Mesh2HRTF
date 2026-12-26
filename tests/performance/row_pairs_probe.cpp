// EUPL-1.2. Check cluster, empty-row and per-thread boundaries independently.
#include "NC_RowPairs.h"
#include "NC_TypeDefinition.h"
#include <cassert>

struct T { NCOffset* irowTmxLv; int* jcolTmxLv; Complex* zTmxLv; };
struct S { NCOffset* irowSmxLv; int* jcolSmxLv; Complex* zSmxLv; };

int main() {
    Complex coeff[12], x[10], y[6];
    for (int i=0; i<12; ++i) coeff[i].set(1.2/(i+1),i-.75);
    for (int i=0; i<10; ++i) x[i].set(i-.4,2.9/(i+1));
    NCOffset off[] = {0,2,4,6,8,10,12};
    int cols[] = {7,1,0,5};
    T t{off,cols,coeff};
    assert(!nc_pairs::t(1,2,3,t,x,y)); // worker boundary
    assert(!nc_pairs::t(2,6,3,t,x,y)); // cluster boundary
    assert(!nc_pairs::t(5,6,3,t,x,y));
    assert(nc_pairs::t(1,6,3,t,x,y) == nc_pairs::pair_t);
    assert(nc_pairs::t(3,6,3,t,x,y) == nc_pairs::pair_t);
    if (nc_pairs::pair_t)
        for (int i=1; i<5; ++i) {
            Complex ref;
            for (int j=0; j<2; ++j) ref+=coeff[i*2+j]*x[cols[2*(i/3)+j]];
            assert(y[i].re()==ref.re() && y[i].im()==ref.im());
        }
    NCOffset offsets[] = {0,3,6,6,9,11,11};
    int bases[] = {6,0,-1,3,0,-1};
    S s{offsets,bases,coeff};
    for (int i=0; i<6; ++i) y[i].set(i-.5,.12);
    assert(!nc_pairs::s(0,1,s,x,y));
    assert(!nc_pairs::s(1,6,s,x,y));
    assert(!nc_pairs::s(2,6,s,x,y)); // empty
    assert(!nc_pairs::s(3,6,s,x,y)); // unequal lengths
    assert(!nc_pairs::s(5,6,s,x,y));
    assert(nc_pairs::s(0,6,s,x,y)==nc_pairs::pair_s);
    for (int i=0; i<6; ++i) {
        Complex ref(i-.5,.12);
        if (i<2 && nc_pairs::pair_s)
            for (int j=0; j<3; ++j) ref+=coeff[3*i+j]*x[bases[i]+j];
        assert(y[i].re()==ref.re() && y[i].im()==ref.im());
    }
}
