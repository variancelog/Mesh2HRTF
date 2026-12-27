// EUPL-1.2. Verify the physical update independently of NumCalc's driver.
#include "NC_RightBasis.h"
#include <cassert>
#include <cmath>
#include <complex>
#include <limits>
using C = std::complex<double>;
using V = std::vector<C>;

template<class F> void rejects(F f) {
    try { f(); } catch (const std::logic_error&) { return; }
    assert(false);
}

int main() {
    assert(nc_arnoldi::entries(1500000,2000)==3000000000LL);
    rejects([](){ nc_arnoldi::entries(0,1); });
    rejects([](){ nc_arnoldi::entries(1,2); });
    bool overflow=false;
    try { nc_arnoldi::entries(2000000000,2000000000); }
    catch (const std::overflow_error&) { overflow=true; }
    assert(overflow);

    nc_arnoldi::RightBasis<V> basis(2,2);
    const double t=std::sqrt(.5);
    V a={t,t}, b={t,-t}, y={1.e17,1.}, result(2), wrong(1);
    auto solve=[](V& dir,V& out) {
        out[0]=dir[0]-dir[1];
        out[1]=dir[1]*1.e-17;
    };
    rejects([&](){basis.add<C>(result,y,0,2);});
    rejects([&](){basis.append(wrong,solve);});
    rejects([&](){basis.append(a,[](V&,V&){throw std::logic_error("solve failed");});});
    assert(basis.size()==0);
    auto& first=basis.append(a,solve);
    basis.append(b,solve);
    assert(first[0]==C(0.) && basis.size()==2);
    rejects([&](){basis.append(a,solve);});
    rejects([&](){basis.add<C>(result,wrong,0,2);});
    rejects([&](){basis.add<C>(result,y,0,3);});
    basis.add<C>(result,y,1,2);
    basis.add<C>(result,y,0,1);
    assert(result[0]==C(2*t));
    // In this ill-conditioned example, combining before solving loses
    // the small difference between the two components.
    V sum={a[0]*y[0]+b[0],a[1]*y[0]+b[1]}, cancellation(2);
    solve(sum,cancellation);
    assert(cancellation[0]==C(0.));

    basis.restart();
    assert(basis.size()==0);
    auto& z=basis.append(b,[](V& dir,V& out) {
        out[0]=dir[0]*C(-1.,2.);
        out[1]=dir[1]*C(3.,-1.);
    });
    V next=result, c={C(.5,.125)};
    basis.add<C>(next,c,0,2);
    for (int i=0;i<2;++i) assert(next[i]==result[i]+z[i]*c[0]);
}
