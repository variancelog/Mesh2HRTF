// EUPL-1.2. Algebraic check with unequal row weights and a nonidentity
// diagonal right preconditioner, on a small complex system.
#include "NC_FrequencySeed.h"
#include "NC_TypeDefinition.h"
#include <cassert>
#include <limits>

int main() {
    using namespace nc_seed;
    double f[]={90,80,70};
    for (int count=1; count<=3; ++count) {
        assert(frequencies(100.,10.,f,count));
        for (int degree=0; degree<count; ++degree) {
            double value=0.;
            for(int i=0; i<count; ++i) value+=weight(count,i)*std::pow(f[i],degree);
            assert(value==std::pow(100.,degree));
        }
    }
    f[1]=85.;
    assert(!frequencies(100.,10.,f,2));
    assert(!frequencies(100.,10.,nullptr,2));
    assert(!frequencies(100.,10.,f,4));
    assert(!frequencies(100.,0.,f,1));
    int active=0;
    try {
        PhysicalProduct guard(active);
        assert(active==2);
        throw 1;
    } catch (int) {}
    assert(active==0);

    const double scale[]={.5,4.}, pre[]={8.,.25};
    Vector<Complex> guess(2), applied(2), r(2), y(2), physical(2);
    guess[0].set(3.,-1.); guess[1].set(-2.,2.);
    auto apply=[](const Vector<Complex>& v, Vector<Complex>& out) {
        out[0]=(v[0]*2.+v[1])*.5;
        out[1]=(v[1]*3.-v[0])*4.;
    };
    // The exact solution is twice the guess; A is not diagonal.
    apply(guess,applied);
    Complex rhs[]={applied[0]*2.,applied[1]*2.};
    double a=rhs[0].qnorm()+rhs[1].qnorm();
    double b=rhs[0].qnorm()*4.+rhs[1].qnorm()/16.;
    auto q=residual(2,rhs,applied,scale,a,b,r);
    assert(q.use() && q.scaled==.5 && q.original==.5);
    for (int i=0; i<2; ++i) {
        y[i]=guess[i]*pre[i];
        physical[i]=y[i]*(1./pre[i]);
    }
    add_physical(guess,physical);
    apply(physical,applied);
    q=residual(2,rhs,applied,scale,a,b,r);
    assert(q.use() && q.scaled==0. && q.original==0.);
    applied[0].set(20.,0.);
    q=residual(2,rhs,applied,scale,a,b,r);
    assert(q.scaled<1. && q.original>1. && !q.use());
    for (int i=0;i<2;++i) assert((r[i]-rhs[i]).qnorm()==0.);
    applied[0].set(std::numeric_limits<double>::quiet_NaN(),0.);
    assert(!residual(2,rhs,applied,scale,a,b,r).use());
    assert((r[0]-rhs[0]).qnorm()==0.);
}
