// EUPL-1.2. Compare row IKJ updates against an independent masked dense Crout loop.
#include "NC_RowILU.h"
#include "NC_TypeDefinition.h"
#include <cassert>
#include <random>
#include <vector>

static void test(int n, int pattern, std::mt19937& rng) {
    std::vector<int> rows(1,0), cols, lower(1,0), upper(1,0), upper_rows, source;
    std::vector<NCOffset> near(1,0);
    std::vector<Complex> sparse, a(n*n);
    std::vector<int> mask(n*n);
    for (int i=0; i<n; ++i) {
        int count = 0;
        for (int j=0; j<n; ++j) {
            const bool active = i==j || (pattern==1 && j<i) || (pattern==2 && j>i) ||
                (pattern==3 && i/4==j/4) || (pattern==4 && (rng()%7)==0) ||
                (pattern==5 && j!=1) || (pattern==6 && std::abs(i-j)<4);
            if (!active) continue;
            mask[i*n+j] = 1;
            const double re = (int(rng()%201)-100)/213.;
            const double im = (int(rng()%201)-100)/113.;
            a[i*n+j].set((i==j ? 2.*n : 0.)+re,im);
            cols.push_back(j);
            count += j<=i;
        }
        rows.push_back(int(cols.size()));
        lower.push_back(lower.back()+count);
        for (int j=n-1; j>=0; --j) if (mask[i*n+j]) {
            source.push_back(j); sparse.push_back(a[i*n+j]);
            if ((i+j)%5==0) { source.push_back(j); sparse.emplace_back(0.,777.); }
        }
        near.push_back(source.size());
    }
    for (int j=0; j<n; ++j) {
        for (int i=0; i<j; ++i) if (mask[i*n+j]) upper_rows.push_back(i);
        upper.push_back(int(upper_rows.size()));
    }
    std::vector<Complex> l(lower.back()), u(upper.back());
    std::vector<int> permutation(cols.size(),-1);
    nc_ilu::gather(n,rows,cols,lower.data(),upper.data(),upper_rows.data(),
                   l.data(),u.data(),permutation.data(),false,near.data(),source.data(),sparse.data());
    nc_ilu::factor(n,rows,cols,lower.data(),l.data(),u.data(),permutation.data());
    for (int p=0; p<n; ++p) {
        for (int i=p; i<n; ++i) if (mask[i*n+p])
            for (int m=0; m<p; ++m) if (mask[i*n+m] && mask[m*n+p])
                a[i*n+p] -= a[i*n+m]*a[m*n+p];
        for (int j=p+1; j<n; ++j) if (mask[p*n+j]) {
            for (int m=0; m<p; ++m) if (mask[p*n+m] && mask[m*n+j])
                a[p*n+j] -= a[p*n+m]*a[m*n+j];
            a[p*n+j] /= a[p*n+p];
        }
    }
    for (int i=0; i<n; ++i) {
        int at=lower[i];
        for (int j=0; j<=i; ++j) if (mask[i*n+j]) {
            const Complex& z=l[at++];
            assert(z.re()==a[i*n+j].re() && z.im()==a[i*n+j].im());
        }
        for (int t=upper[i]; t<upper[i+1]; ++t) {
            const Complex& z=a[upper_rows[t]*n+i];
            assert(u[t].re()==z.re() && u[t].im()==z.im());
            assert(permutation[t]==t);
        }
    }
}

int main() {
    std::mt19937 random(17063);
    for (int n : {1,2,3,8,15,32,67,128})
        for (int k=0; k<7; ++k)
            for (int repeat=0; repeat<4; ++repeat)
                test(n,k,random);
}
