// Mesh2HRTF-perf, EUPL-1.2. Helpers for an optional physical initial guess
// in a row-scaled, right-preconditioned solve. No stored global state.
#pragma once
#include <cmath>
#include <stdexcept>

namespace nc_seed {

// Inputs are the nearest preceding physical solutions, in descending
// frequency order. The caller verifies equal geometry, DOFs and excitation.
inline bool frequencies(double target, double step, const double* prior, int count) {
    if (!prior || count < 1 || count > 3 || !(step > 0.) ||
        !std::isfinite(step) || !std::isfinite(target)) return false;
    for (int i=0; i<count; ++i)
        if (!(prior[i] > 0.) || prior[i] != target - (i+1)*step) return false;
    return true;
}

inline int weight(int count, int position) {
    const int w[3][3] = {{1,0,0}, {2,-1,0}, {3,-3,1}};
    if (position < 0 || position >= count || count < 1 || count > 3)
        throw std::invalid_argument("Expected one, two or three previous solutions");
    return w[count-1][position];
}

// For the duration of one product only, the input is already in physical
// coordinates. NumCalc uses 2 for no preconditioner. Restore on exceptions.
class PhysicalProduct {
    int& method;
    const int saved;
public:
    explicit PhysicalProduct(int& active) : method(active), saved(active) {method = 2;}
    PhysicalProduct(const PhysicalProduct&) = delete;
    PhysicalProduct& operator=(const PhysicalProduct&) = delete;
    ~PhysicalProduct() {method=saved;}
};

struct Quality {
    double scaled, original;
    bool use() const {
        return std::isfinite(scaled) && std::isfinite(original) &&
               scaled >= 0. && scaled < 1. && original >= 0. && original < 1.;
    }
};

// rhs is R*b, product is R*A*x0. The two denominators are the squared
// norms of R*b and b. A worse or invalid predictor restores the cold RHS.
template<class Value, class Vector>
Quality residual(int n, const Value* rhs, const Vector& product,
                 const double* scale, double scaled2, double original2, Vector& r) {
    if (n <= 0 || !rhs || !scale || product.size()!=n || r.size()!=n ||
        !(scaled2 > 0.) || !(original2 > 0.) || !std::isfinite(scaled2+original2))
        throw std::invalid_argument("Invalid seed dimensions or RHS");
    double a=0., b=0.;
    for (int i=0; i<n; ++i) {
        if (!(scale[i]>0.) || !std::isfinite(scale[i]))
            throw std::invalid_argument("Invalid row scaling");
        r[i]=rhs[i]-product[i];
        const double v=r[i].qnorm();
        a+=v;
        b+=v/(scale[i]*scale[i]);
    }
    const Quality q={std::sqrt(a/scaled2),std::sqrt(b/original2)};
    if (!q.use())
        for (int i=0; i<n; ++i) r[i]=rhs[i];
    return q;
}

// correction has already passed through the current right preconditioner.
template<class Vector>
void add_physical(const Vector& guess, Vector& correction) {
    if (correction.size()!=guess.size())
        throw std::invalid_argument("Mismatched physical solutions");
    for (int i=0; i<guess.size(); ++i) correction[i]+=guess[i];
}
} // namespace nc_seed
