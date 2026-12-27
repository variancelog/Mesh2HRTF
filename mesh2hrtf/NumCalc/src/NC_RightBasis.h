// Mesh2HRTF-perf, EUPL-1.2. Store the physical columns actually used in
// a right-preconditioned Arnoldi iteration. Independent of the CGS driver.
#pragma once
#include "NC_Offsets.h"
#include <vector>

namespace nc_arnoldi {

// Extra complex entries for at most m right-preconditioned columns.
// The ordinary orthonormal basis still needs its own (m+1) columns.
inline NCOffset entries(int n, int m) {
    if (n<=0 || m<=0 || m>n)
        throw std::invalid_argument("Invalid physical basis dimensions");
    return nc_index::entries(nc_index::product(n,m));
}

template<class Vector>
class RightBasis {
    const int rows_, limit_;
    std::vector<Vector> z_;
public:
    RightBasis(int n, int m) : rows_(n), limit_(m) {
        entries(n,m);
        z_.reserve(m);
    }

    int size() const { return static_cast<int>(z_.size()); }
    void restart() { z_.clear(); }

    // Keep z[j] = M_j^-1 v[j]. The caller must use this same z[j]
    // as the physical input to the matrix product, without a second solve.
    template<class Apply>
    Vector& append(Vector& direction, Apply apply) {
        if (direction.size() != rows_ || size() >= limit_)
            throw std::invalid_argument("Invalid physical basis column");
        z_.emplace_back(rows_);
        try {
            apply(direction,z_.back());
            if (z_.back().size() != rows_)
                throw std::logic_error("Preconditioner changed vector length");
        } catch (...) {
            z_.pop_back();
            throw;
        }
        return z_.back();
    }

    // Add Z*y directly to a physical iterate. Disjoint output ranges
    // can run in parallel. Preserve the accumulation order in each row.
    template<class Value, class Coefficients>
    void add(Vector& x, const Coefficients& y, int first, int last) const {
        if (x.size()!=rows_ || z_.empty() || y.size()<z_.size() ||
            first<0 || first>last || last>rows_)
            throw std::invalid_argument("Invalid physical basis update");
        for (int j=0; j<size(); ++j) {
            const Value a(y[j].real(),y[j].imag());
            for (int k=first; k<last; ++k) x[k] += z_[j][k]*a;
        }
    }
};
} // namespace nc_arnoldi
