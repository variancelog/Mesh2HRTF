// Mesh2HRTF-perf, EUPL-1.2. Interleave independent compact rows while
// retaining each row's coefficient order and the caller's thread partition.
#pragma once
#include "NC_ColumnLayout.h"
#include "NC_Offsets.h"

// Bit 0: S (two contiguous input segments). Bit 1: T (one shared gather).
#ifndef NUMCALC_PAIR_ROWS
#define NUMCALC_PAIR_ROWS 0
#endif

namespace nc_pairs {
static_assert(NUMCALC_PAIR_ROWS >= 0 && NUMCALC_PAIR_ROWS <= 3,
              "NUMCALC_PAIR_ROWS must be 0, 1, 2 or 3");
constexpr bool pair_s = nc_columns::compact && (NUMCALC_PAIR_ROWS & 1);
constexpr bool pair_t = nc_columns::compact && (NUMCALC_PAIR_ROWS & 2);

// The two angular rows must belong to the same cluster. A thread can
// start or finish midway through a cluster, including its final direction.
template<class Matrix, class Input, class Value>
inline bool t(int i, int end, int directions, const Matrix& m, const Input& x,
              Value* y) {
    if (!pair_t || i+1 >= end || (i+1)%directions == 0) return false;
    const NCOffset a = m.irowTmxLv[i], b = m.irowTmxLv[i+1];
    const NCOffset width = b-a;
    if (width <= 0 || m.irowTmxLv[i+2]-b != width) return false;
    const int* col = nc_columns::t_columns(m.jcolTmxLv, m.irowTmxLv, i, directions);
    Value u(0.,0.), v(0.,0.);
    for (NCOffset p=0; p<width; ++p) {
        const Value z = x[col[p]];
        u += m.zTmxLv[a+p]*z;
        v += m.zTmxLv[b+p]*z;
    }
    y[i] = u;
    y[i+1] = v;
    return true;
}

// S contributes to existing outputs. Both rows have their own angular
// base, and neither row need be aligned to a cluster boundary.
template<class Matrix, class Value, class Output>
inline bool s(int i, int end, const Matrix& m, const Value* x, Output& y) {
    if (!pair_s || i+1 >= end) return false;
    const NCOffset a = m.irowSmxLv[i], b = m.irowSmxLv[i+1];
    const NCOffset width = b-a;
    if (width <= 0 || m.irowSmxLv[i+2]-b != width) return false;
    const Value* x0 = x+m.jcolSmxLv[i];
    const Value* x1 = x+m.jcolSmxLv[i+1];
    Value u=y[i], v=y[i+1];
    for (NCOffset p=0; p<width; ++p) {
        u += m.zSmxLv[a+p]*x0[p];
        v += m.zSmxLv[b+p]*x1[p];
    }
    y[i] = u;
    y[i+1] = v;
    return true;
}
} // namespace nc_pairs
