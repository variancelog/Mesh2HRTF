// Mesh2HRTF-perf, EUPL-1.2. Row-oriented numeric ILU on the existing
// thresholded pattern. No changes to symbolic selection or triangular solves.
#pragma once
#include <algorithm>
#include <stdexcept>
#include <vector>
#include "NC_NearColumns.h"

#ifndef NUMCALC_ROW_ILU
#define NUMCALC_ROW_ILU 0
#endif

namespace nc_ilu {
static_assert(NUMCALC_ROW_ILU == 0 || NUMCALC_ROW_ILU == 1,
              "NUMCALC_ROW_ILU must be 0 or 1");

// L includes its diagonal. During factorization only, pack strict U by row
// in its existing value buffer. The unneeded raw pattern supplies scratch
// for the permutation back to the public CSC representation of U.
template<class Value>
void gather(int n, const std::vector<int>& rows, const std::vector<int>& cols,
            const int* lower, const int* upper, const int* upper_rows,
            Value* l, Value* u, int* destination, bool dense,
            const NCOffset* near_rows, const int* near_cols, const Value* a,
            const NCOffset* column_base = nullptr) {
    std::vector<int> next(upper, upper+n);
    std::vector<NCOffset> position(dense ? 0 : n, -1);
    for (int i=0; i<n; ++i) {
        if (!dense) {
            // Duplicate source columns retain their first coefficient.
            const NCOffset start = near_rows[i];
            for (NCOffset p=start; p<near_rows[i+1]; ++p) {
                const int j = nc_near::column(near_cols,column_base,near_rows,i,p);
                if (position[j] < start) position[j] = p;
            }
        }
        const int begin = rows[i], end = rows[i+1];
        const int split = begin + (lower[i+1]-lower[i]);
        if (split <= begin || split > end || cols[split-1] != i)
            throw std::logic_error("Missing ILU diagonal");
        for (int p=begin; p<end; ++p) {
            const int j = cols[p];
            const NCOffset k = dense ? NCOffset(i)*n+j : position[j];
            if (!dense && k < near_rows[i])
                throw std::logic_error("Missing ILU source entry");
            if (p < split) {
                l[lower[i]+(p-begin)] = a[k];
            } else {
                const int out = next[j]++;
                if (out >= upper[j+1] || upper_rows[out] != i)
                    throw std::logic_error("Inconsistent ILU transpose");
                const int here = p-lower[i+1];
                u[here] = a[k];
                destination[here] = out;
            }
        }
    }
    for (int i=0; i<n; ++i)
        if (next[i] != upper[i+1])
            throw std::logic_error("Incomplete ILU transpose");
}

template<class Value>
void factor(int n, const std::vector<int>& rows, const std::vector<int>& cols,
            const int* lower, Value* l, Value* u, int* destination) {
    int width = 0;
    for (int i=0; i<n; ++i) width = std::max(width, rows[i+1]-rows[i]);
    std::vector<Value> work(width);
    std::vector<int> position(n,-1);
    for (int i=0; i<n; ++i) {
        const int first = rows[i], last = rows[i+1];
        const int count = lower[i+1]-lower[i];
        const int split = first+count;
        for (int p=first; p<last; ++p) {
            position[cols[p]] = p;
            work[p-first] = p<split ? l[lower[i]+(p-first)] : u[p-lower[i+1]];
        }

        // Only the original row pattern can receive updates. The position
        // from any earlier row is less than 'first', even without clearing.
        // Every target column sees products in the original increasing
        // pivot order. U[m,*] has been normalized in a previous row.
        for (int p=first; p<split-1; ++p) {
            const int m = cols[p];
            const Value multiplier = work[p-first];
            const int start = rows[m] + (lower[m+1]-lower[m]);
            for (int q=start; q<rows[m+1]; ++q) {
                const int slot = position[cols[q]];
                if (slot >= first) work[slot-first] -= multiplier*u[q-lower[m+1]];
            }
        }
        for (int p=0; p<count; ++p) l[lower[i]+p] = work[p];
        for (int p=split; p<last; ++p) {
            work[p-first] /= work[count-1];
            u[p-lower[i+1]] = work[p-first];
        }
    }
    // Restore columns in place. Each swap fixes one final position.
    const int size = rows[n]-lower[n];
    for (int i=0; i<size; ++i) {
        while (destination[i] != i) {
            const int j = destination[i];
            std::swap(u[i],u[j]);
            std::swap(destination[i],destination[j]);
        }
    }
}
} // namespace nc_ilu
