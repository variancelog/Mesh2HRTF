// Mesh2HRTF-perf, EUPL-1.2. Keep near coefficients in their original CSR
// order. Equal column patterns belong to the same target cluster, even
// when its rows are nonconsecutive. Single-level FMM retains full CSR.
#pragma once
#include "NC_Offsets.h"
#include <memory>
#include <vector>

#ifndef NUMCALC_COMPACT_N
#define NUMCALC_COMPACT_N 0
#endif

namespace nc_near {
static_assert(NUMCALC_COMPACT_N==0 || NUMCALC_COMPACT_N==1,
              "NUMCALC_COMPACT_N must be 0 or 1");
constexpr bool compact = NUMCALC_COMPACT_N != 0;

inline NCOffset index_units(NCOffset nnz, NCOffset unique, int n) {
    const NCOffset cols = compact ? nc_index::add(unique, nc_index::product(2,n)) : nnz;
    return nc_index::csr(cols,n);
}

inline int column(const int* columns, const NCOffset* base, const NCOffset* rows,
                  int i, NCOffset p) {
    return columns[base ? base[i]+(p-rows[i]) : p];
}

// Input lists already contain the sorted, unique original neighbours.
// Never infer a shared pattern from row lengths or adjacency.
template<class Cluster, class ElementColumn>
NCOffset build(NCOffset nnz, const std::vector<int>& owner,
               const std::vector<std::vector<int>>& neighbours,
               const Cluster* clusters, ElementColumn element_column, bool shared,
               NCOffset*& rows, int*& columns, NCOffset*& base) {
    const int n = nc_index::dimension(owner.size());
    const int count = nc_index::dimension(neighbours.size());
    nc_index::entries(nnz);
    std::vector<NCOffset> widths(count,0), pattern(count,-1);
    for (int c=0; c<count; ++c) {
        for (int k : neighbours[c]) {
            if (k<0 || k>=count) throw std::logic_error("Invalid near cluster");
            const auto& block = clusters[k];
            if (nc_index::product(block.NumOfEl,block.NDOFsPeEl) != block.NumOfDOFs)
                throw std::logic_error("Inconsistent near block dimensions");
            widths[c] = nc_index::add(widths[c],block.NumOfDOFs);
        }
    }
    std::unique_ptr<NCOffset[]> offset(new NCOffset[n+1]);
    std::unique_ptr<NCOffset[]> starts(shared ? new NCOffset[n] : nullptr);
    NCOffset size = 0;
    offset[0] = 0;
    for (int i=0; i<n; ++i) {
        const int c = owner[i];
        if (c<0 || c>=count) throw std::logic_error("Missing near row owner");
        offset[i+1] = nc_index::add(offset[i], widths[c]);
        if (!shared || pattern[c]<0) {
            pattern[c] = size;
            size = nc_index::add(size,widths[c]);
        }
        if (shared) starts[i] = pattern[c];
    }
    if (offset[n]!=nnz || size>nnz) throw std::logic_error("Near entry mismatch");

    std::unique_ptr<int[]> ids(new int[size]);
    NCOffset next = 0;
    for (int i=0; i<n; ++i) {
        const int c = owner[i];
        if (shared && pattern[c]<next) continue;
        for (int k : neighbours[c]) {
            const auto& block = clusters[k];
            for (int j=0; j<block.NumOfEl; ++j) {
                const int el = block.NumsOfEl[j];
                for (int d=0; d<block.NDOFsPeEl; ++d) {
                    const int id = element_column(el,d);
                    if (id<0 || id>=n) throw std::logic_error("Invalid near column");
                    ids[next++] = id;
                }
            }
        }
    }
    if (next!=size) throw std::logic_error("Near pattern mismatch");
    rows = offset.release();
    columns = ids.release();
    base = starts.release();
    return size;
}
} // namespace nc_near
