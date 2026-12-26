// Mesh2HRTF-perf, EUPL-1.2. Direct multilevel D uses the same ordered
// source clusters in every angular row of a target cluster.
#pragma once
#include "NC_ColumnLayout.h"
#include "NC_Offsets.h"
#include <memory>

#ifndef NUMCALC_COMPACT_D
#define NUMCALC_COMPACT_D NUMCALC_COMPACT_TS
#endif

namespace nc_columns {
static_assert(NUMCALC_COMPACT_D == 0 || NUMCALC_COMPACT_D == 1,
              "NUMCALC_COMPACT_D must be 0 or 1");
constexpr bool compact_d = NUMCALC_COMPACT_D != 0;

struct DRow {
    const int* indices;
    int stride;
    int direction;

    // The T-vector length (including reflected clusters) is checked when
    // constructing its rows. Relative positions are within one D row.
    inline int operator[](NCOffset pos) const {
        return compact_d ? indices[pos] * stride + direction : indices[pos];
    }
};

template<class Level, class Translation>
inline DRow d_columns(const Level& level, const Translation& matrix, int row) {
    if (!compact_d) {
        const auto begin = matrix.irowDmxLv[row];
        return {matrix.jcolDmxLv ? matrix.jcolDmxLv + begin : nullptr, 1, 0};
    }
    const int n = level.nPoinSpheLv;
    return {level.ClastArLv[row/n].NumsFanClus, n, row%n};
}

// D coefficients and their 64-bit CSR offsets keep the same ordering.
// The cluster list already exists for coefficient assembly in both layouts.
template<class Level, class Translation>
inline void build_d_columns(const Level& level, Translation& matrix,
                            int rows, NCOffset entries) {
    const int n = level.nPoinSpheLv;
    if (n <= 0 || rows != nc_index::dimension(nc_index::product(level.nClustOLv, n)))
        throw std::logic_error("Invalid D row count");
    nc_index::dimension(nc_index::product(level.nClustSLv, n));
    nc_index::entries(entries);
    std::unique_ptr<int[]> columns(compact_d ? nullptr : new int[entries]);
    std::unique_ptr<NCOffset[]> offsets(new NCOffset[NCOffset(rows) + 1]);
    int row = 0;
    NCOffset offset = 0;
    for (int i=0; i<level.nClustOLv; ++i) {
        const auto& cluster = level.ClastArLv[i];
        const int width = cluster.NumFanClus;
        if (nc_index::product(width, n) > entries - offset)
            throw std::logic_error("D interaction count exceeds allocation");
        for (int j=0; j<width; ++j) {
            if (!cluster.NumsFanClus || cluster.NumsFanClus[j] < 0 ||
                cluster.NumsFanClus[j] >= level.nClustSLv)
                throw std::logic_error("Invalid D source cluster");
        }
        for (int angle=0; angle<n; ++angle) {
            offsets[row++] = offset;
            if (!compact_d) {
                for (int j=0; j<width; ++j)
                    columns[offset+j] = cluster.NumsFanClus[j]*n + angle;
            }
            offset += width;
        }
    }
    if (offset != entries || row != rows)
        throw std::logic_error("D interaction count mismatch");
    offsets[row] = offset;
    matrix.jcolDmxLv = columns.release();
    matrix.irowDmxLv = offsets.release();
}
} // namespace nc_columns
