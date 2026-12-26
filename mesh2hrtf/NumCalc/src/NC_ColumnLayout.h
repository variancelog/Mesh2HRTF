// Mesh2HRTF-perf, EUPL-1.2. Column layout for direct multilevel FMM.
// Coefficient offsets and row order remain CSR in both modes.
#pragma once

#ifndef NUMCALC_COMPACT_TS
#define NUMCALC_COMPACT_TS 1
#endif

namespace nc_columns {
static_assert(NUMCALC_COMPACT_TS == 0 || NUMCALC_COMPACT_TS == 1,
              "NUMCALC_COMPACT_TS must be 0 or 1");
constexpr bool compact = NUMCALC_COMPACT_TS != 0;

// T has 'directions' consecutive, equal-width rows per cluster. Each
// cluster may have a different width and an arbitrary list of DOFs.
template<typename Offset>
inline const int* t_columns(const int* cols, const Offset* offsets,
                            int row, int directions) {
    if (!compact) return cols + offsets[row];
    const int first_row = row - row % directions;
    return cols + offsets[first_row] / directions;
}

// Each nonempty S row addresses a contiguous angular block. Never
// dereference the base for an empty row.
template<typename Offset>
inline int s_column(const int* cols, const Offset* offsets, int row, Offset entry) {
    return compact ? cols[row] + static_cast<int>(entry - offsets[row]) : cols[entry];
}
} // namespace nc_columns
