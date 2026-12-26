// Mesh2HRTF-perf, EUPL-1.2. Sparse coefficients use 64-bit offsets;
// stored column IDs, DOFs and compact ILU dimensions are still int.
#pragma once
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>

using NCOffset = std::int64_t;

namespace nc_index {
static_assert(sizeof(int) == 4, "NumCalc requires 32-bit int column IDs");
constexpr NCOffset max_bytes = std::numeric_limits<std::ptrdiff_t>::max();

inline NCOffset add(NCOffset a, NCOffset b) {
    if (a < 0 || b < 0 || a > max_bytes - b)
        throw std::overflow_error("NumCalc size addition out of range");
    return a + b;
}

inline NCOffset product(NCOffset a, NCOffset b) {
    if (a < 0 || b < 0 || (b && a > max_bytes / b))
        throw std::overflow_error("NumCalc size product out of range");
    return a * b;
}

// Keep room for the terminal CSR pointer and end-of-loop increments.
inline int dimension(NCOffset n) {
    if (n < 0 || n >= std::numeric_limits<int>::max())
        throw std::overflow_error("NumCalc row or vector dimension out of range");
    return static_cast<int>(n);
}

inline NCOffset entries(NCOffset n) {
    product(n, 2*sizeof(double));
    return n;
}

inline NCOffset offsets(NCOffset n) {
    return product(add(n, 1), sizeof(NCOffset) / sizeof(int));
}

// Return the size of the index arrays in 32-bit integer units.
inline NCOffset csr(NCOffset columns, NCOffset rows) {
    return add(columns, offsets(dimension(rows)));
}

// Partition large matrices without multiplying an entry count by a thread count.
inline NCOffset fraction(NCOffset size, int part, int parts) {
    return size / parts * part + size % parts * part / parts;
}
} // namespace nc_index
