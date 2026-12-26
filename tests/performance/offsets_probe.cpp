// Synthetic offset tests, no full-size coefficient allocations. EUPL-1.2.
#include "NC_Offsets.h"
#include "NC_ColumnLayout.h"
#include <cassert>
#include <climits>

template<class F> void rejects(F fn) {
    try { fn(); } catch (const std::overflow_error&) { return; }
    assert(false);
}

int main() {
    using namespace nc_index;
    static_assert(sizeof(NCOffset) == 8, "entry offsets must be wide");
    const NCOffset limit = INT_MAX;
    assert(dimension(limit-1)==limit-1);
    rejects([&] { dimension(limit); });
    rejects([&] { dimension(limit+1); });
    rejects([] { dimension(-1); });
    rejects([] { product(-1, 0); });
    rejects([] { add(max_bytes, 1); });
    rejects([] { entries(max_bytes/16+1); });
    rejects([] { product(max_bytes/4+1, 4); });
    rejects([&] { csr(0,limit); });
    rejects([] { csr(max_bytes,2); });
    for (NCOffset n=limit-1; n<=limit+1; ++n) {
        assert(entries(n)==n && csr(n,1)==n+4);
        assert(product(n,16)/16==n);
    }
    const NCOffset count = product(400000, 7200);
    assert(count==2880000000LL);
    const NCOffset row[] = {count, count+3};
    const int starts[] = {13};
    assert(nc_columns::s_column(starts, row, 0, count+2)==15);
    // One cluster, many directions. The compact list is indexed from
    // the cluster's first row, independent of the large entry offset.
    const int cols[] = {7, 2, 4, 9};
    const NCOffset padded[] = {6, 8, 10, 12};
    assert(nc_columns::t_columns(cols, padded, 2, 3)[1]==9);
    const NCOffset big = max_bytes/4;
    assert(fraction(big, 63, 64)==big-(big/64+1));
    assert(fraction(big, 64, 64)==big);
    assert(fraction(big, 0, 64)==0);
}
