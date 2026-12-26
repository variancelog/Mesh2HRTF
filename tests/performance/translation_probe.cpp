// EUPL-1.2. Column numbering across directions, zero interactions and mirrors.
#include "NC_TranslationLayout.h"
#include <cassert>
#include <limits>
#include <stdexcept>

struct Cluster { int NumFanClus; const int* NumsFanClus; };
struct Level { int nClustOLv, nClustSLv, nPoinSpheLv; Cluster* ClastArLv; };
struct Matrix { int* jcolDmxLv; NCOffset* irowDmxLv; };

static void reject(const Level& level, int rows, NCOffset count) {
    Matrix m = {};
    try {
        nc_columns::build_d_columns(level, m, rows, count);
        assert(false);
    } catch (const std::exception&) {
        assert(!m.jcolDmxLv && !m.irowDmxLv);
    }
}

int main() {
    const int a[] = {1,4,7}, c[] = {0,3};
    Cluster groups[] = {{3,a},{0,nullptr},{2,c}};
    const Level tree = {3,8,3,groups};
    Matrix m = {};
    nc_columns::build_d_columns(tree, m, 9, 15);
    assert((m.jcolDmxLv == nullptr) == nc_columns::compact_d);
    const int expected[] = {3,12,21, 4,13,22, 5,14,23, 0,9, 1,10, 2,11};
    assert(m.irowDmxLv[9] == 15);
    for (int r=0; r<9; ++r) {
        const auto column = nc_columns::d_columns(tree, m, r);
        const NCOffset first=m.irowDmxLv[r], end=m.irowDmxLv[r+1];
        assert(end-first == groups[r/3].NumFanClus);
        for (NCOffset entry=first; entry<end; ++entry)
            assert(column[entry-first] == expected[entry]);
    }
    if (nc_columns::compact_d) {
        const NCOffset begin = NCOffset(std::numeric_limits<int>::max())+17;
        m.irowDmxLv[8]=begin;
        const auto last=nc_columns::d_columns(tree, m, 8);
        assert(last[0]==2 && last[1]==11);
    }
    delete [] m.irowDmxLv;
    delete [] m.jcolDmxLv;
    reject(tree, 8, 15);
    reject(tree, 9, 14);
    reject(tree, 9, 16);
    reject({3,7,3,groups},9,15);
    reject({3,8,0,groups},0,0);
    reject({3,std::numeric_limits<int>::max(),3,groups},9,15);
}
