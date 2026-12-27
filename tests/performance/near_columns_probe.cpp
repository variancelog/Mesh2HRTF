// Mesh2HRTF-perf, EUPL-1.2. Exercise the sharing rule independently of FMM.
#include "NC_NearColumns.h"
#include <cassert>
#include <limits>

struct Cluster { int NumOfEl, NDOFsPeEl, NumOfDOFs, NumsOfEl[2]; };

int main() {
    const Cluster cells[] = {{2,1,2,{0,3}}, {1,2,2,{1,0}}, {1,1,1,{4,0}}};
    const std::vector<std::vector<int>> near = {{0,2},{1,2},{}};
    const std::vector<int> owner = {0,1,1,0,2};
    const int rows[] = {0,3,6,9,12,12};
    const int expected[] = {0,3,4,1,2,4,1,2,4,0,3,4};
    auto id = [](int el,int d){return el+d;};
    NCOffset* r = nullptr;
    NCOffset* b = nullptr;
    int* cols = nullptr;
    for (bool shared : {false,true}) {
        const auto size = nc_near::build(12,owner,near,cells,id,shared,r,cols,b);
        assert(size==(shared ? 6 : 12));
        assert(bool(b)==shared);
        if (b) assert(b[0]==b[3] && b[1]==b[2] && b[0]!=b[1]);
        for (int i=0; i<5; ++i) {
            assert(rows[i]==r[i] && rows[i+1]==r[i+1]);
            for (int p=rows[i]; p<rows[i+1]; ++p)
                assert(nc_near::column(cols,b,r,i,p)==expected[p]);
        }
        delete[] r; delete[] cols; delete[] b;
        r = b = nullptr; cols = nullptr;
    }
    auto reject = [&](int entries, std::vector<int> owners, std::vector<std::vector<int>> nbr) {
        bool failed = false;
        try { nc_near::build(entries,owners,nbr,cells,id,true,r,cols,b); }
        catch(const std::logic_error&) { failed=true; }
        assert(failed && !r && !b && !cols);
    };
    reject(11,owner,near);
    reject(12,{0,1,-1,0,2},near);
    reject(12,owner,{{0,3},{1,2},{}});
    // No large allocation is needed to verify wide coefficient positions.
    const NCOffset far = NCOffset(std::numeric_limits<int>::max())+2048;
    const NCOffset wide[] = {0,far,far+3}, starts[] = {0,0};
    assert(nc_near::column(expected,starts,wide,1,far+2)==4);
    assert(nc_near::index_units(far,6,5)==nc_index::csr(nc_near::compact ? 16 : far,5));
    return 0;
}
