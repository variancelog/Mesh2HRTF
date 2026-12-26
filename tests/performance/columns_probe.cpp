// Mesh2HRTF-perf, EUPL-1.2. Variable cluster widths, non-contiguous
// columns and empty S rows. No coefficient arrays are needed here.
#include "NC_ColumnLayout.h"
#include <cassert>

int main() {
    const int t_off[] = {0, 2, 4, 6, 9, 12, 15};
    const int t_full[] = {8,1, 8,1, 8,1, 9,0,3, 9,0,3, 9,0,3};
    const int t_short[] = {8,1, 9,0,3};
    const int s_off[] = {0, 3, 3, 6, 9};
    const int s_full[] = {6,7,8, 0,1,2, 3,4,5};
    const int s_short[] = {6,-1,0,3};
    for (int i=0; i<6; ++i) {
        const int* row = nc_columns::t_columns(nc_columns::compact ? t_short : t_full,
                                               t_off, i, 3);
        for (int j=t_off[i]; j<t_off[i+1]; ++j)
            assert(row[j-t_off[i]] == t_full[j]);
    }
    for (int i=0; i<4; ++i)
        for (int j=s_off[i]; j<s_off[i+1]; ++j)
            assert(nc_columns::s_column(nc_columns::compact ? s_short : s_full,
                                        s_off, i, j) == s_full[j]);
}
