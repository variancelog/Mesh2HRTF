// Dense reference for the multilevel traversal. No head data. EUPL-1.2.
#include "NC_FarRows.h"
#include <cassert>
#include <random>

struct Cluster {
    int NumNeaClus, NumFarClus, nuFather, n_Son;
    int *NumsNeaClus, *NumsFarClus, nuSon[8];
};
struct Level { int nClustOLv, nClustSLv; Cluster *ClastArLv; };

int main() {
    std::mt19937 gen(74512);
    for (int trial=0; trial<80; ++trial) {
        Cluster root[9] = {}, leaf[54] = {};
        Level levels[2] = {{9,9,root}, {trial%2 ? 27:54,54,leaf}};
        // Children of the same parent need not be contiguous.
        for (int i=0; i<54; ++i) {
            const int p = i % 9;
            leaf[i].nuFather = p;
            root[p].nuSon[root[p].n_Son++] = i;
        }
        bool far[2][54][54] = {};
        for (int level=0; level<2; ++level) {
            auto& tree=levels[level];
            nc_tree::build_near(tree.ClastArLv, tree.nClustSLv, [&](int i,int j){
                return far[level][i][j]=far[level][j][i]=(gen()%5 < unsigned(trial%6));
            });
            int visited=0;
            nc_tree::interactions(levels,level,[&](int i,const std::vector<int>& row){
                assert(i==visited++);
                std::vector<int> control;
                for(int k=0; k<tree.nClustSLv; ++k)
                    if(far[level][i][k] && (!level || !far[0][leaf[i].nuFather][leaf[k].nuFather]))
                        control.push_back(k);
                assert(row==control);
            });
            assert(visited==tree.nClustOLv);
        }
        for(auto& tree:levels)
            for(int i=0; i<tree.nClustSLv; ++i)
                delete[] tree.ClastArLv[i].NumsNeaClus;
    }
}
