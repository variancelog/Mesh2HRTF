// Mesh2HRTF-perf, EUPL-1.2. Sparse multilevel cluster adjacency.
// Keep direction order unchanged. The full far list is the complement of
// the near list and is never needed by the direct multilevel operator.
#pragma once
#include <algorithm>
#include <vector>
#include <stdexcept>
#include "NC_Offsets.h"

namespace nc_tree {

// Enumerate each unordered pair once, in the original comparison order.
// Both rows are sorted: smaller neighbours, self, then larger neighbours.
template<class Cluster, class IsFar>
void build_near(Cluster* clusters, int count, IsFar far) {
    std::vector<std::vector<int>> rows(count);
    for (int i=0; i<count; ++i) {
        for (int j=0; j<i; ++j) {
            if (far(i,j)) continue;
            rows[i].push_back(j);
            rows[j].push_back(i);
        }
        rows[i].push_back(i);
    }
    for (int i=0; i<count; ++i) {
        auto& c = clusters[i];
        c.NumNeaClus = nc_index::dimension(rows[i].size());
        c.NumFarClus = count - c.NumNeaClus;
        c.NumsNeaClus = new int[c.NumNeaClus];
        std::copy(rows[i].begin(), rows[i].end(), c.NumsNeaClus);
        c.NumsFarClus = nullptr;
    }
}

// D contains far clusters whose parents were near. Iterate children of
// near parents instead of materializing the full cluster x cluster matrix.
// Both the RAM estimator and the coefficient allocator use this function.
template<class Level, class Consume>
void interactions(Level* tree, int level, Consume consume) {
    const auto& current = tree[level];
    std::vector<int> blocked(current.nClustSLv, -1), row;
    for (int i=0; i<current.nClustOLv; ++i) {
        const auto& c = current.ClastArLv[i];
        for (int t=0; t<c.NumNeaClus; ++t)
            blocked.at(c.NumsNeaClus[t]) = i;
        row.clear();
        if (level == 0) {
            for (int j=0; j<current.nClustSLv; ++j)
                if (blocked[j]!=i) row.push_back(j);
        } else {
            const auto& parents = tree[level-1];
            const auto& parent = parents.ClastArLv[c.nuFather];
            for (int t=0; t<parent.NumNeaClus; ++t) {
                const auto& target = parents.ClastArLv[parent.NumsNeaClus[t]];
                for (int child=0; child<target.n_Son; ++child) {
                    const int j = target.nuSon[child];
                    if (blocked.at(j)!=i) row.push_back(j);
                }
            }
            std::sort(row.begin(), row.end());
            if (std::adjacent_find(row.begin(),row.end()) != row.end())
                throw std::logic_error("Duplicate D interaction");
        }
        consume(i, row);
    }
}
} // namespace nc_tree
