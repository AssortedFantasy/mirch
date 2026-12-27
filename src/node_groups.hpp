#pragma once

#include <algorithm>
#include <numeric>
#include <vector>

namespace mirch {
// The smallest node represents each connected component.
struct NodeGroups {
    std::vector<int> parent;
    explicit NodeGroups(int n) : parent(n) { std::iota(parent.begin(),parent.end(),0); }
    int find(int i) {
        while (i!=parent[i]) i=parent[i]=parent[parent[i]];
        return i;
    }
    bool join(int i,int j) {
        i=find(i); j=find(j);
        parent[std::max(i,j)]=std::min(i,j);
        return i!=j;
    }
};
} // namespace mirch
