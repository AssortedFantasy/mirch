#pragma once
#include "types.hpp"

#include <numeric>

namespace mirch::extraction::rc {
// An unobserved passive block attached at just one junction cannot
// draw net current from it. Sum KCL over the other nodes of the block.
// Every resistor and capacitor current internal to that sum cancels.
// The current seen through the junction equals precisely the sum of
// externally imposed loads. Apply this to nested blocks in one walk.
//
// Find the paths between pins (probes and connections to prescribed
// voltages, including capacitors to ground). Imagine a common extra
// vertex adjacent to all pins. A DFS subtree with no edge reaching
// above its parent can only touch the retained circuit at that parent.
// The DFS is iterative because an extracted wire can be very deep.
struct Boundary {
    vector<bool> pin;
    vector<int> port;
    explicit Boundary(int n) : pin(n),port(n) {
        std::iota(port.begin(),port.end(),0);
    }

    template<class Stamp> void trim(Stamp stamp) {
        if (std::find(pin.begin(),pin.end(),false)==pin.end()) return;
        const int n=int(pin.size());
        vector<vector<int>> graph(n);
        stamp([&](int i,int j) {
            graph[i].push_back(j);
            graph[j].push_back(i);
        });
        vector<int> number(n),low(n),parent(n,-1),order,stack;
        auto enter=[&](int i) {
            stack.push_back(i);
            order.push_back(i);
            number[i]=int(order.size());
            low[i]=pin[i] ? 0 : number[i];
        };
        for (int root=0; root<n; ++root) if (pin[root] && !number[root]) {
            enter(root);
            while (!stack.empty()) {
                int i=stack.back();
                if (!graph[i].empty()) {
                    int j=graph[i].back();
                    graph[i].pop_back();
                    if (number[j]) low[i]=std::min(low[i],number[j]);
                    else {
                        parent[j]=i;
                        enter(j);
                    }
                } else {
                    stack.pop_back();
                    if (int p=parent[i]; p>=0) low[p]=std::min(low[p],low[i]);
                }
            }
        }
        for (int i:order) {
            int p=parent[i];
            if (p>=0 && (port[p]!=p || low[i]>=number[p])) port[i]=port[p];
        }
    }
};
} // namespace mirch::extraction::rc
