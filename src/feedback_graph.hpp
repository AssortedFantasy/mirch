#pragma once

#include "types.hpp"

namespace mirch {

// Consume the outgoing edges and return a common label for vertices
// that can reach each other. Construct the transpose from the completed
// graph, including any floating voltage constraints added before stamping.
inline vector<int> feedback_components(vector<vector<int>>& adj) {
    const int vertices = int(adj.size());
    vector<vector<int>> back(vertices);
    for (int j=0; j<vertices; ++j)
        for (int k : adj[j]) back[k].push_back(j);
    vector<int> stack, order(vertices);
    // Iterative Kosaraju traversal keeps a long inverter chain off the stack.
    vector<int> finish;
    vector<bool> seen(vertices);
    for (int i=0; i<vertices; ++i) if (!seen[i]) {
        stack.push_back(i);
        seen[i] = true;
        while (!stack.empty()) {
            int j = stack.back();
            if (adj[j].empty()) {
                stack.pop_back();
                finish.push_back(j);
            } else {
                int k = adj[j].back();
                adj[j].pop_back();
                if (!seen[k]) { stack.push_back(k); seen[k] = true; }
            }
        }
    }
    for (auto it = finish.rbegin(); it != finish.rend(); ++it) if (!order[*it]) {
        stack.push_back(*it);
        order[*it] = *it+1;
        while (!stack.empty()) {
            int j = stack.back();
            stack.pop_back();
            for (int k : back[j]) if (!order[k]) {
                order[k] = *it+1;
                stack.push_back(k);
            }
        }
    }
    return order;
}

} // namespace mirch
