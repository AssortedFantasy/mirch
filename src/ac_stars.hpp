#pragma once

#include "ac_ports.hpp"

#include <algorithm>
#include <cstdint>
#include <unordered_map>

namespace mirch::stars {
// Compile a bounded-width star-mesh reduction once per fixed binding.
// Slot i<n is always the drop from node i to ground. Other slots face
// from the larger node index to the smaller. ~slot reverses a drop.
constexpr int width = 128; // maximum live neighbors, excluding ground
inline int slot(int e) { return e < 0 ? ~e : e; }
template<class Z> Z directed(Z v, int e) { return e < 0 ? -v : v; }

struct Edge {
    int a, b;
    double g = 0, c = 0;
    Phasor y(double w) const { return {g, w*c}; }
};

struct Star {
    size_t first, pairs;
    int count; // includes the branch to ground, even if its admittance is zero
};

struct Plan {
    vector<Edge> edges;
    vector<Star> order;
    vector<int> spokes, pairs, boundary;
    size_t original = 0;

    // AC revisits every pair at every frequency. A transient RC
    // factor can reconstruct updates from the ordered spokes alone.
    template<int limit=width,bool retain_pairs=true,class Fixed,class Stamp>
    bool compile(int n, const Fixed& fixed, size_t terminals, Stamp stamp) {
        vector<bool> removed(n);
        vector<vector<int>> adjacent(n);
        vector<int> degree(n);
        std::unordered_map<uint64_t,int> ids;
        for (int i=0; i<n; ++i) edges.push_back({i,-1});
        auto connect = [&](int a, int b) {
            bool rev = a < b;
            if (rev) std::swap(a,b);
            if (b < 0) return rev ? ~a : a;
            auto [it,added] = ids.try_emplace((uint64_t(a)<<32) | unsigned(b), int(edges.size()));
            if (added) {
                edges.push_back({a,b});
                adjacent[a].push_back(b);
                adjacent[b].push_back(a);
                ++degree[a]; ++degree[b];
            }
            return rev ? ~it->second : it->second;
        };
        stamp(connect);

        std::array<vector<int>, limit+1> ready;
        auto offer = [&](int i) {
            if (!fixed[i] && degree[i] <= limit) ready[degree[i]].push_back(i);
        };
        for (int i=0; i<n; ++i) offer(i);
        size_t work=0;
        while (order.size()+terminals < size_t(n)) {
            int i = -1;
            for (int d=0; d<=limit && i<0; ++d) {
                auto& bucket = ready[d];
                while (!bucket.empty()) {
                    int k = bucket.back();
                    bucket.pop_back();
                    if (!removed[k] && degree[k] == d) { i = k; break; }
                }
            }
            if (i < 0) return false; // too much fill, leave to the ordinary solver
            removed[i] = true;
            int count = 1, row[limit+1];
            row[0] = -1;
            for (int j : adjacent[i]) if (!removed[j]) {
                row[count++] = j;
                --degree[j];
            }
            work+=size_t(count)*(count-1)/2;
            if constexpr (retain_pairs) {
                // Cap the pair table at 64 MiB even on a very dense grid.
                if (work>std::min<size_t>(64*original,1<<24)) return false;
            } else {
                // Bound both retained entries and the arithmetic to
                // assemble their cliques even without the pair table.
                if (work>std::min<size_t>(1024*original,1<<26) ||
                    edges.size()>std::min<size_t>(64*original,1<<21)) return false;
            }
            order.push_back({spokes.size(), pairs.size(), count});
            for (int j=0; j<count; ++j) {
                spokes.push_back(connect(i,row[j]));
                for (int k=j+1; k<count; ++k) {
                    int slot=connect(row[j],row[k]);
                    if constexpr (retain_pairs) pairs.push_back(slot);
                }
            }
            for (int j=1; j<count; ++j) offer(row[j]);
        }
        for (int i=0; i<int(edges.size()); ++i) {
            const auto& e = edges[i];
            if (fixed[e.a] && (e.b < 0 || fixed[e.b])) boundary.push_back(i);
        }
        return true;
    }

};
} // namespace mirch::stars
