#pragma once

#include "types.hpp"

#include <cmath>
#include <limits>
#include <utility>

namespace mirch {

// A redundant capacitor constraint can involve three independently
// rounded binary64 inputs, e.g. 0.2 - 0.3 = -0.1. Compare in guard
// digits with a half-epsilon allowance per input, never a voltage atol.
inline bool consistent_voltage(long double a, long double b, long double difference) {
    const auto scale = std::abs(a)+std::abs(b)+std::abs(difference);
    return std::abs((a-b)-difference) <= std::numeric_limits<double>::epsilon()/2*scale;
}

// Recover every free voltage from capacitor differences and fixed rails.
// Ground occupies the last slot. Process it first so explicit grounded
// ICs take precedence over a longer path through a supply.
struct CapacitorInitial {
    vector<vector<std::pair<int,long double>>> edges;

    explicit CapacitorInitial(int count) : edges(count) {}

    void add(int a, int b, double ic) {
        edges[a].emplace_back(b,-ic);
        edges[b].emplace_back(a, ic);
    }

    bool solve(vector<int> known, vector<long double>& x) const {
        vector<int> queue;
        for (int i=int(known.size())-1; i>=0; --i) if (known[i]) queue.push_back(i);
        for (size_t k=0; k<queue.size(); ++k) {
            int i = queue[k];
            for (auto [j,diff] : edges[i]) {
                if (known[j]) {
                    if (!consistent_voltage(x[j],x[i],diff)) return false;
                } else {
                    known[j] = 1;
                    x[j] = x[i]+diff;
                    queue.push_back(j);
                }
            }
        }
        return queue.size() == known.size();
    }
};
} // namespace mirch
