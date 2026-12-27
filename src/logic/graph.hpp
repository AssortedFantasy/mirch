#pragma once

#include "device.hpp"
#include "logic/step.hpp"
#include <algorithm>
#include <cmath>

namespace mirch::directed {

struct Sets {
    vector<int> parent;
    explicit Sets(int n) : parent(n,-1) {}
    int root(int x) {
        if (parent[x] < 0) return x;
        return parent[x] = root(parent[x]);
    }
    void join(int x, int y) {
        x = root(x);
        y = root(y);
        if (x == y) return;
        if (parent[x] > parent[y]) std::swap(x,y);
        parent[x] += parent[y];
        parent[y] = x;
    }
};

struct Group {
    vector<int> nodes;
    vector<const Device*> devices;
    vector<int> next;
    int needs = 0;
};

// In addition to the static CMOS topology checks, bound every device
// current and its partials on the closed rail box. Only a diagonal,
// positive capacitance matrix with a grounded IC on every dynamic node
// can qualify. Unsupported or unrepresentable arithmetic disables pruning.
inline bool bounded(const Group& group, double rail, double stop) {
    if (!std::isnormal(rail)) return false;
    Row loads{};
    vector<int> ids = group.nodes;
    auto add_pin = [&](int pin) {
        if (std::find(ids.begin(),ids.end(),pin) == ids.end()) ids.push_back(pin);
    };
    long double g = 0;
    double sum_c = 0;
    for (auto d : group.devices) {
        auto [p,m,s,b] = d->pin;
        add_pin(p);
        add_pin(m);
        if (d->kind == Kind::C) {
            if (p >= 0 && m >= 0) return false;
            int node = std::max(p,m);
            auto i = std::find(group.nodes.begin(),group.nodes.end(),node);
            if (i == group.nodes.end()) return false;
            loads[i-group.nodes.begin()] += d->value;
            sum_c += d->value;
        } else {
            if ((d->kind != Kind::NMOS && d->kind != Kind::PMOS) || d->model.gamma)
                return false;
            add_pin(s);
            double beta = d->model.kp*(d->w/d->l);
            if (!std::isnormal(beta) || !(beta > 0) || !(d->model.lambda >= 0)) return false;
            long double modulation = 1 + (long double)d->model.lambda*rail;
            if (modulation > std::numeric_limits<double>::max()/4 ||
                beta*modulation > std::numeric_limits<double>::max()/4) return false;
            // Each source, drain and gate partial is bounded by 3 times
            // beta*rail*modulation, and |I| <= beta*rail^2*modulation.
            g += 3*beta*modulation*rail;
        }
        if (ids.size() > max_pins) return false;
    }
    if (!std::isnormal(sum_c)) return false;
    double min_c = *std::min_element(loads.begin(),loads.begin()+group.nodes.size());
    if (!std::isnormal(min_c) || !std::isnormal(1/min_c)) return false;
    constexpr double limit = std::numeric_limits<double>::max()/64;
    long double rate = g/min_c;
    return g < limit && g*rail < limit && g*rail*stop < limit &&
           rate < limit && rate*rail < limit && rate*rail*stop < limit &&
           rate*stop < std::sqrt(limit);
}

template<class T> void count_pruned(T& stats) {
    if constexpr (requires { stats.logic_pruned; }) ++stats.logic_pruned;
}
} // namespace mirch::directed
