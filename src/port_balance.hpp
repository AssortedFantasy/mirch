#pragma once

#include "scattering.hpp"

#include <cmath>
#include <map>
#include <tuple>

namespace mirch {

// A relative current check cannot certify an exact null if rounding leaves
// a tiny voltage across every incident resistor. Try to prove that the
// failed node and all its neighbors have one common potential. Restrict
// this projection to an undriven set of nodes in a passive R/C network.
// The caller rechecks the original equations after any projection.
inline bool balance_null(const Circuit& c, const vector<WavePort>& ports, int active,
                         int failed, Vec& x, Vec& tail) {
    if (failed < 0 || failed >= c.nodes || c.nodes != c.size() || !c.cascades.empty())
        return false;

    vector<bool> member(c.nodes+1);
    member[failed+1] = true;
    auto neighbor = [&](int p, int n) {
        if (p == failed) member[n+1] = true;
        if (n == failed) member[p+1] = true;
    };
    for (const auto& d : c.devices) {
        if ((d.kind != Kind::R && d.kind != Kind::C) || d.source.wave != Wave::DC ||
            !(d.value > 0) || !std::isfinite(d.value)) return false;
        neighbor(d.pin[0],d.pin[1]);
    }
    for (auto [p,n,z] : ports) neighbor(p,n);
    if (member[0] || member[ports[active].p+1] || member[ports[active].n+1]) return false;

    // Contract this star. At a common voltage all internal branch currents
    // vanish. Each original KCL is then empty or identical to all the other
    // nonempty KCLs. The contracted equation enforces their sum, so it also
    // enforces every member's original equation. Match full edge lists to
    // avoid rounding two nearly equal admittances into an apparent tie.
    using Edge = std::tuple<int,Kind,double>;
    std::map<int,vector<Edge>> exterior;
    auto edge = [&](int a, int b, Kind kind, double value) {
        if (member[a+1] == member[b+1]) return;
        if (!member[a+1]) std::swap(a,b);
        exterior[a].emplace_back(b,kind,value);
    };
    for (const auto& d : c.devices) edge(d.pin[0],d.pin[1],d.kind,d.value);
    for (auto [p,n,z] : ports) edge(p,n,Kind::R,z);

    if (exterior.empty()) return false;
    const auto& [anchor,first] = *exterior.begin();
    for (auto& [k,row] : exterior) {
        std::sort(row.begin(),row.end());
        if (row != first) return false;
    }
    for (size_t k=0; k<x.size(); ++k)
        if (!std::isfinite(x[k]) || (!tail.empty() && !std::isfinite(tail[k]))) return false;

    auto project = [&](Vec& v) {
        for (int k=0; k<c.nodes; ++k) if (member[k+1])
            for (int a=0; a<2; ++a) v[2*k+a] = v[2*anchor+a];
        for (size_t i=0; i<ports.size(); ++i)
            if (member[ports[i].p+1] && member[ports[i].n+1])
                v[2*(c.nodes+i)] = v[2*(c.nodes+i)+1] = 0;
    };
    project(x);
    if (!tail.empty()) project(tail);
    return true;
}
} // namespace mirch
