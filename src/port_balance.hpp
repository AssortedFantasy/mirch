#pragma once

#include "scattering.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <map>
#include <numeric>
#include <tuple>

namespace mirch {

// Exact ratio of two positive admittances of the same kind. The common
// jω factor cancels for capacitors. Store the ratio as an odd numerator,
// odd denominator and binary exponent, avoiding rounded cross products.
inline auto port_admittance_ratio(Kind kind, double a, double b) {
    auto split = [](double x) {
        static_assert(std::numeric_limits<double>::radix == 2 &&
                      std::numeric_limits<double>::digits <= 64);
        int e;
        const double fraction = std::frexp(x,&e);
        auto m = std::uint64_t(std::ldexp(fraction,std::numeric_limits<double>::digits));
        int zeros = std::countr_zero(m);
        return std::pair{m >> zeros, e + zeros};
    };
    if (kind == Kind::R) std::swap(a,b);
    auto [num,p] = split(a);
    auto [den,q] = split(b);
    auto divisor = std::gcd(num,den);
    return std::tuple{num/divisor,den/divisor,p-q};
}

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
    // vanish. Each original KCL is then empty or a positive multiple of
    // the first nonempty one. If their sum vanishes, each original equation
    // must therefore hold independently. Match full edge lists to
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
        if (row == first) continue;
        if (row.size() != first.size()) return false;
        auto [node,type,weight] = row.front();
        auto ratio = port_admittance_ratio(type,weight,std::get<2>(first.front()));
        for (size_t i=0; i<row.size(); ++i) {
            auto [a,kind,value] = row[i];
            auto [b,other,base] = first[i];
            if (a != b || kind != other || port_admittance_ratio(kind,value,base) != ratio) return false;
        }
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
