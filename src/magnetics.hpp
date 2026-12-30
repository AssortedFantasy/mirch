#pragma once

#include "circuit.hpp"
#include "error.hpp"
#include <algorithm>
#include <cmath>

namespace mirch {
// K carries a dimensionless coefficient. Compute M from this binding's
// self inductances, including direct L edits between solves.
inline double mutual_inductance(const Circuit& c, const Device& d) {
    auto [i,j] = d.windings;
    if (c.devices[i].source.wave != Wave::DC || c.devices[j].source.wave != Wave::DC)
        throw Error("E_COUPLING",d.origin + " " + d.name + " requires constant self inductances.");
    // Take the roots before multiplying to avoid overflow and underflow.
    auto root = [&](int k) { return std::sqrt(static_cast<long double>(c.devices[k].value)); };
    double m = d.value * (root(i) * root(j));
    if (!std::isfinite(m) || (m == 0 && d.value != 0))
        throw Error("E_COUPLING",d.origin + " " + d.name + " mutual inductance outside numeric range.");
    return m;
}
// Valid semidefinite matrices return false when a flux mode is absent.
bool validate_couplings(const Circuit&);
// DC treats every L as a short. AC without bias and given-state startup
// can bypass that stronger topology check.
void check_winding_constraints(const Circuit&, const Vec* initial = nullptr);

// A circuit copy can shed transmission lines or nonlinear devices.
// Renumber the retained winding references in the same operation.
template<class Predicate>
void filter_devices(Circuit& c, Predicate remove) {
    vector<int> index;
    if (std::any_of(c.devices.begin(), c.devices.end(),
                    [](const Device& d){ return d.kind == Kind::K; }))
        index.resize(c.devices.size(), -1);
    size_t kept = 0;
    for (size_t i = 0; i < c.devices.size(); ++i) {
        if (remove(c.devices[i])) continue;
        if (!index.empty()) index[i] = int(kept);
        if (kept != i) c.devices[kept] = std::move(c.devices[i]);
        ++kept;
    }
    c.devices.resize(kept);
    if (!index.empty()) for (auto& d : c.devices) if (d.kind == Kind::K) {
        for (int& i : d.windings) {
            i = index.at(i);
            if (i < 0) throw Error("E_COUPLING",d.name + " lost a winding during reduction.");
        }
    }
}
} // namespace mirch
