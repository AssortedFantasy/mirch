#pragma once

#include "circuit.hpp"
#include "junction_diode.hpp"
#include "system.hpp"
#include <algorithm>

namespace mirch {

// A junction's internal charge is behind its branch current. A terminal
// shared only by these branches and windings therefore has an exact
// homogeneous KCL row, even with depletion and transit charge. Decline
// other device laws with additional ports outside the fixed pin array.
inline Entries winding_branch_kcl(const Circuit& c) {
    if (std::none_of(c.devices.begin(),c.devices.end(),
                     [](const Device& d) { return d.kind==Kind::L; })) return {};
    vector<bool> eligible(c.nodes,true);
    for (const auto& d : c.devices) {
        if (d.kind==Kind::K) continue;
        if (d.kind==Kind::L || junction_diode(d)) {
            if (d.branch<c.nodes || d.branch>=c.size()) return {};
            continue;
        }
        if (d.physics) return {};
        switch (d.kind) {
        case Kind::NMOS: case Kind::PMOS:
            if (d.model.level!=1) return {};
            break;
        case Kind::V: case Kind::I: case Kind::R: case Kind::C: case Kind::D:
            break;
        default: return {};
        }
        for (int pin : d.pin) if (pin>=0 && pin<c.nodes) eligible[pin]=false;
    }
    Entries kcl;
    for (const auto& d : c.devices) if (d.kind==Kind::L || junction_diode(d))
        for (int i=0; i<2; ++i) if (int pin=d.pin[i]; pin>=0 && pin<c.nodes && eligible[pin])
            kcl.push_back({pin,d.branch,i ? -1. : 1.});
    return kcl;
}

// Solve for the change from the accepted state. Rounding the absolute
// sum first can drive an entire secondary by L*ulp(I)/h. Only change the
// correction RHS. Preserve the original endpoint residual and KCL tests.
inline void winding_increments(const Entries& kcl, const Vec& dx, Vec& rhs) {
    for (auto e : kcl) rhs[e.row]=0;
    for (auto [i,j,v] : kcl) rhs[i]-=v*dx[j];
}

} // namespace mirch
