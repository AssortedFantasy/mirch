#pragma once

#include "circuit.hpp"
#include "junction_diode.hpp"
#include "node_groups.hpp"
#include "system.hpp"
#include <algorithm>
#include <cmath>

namespace mirch {

// Only winding currents store history. Every nodal balance and every
// independent voltage constraint must hold instantaneously, including
// at a change of switch state.
inline bool winding_storage_only(const Circuit& c) {
    bool winding = false;
    for (const auto& d : c.devices) {
        if (d.physics) return false;
        switch (d.kind) {
        case Kind::L: winding = true; break;
        case Kind::R: case Kind::V: case Kind::I: case Kind::K: break;
        default: return false;
        }
    }
    return winding;
}

// Screen against the full switching range. A weak reference can
// become the only return when a winding commutates. Reserve two
// thirds of the significand for the next step's error estimate.
inline bool weak_winding_return(const Circuit& c) {
    double lo = infinity, hi = 0;
    for (const auto& d : c.devices) if (d.kind == Kind::R) {
        if (d.model.relay) {
            lo = std::min(lo,d.model.relay->ron);
            hi = std::max(hi,d.model.relay->roff);
        } else {
            lo = std::min(lo,std::abs(d.value));
            hi = std::max(hi,std::abs(d.value));
        }
    }
    return lo < std::cbrt(std::numeric_limits<double>::epsilon()) * hi;
}

// A junction's internal charge is behind its branch current. A terminal
// shared only by these branches, fixed resistors and windings has a
// homogeneous linear KCL row, even with depletion and transit charge.
// Ground the groups touching a MOS terminal. A BSIM4 channel on a
// separate primary does not alter the secondary KCL.
inline Entries winding_branch_kcl(const Circuit& c) {
    if (std::none_of(c.devices.begin(),c.devices.end(),
                     [](const Device& d) { return d.kind==Kind::L; })) return {};
    // Only an entire floating group has a winding-current constraint.
    // A rectifier tied to a source can correct a real incoming KCL
    // error via that source. Enforcing zero increments at its bus would
    // freeze the error as the junctions turn off.
    NodeGroups groups(c.nodes+1);
    for (const auto& d : c.devices) {
        if (d.kind==Kind::K) continue;
        if (d.kind==Kind::R && !d.model.relay && d.value>0 && !d.physics) {
            groups.join(d.pin[0]+1,d.pin[1]+1);
            continue;
        }
        if (d.kind==Kind::L || junction_diode(d)) {
            if (d.branch<c.nodes || d.branch>=c.size()) return {};
            if (d.kind!=Kind::L) groups.join(d.pin[0]+1,d.pin[1]+1);
            continue;
        }
        if (d.physics) return {};
        switch (d.kind) {
        case Kind::NMOS: case Kind::PMOS:
            if (d.model.level!=1 && d.model.level!=54) return {};
            break;
        case Kind::V: case Kind::I: case Kind::R: case Kind::C: case Kind::D:
            break;
        default: return {};
        }
        for (int pin : d.pin) if (pin>=0 && pin<c.nodes) groups.join(pin+1,0);
    }
    vector<bool> winding(c.nodes+1);
    for (const auto& d : c.devices) if (d.kind==Kind::L)
        for (int i : {d.pin[0],d.pin[1]}) winding[groups.find(i+1)]=true;
    winding[0]=false;
    Entries kcl;
    for (const auto& d : c.devices) {
        if (d.kind!=Kind::L && d.kind!=Kind::R && !junction_diode(d)) continue;
        for (int i=0; i<2; ++i) if (int pin=d.pin[i]; winding[groups.find(pin+1)]) {
            if (d.branch>=0) kcl.push_back({pin,d.branch,i ? -1. : 1.});
            else {
                kcl.push_back({pin,pin,1./d.value});
                kcl.push_back({pin,d.pin[1-i],-1./d.value});
            }
        }
    }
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
