#pragma once

#include "circuit.hpp"
#include "junction_diode.hpp"
#include "node_groups.hpp"
#include "system.hpp"
#include "wide_float.hpp"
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

// A rounded mismatch between series winding currents would drive an
// entire secondary by L*ulp(I)/h. Correct the change in net current
// entering each resistive group. Keep the absolute residual on every
// other row so that local errors in resistor drops do not accumulate
// as the group moves in common mode.
struct WindingKCL {
    Entries boundary;
    vector<std::pair<int,int>> internal;

    void increments(const Vec& dx, Vec& rhs) const {
        for (auto e : boundary) rhs[e.row]=0;
        for (auto [i,j] : internal) rhs[i]-=rhs[j];
        for (auto [i,j,v] : boundary) rhs[i]-=v*dx[j];
    }
    // A winding tied to an uncharged diode can go from amperes
    // to reverse leakage in a tick. Freezing even a tiny current
    // imbalance across that transition gives L * imbalance / h
    // volts. Restore the absolute cut balance using both words.
    vector<detail::DoubleDouble> sum;
    void balance(const Vec& x, const Vec& low, Vec& rhs) {
        if (boundary.empty()) return;
        sum.resize(rhs.size());
        for (auto e : boundary) sum[e.row]={};
        for (auto [i,j,v] : boundary) sum[i]+=v*detail::DoubleDouble(x[j],low[j]);
        for (auto e : boundary) rhs[e.row]=-sum[e.row].hi;
        for (auto [i,j] : internal) rhs[i]-=rhs[j];
    }
    void clear_rows(Vec& rhs) const {
        for (auto e : boundary) rhs[e.row]=0;
        for (auto [i,j] : internal) rhs[j]=0;
    }
};

// A junction's internal charge is behind its branch current. A terminal
// shared only by these branches, fixed resistors and windings has a
// homogeneous linear KCL row, even with depletion and transit charge.
// Ground the groups touching a MOS terminal. A BSIM4 channel on a
// separate primary does not alter the secondary KCL.
inline WindingKCL winding_branch_kcl(const Circuit& c) {
    if (std::none_of(c.devices.begin(),c.devices.end(),
                     [](const Device& d) { return d.kind==Kind::L; })) return {};
    // Only an entire floating group has a winding-current constraint.
    // A rectifier tied to a source can correct a real incoming KCL
    // error via that source. Enforcing zero increments at its bus would
    // freeze the error as the junctions turn off.
    NodeGroups groups(c.nodes+1), resistors(c.nodes+1);
    for (const auto& d : c.devices) {
        if (d.kind==Kind::K) continue;
        if (d.kind==Kind::R && !d.model.relay && d.value>0 && !d.physics) {
            groups.join(d.pin[0]+1,d.pin[1]+1);
            if (d.branch<0) resistors.join(d.pin[0]+1,d.pin[1]+1);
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
    WindingKCL kcl;
    for (int i=0; i<c.nodes; ++i) if (winding[groups.find(i+1)]) {
        int root=resistors.find(i+1)-1;
        if (i!=root) kcl.internal.emplace_back(root,i);
    }
    for (const auto& d : c.devices) {
        if (d.kind!=Kind::L && !(d.kind==Kind::R && d.branch>=0) && !junction_diode(d)) continue;
        for (int i=0; i<2; ++i) if (int pin=d.pin[i]; winding[groups.find(pin+1)])
            kcl.boundary.push_back({resistors.find(pin+1)-1,d.branch,i ? -1. : 1.});
    }
    return kcl;
}

// On a shunted winding an ulp of absolute drive or winding current
// can generate R*ulp(I) of false terminal voltage. Between source knots
// KCL gives G*dv + di = h*I'. Use it for the correction only, preserving
// the absolute endpoint tests. Restrict this to fixed passive networks
// so that no stored charge or switch event can alter these rows.
class DrivenWindingKCL {
    struct Row {
        int node;
        vector<std::pair<const Source*,double>> drives;
        vector<std::pair<int,double>> terms;
    };
    vector<Row> rows;

public:
    explicit DrivenWindingKCL(const Circuit& c) {
        if (!winding_storage_only(c) || std::none_of(c.devices.begin(),c.devices.end(),
                [](const Device& d) { return d.kind==Kind::I && d.source.wave!=Wave::DC; })) return;
        NodeGroups paths(c.nodes+1);
        struct Pins { bool winding=false, resistance=false, ramp=false; int row=-1; };
        vector<Pins> pins(c.nodes);
        for (const auto& d : c.devices) {
            if (d.kind==Kind::K) continue;
            if (d.model.relay || (d.kind==Kind::R && d.value<=0) ||
                (d.kind==Kind::L && d.source.wave!=Wave::DC) || d.source.wave==Wave::Sin) return;
            if (d.kind==Kind::R || d.kind==Kind::V) paths.join(d.pin[0]+1,d.pin[1]+1);
            for (int i : {d.pin[0],d.pin[1]}) if (i>=0) {
                auto& p=pins[i];
                p.winding |= d.kind==Kind::L;
                p.resistance |= d.kind==Kind::R;
                p.ramp |= d.kind==Kind::I && d.source.wave!=Wave::DC;
            }
        }
        for (int i=0; i<c.nodes; ++i) {
            auto& p=pins[i];
            if (!p.winding || !p.resistance || !p.ramp || paths.find(i+1)) continue;
            p.row=rows.size();
            rows.push_back({i,{},{}});
        }
        for (const auto& d : c.devices) if (d.kind!=Kind::K) {
            for (int k : {0,1}) if (int i=d.pin[k]; i>=0 && pins[i].row>=0) {
                auto& r=rows[pins[i].row];
                double sign=k ? 1. : -1.;
                if (d.kind==Kind::I) r.drives.emplace_back(&d.source,sign);
                else if (d.branch>=0) r.terms.emplace_back(d.branch,sign);
                else {
                    r.terms.emplace_back(i,-1/d.value);
                    if (d.pin[1-k]>=0) r.terms.emplace_back(d.pin[1-k],1/d.value);
                }
            }
        }
    }

    // The resistive path to a reference makes these voltages continuous
    // even at a change in drive slope. Two settled stages can miss a
    // fast but resolvable transient if mistaken for an algebraic jump.
    void continuous(vector<bool>& dynamic) const {
        for (const auto& r : rows) dynamic[r.node]=true;
    }

    void clear(Vec& rhs) const {
        for (const auto& r : rows) rhs[r.node]=0;
    }

    void apply(Vec& rhs, const Vec* dx, double t, double h) const {
        for (const auto& r : rows) {
            detail::ProductSum sum{0};
            for (auto [source,sign] : r.drives) sum.add(sign*h*source->right_slope(t));
            if (dx) for (auto [j,v] : r.terms) sum.product(v,(*dx)[j]);
            rhs[r.node]=sum.value();
        }
    }
};
} // namespace mirch
