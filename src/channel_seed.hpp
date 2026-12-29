#pragma once

#include "device_plan.hpp"
#include "node_groups.hpp"

namespace mirch {

// Cold Newton guess for feed-forward complementary gates. A resistor
// has zero drop *in the guess*. Require one pair of rails and paths to
// exactly one rail at each output, regardless of device
// order or drain/source orientation. This is never an operating point.
inline bool channel_seed(const Circuit& c, Vec& x) {
    if (!c.nodeset.empty() || c.prebias) return false;
    // Allocate only through the last external pin. A compact device
    // can contribute several further private coordinates to c.nodes.
    int n = 1;
    for (const auto& d : c.devices)
        for (int pin : d.pin) n = std::max(n,pin+2); // ground is slot 0
    NodeGroups wires(n);
    double high = 0;
    vector<int> drives;
    for (const auto& d : c.devices) {
        int a = d.pin[0]+1, b = d.pin[1]+1;
        switch (d.kind) {
        case Kind::R:
            if (!(d.value > 0)) return false;
            [[fallthrough]];
        case Kind::L:
            wires.join(a,b);
            break;
        case Kind::C: break;
        case Kind::V: {
            double v = d.source.at(0,d.value);
            if (v == 0) {
                wires.join(a,b);
            } else {
                if (a && b) return false;
                if (!a) v = -v;
                if (v <= 0 || (high && v != high)) return false;
                high = v;
                drives.push_back(std::max(a,b));
            }
            break;
        }
        case Kind::NMOS:
        case Kind::PMOS:
            if (!d.model.cmg() && !d.model.psp() && d.model.level != 54) return false;
            break;
        default: return false;
        }
    }
    if (!high) return false;
    vector<int> level(n,-1); // unknown, low or high
    vector<int> sides(n); // 1 for n-channel, 2 for p-channel, 3 for a shared output
    for (int i : drives) level[wires.find(i)] = 1;
    if (level[0] == 1) return false;
    level[0] = 0;

    // Each island contains all possible paths between internal nodes,
    // including off channels. Resistive interconnect lives in wires.
    NodeGroups island(n);
    struct Channel { int a, b, gate; bool p; };
    vector<Channel> channels;
    auto wire = [&](int pin){ return wires.find(pin+1); };
    for (const auto& d : c.devices) {
        if (d.kind != Kind::NMOS && d.kind != Kind::PMOS) continue;
        bool p = d.kind == Kind::PMOS;
        if (level[wire(d.pin[3])] != p) return false;
        int a = wire(d.pin[0]), b = wire(d.pin[2]);
        if (level[a] >= 0) std::swap(a,b);
        if (level[a] >= 0 || (level[b] >= 0 && level[b] != p)) return false;
        if (level[b] < 0) island.join(a,b);
        sides[a] |= 1 << p;
        sides[b] |= 1 << p;
        channels.push_back({a,b,wire(d.pin[1]),p});
    }

    // Topological order from prescribed gates. A floating tap cannot
    // enable a channel. Reject cycles even if a partial bias looks valid.
    struct Block {
        vector<Channel> inputs;
        vector<int> outgoing;
        int pending = 0;
    };
    vector<Block> blocks(n);
    for (auto channel : channels) {
        int i = island.find(channel.a), g = channel.gate;
        blocks[i].inputs.push_back(channel);
        if (level[g] < 0) {
            if (sides[g] != 3) return false;
            ++blocks[i].pending;
            blocks[island.find(g)].outgoing.push_back(i);
        }
    }
    vector<int> ready;
    for (int i=0; i<n; ++i)
        if (!blocks[i].inputs.empty() && !blocks[i].pending) ready.push_back(i);
    NodeGroups path(n);
    size_t visited = 0;
    for (size_t k=0; k<ready.size(); ++k) {
        auto& block = blocks[ready[k]];
        visited += block.inputs.size();
        for (auto [a,b,gate,p] : block.inputs) {
            int g = level[path.find(gate)];
            if (g < 0) return false;
            if (p ? g == 1 : g == 0) continue;
            a = path.find(a);
            b = path.find(b);
            if (level[a] >= 0 && level[b] >= 0 && level[a] != level[b]) return false;
            path.join(a,b);
            level[path.find(a)] = std::max(level[a],level[b]);
        }
        for (int next : block.outgoing)
            if (!--blocks[next].pending) ready.push_back(next);
    }
    if (visited != channels.size() || !visited) return false;
    for (int i=0; i<n; ++i)
        if (sides[i] == 3 && level[path.find(i)] < 0) return false;

    // An isolated tap in an off stack has no switch-level voltage.
    // Start one thermal voltage from its body rail. Newton will resolve
    // the actual leakage balance, including intrinsic contact currents.
    double thermal = std::min(high/2,(c.opt.temp_c+273.15)*(1.380649e-23/1.602176634e-19));
    for (int i=1; i<n; ++i) {
        int w = wires.find(i), v = level[path.find(w)];
        if (v >= 0) x[i-1] = high*v;
        else if (sides[w]) x[i-1] = sides[w] == 1 ? thermal : high-thermal;
    }
#if defined(MIRCH_OSDI) || defined(MIRCH_BSIM4)
    vector<std::pair<int,int>> contacts;
    for (const auto& d : c.devices) {
#ifdef MIRCH_OSDI
        if (d.model.uses_osdi()) osdi_contact_charges(d,contacts);
#endif
#ifdef MIRCH_BSIM4
        if (d.bsim) bsim_intrinsic_pins(d,&contacts);
#endif
    }
    for (auto [pin,inner] : contacts) x[inner] = x[pin];
#endif
    return true;
}

} // namespace mirch
