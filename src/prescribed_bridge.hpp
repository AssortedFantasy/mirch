#pragma once

#include "behavior_events.hpp"
#include "junction_diode.hpp"

#include <algorithm>

namespace mirch::sdirk {

// In a bridge a voltage law across gate and source ties the two pins in
// the connectivity graph. If Vgs depends only on independent excitation,
// there is no regenerative loop. At fixed Vgs the body-free MOS1 channel
// is monotone in Vds, including in reverse operation. Require unloaded
// gates, static laws and an acyclic path from independent voltages.
inline bool prescribed_bridge(const Circuit& c) {
    if (c.prebias || c.opt.given || c.opt.rtol > 1e-4) return false;
    if (std::none_of(c.devices.begin(),c.devices.end(),[](const auto& d) {
        return d.physics && d.physics->behavior && d.branch >= 0;
    })) return false;
    bool winding = false, storage = false, junction = false, channel = false;
    vector<bool> fixed(c.nodes), loaded(c.nodes);
    vector<int> drive(c.nodes,-2);
    vector<const Device*> laws;
    auto load = [&](int i) { if (i >= 0) loaded[i] = true; };
    for (const auto& d : c.devices) {
        auto [p,n,s,b] = d.pin;
        if (d.physics && d.physics->behavior) {
            auto law = d.physics->model->build.target<BehaviorLaw>();
            if (!law || d.branch < 0 || p < 0 || !law->states.empty() ||
                !d.physics->current_inputs.empty() || law->dynamic_condition ||
                law->unlatched_condition || drive[p] != -2) return false;
            for (const auto& g : law->boundaries)
                if (g.surface != BehaviorLaw::Surface::Knot) return false;
            drive[p] = n;
            laws.push_back(&d);
            continue;
        }
        if (d.model.relay || (d.kind != Kind::V && d.source.wave != Wave::DC)) return false;
        if (junction_diode(d)) {
            if (junction_storage(d)) {
                if (!(junction_resistance(d,c.opt.temp_c+273.15) > 0)) return false;
                junction = true;
            }
        } else {
            if (d.physics) return false;
            switch (d.kind) {
            case Kind::V:
                if ((p < 0) == (n < 0)) return false;
                fixed[std::max(p,n)] = true;
                break;
            case Kind::R: if (!(d.value > 0)) return false; break;
            case Kind::L: winding = true; break;
            case Kind::C: storage |= d.value > 0; break;
            case Kind::D: break;
            case Kind::NMOS: case Kind::PMOS:
                if (n < 0 || d.model.level != 1 || d.model.gamma || d.model.cgs ||
                    d.model.cgd || d.model.lambda < 0 || s != b) return false;
                channel = true;
                n = s;
                break;
            default: return false;
            }
        }
        load(p);
        load(n);
    }
    if (!channel || !winding || !storage || !junction) return false;
    for (const auto& d : c.devices) if (d.kind == Kind::NMOS || d.kind == Kind::PMOS)
        if (drive[d.pin[1]] != d.pin[2]) return false;
    vector<int> degree(c.nodes), ready;
    vector<vector<int>> users(c.nodes);
    for (auto d : laws) {
        int out = d->pin[0];
        if (loaded[out]) return false;
        const auto& law = *d->physics;
        for (int j = 2; j < law.model->num_external_ports(); ++j) {
            int i = law.resolved_pins[j];
            if (i < 0 || fixed[i]) continue;
            if (drive[i] != -1) return false;
            users[i].push_back(out);
            ++degree[out];
        }
        if (!degree[out]) ready.push_back(out);
    }
    for (size_t k = 0; k < ready.size(); ++k)
        for (int i : users[ready[k]]) if (!--degree[i]) ready.push_back(i);
    return ready.size() == laws.size();
}

} // namespace mirch::sdirk
