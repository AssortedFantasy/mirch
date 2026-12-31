#pragma once

#include "circuit.hpp"
#include "compiled_plan.hpp"
#include "junction_diode.hpp"
#include "node_groups.hpp"
#include "stamp.hpp"
#include "storage.hpp"

namespace mirch {

// Find components tied to ground by one voltage source or resistor.
// The DC seed may use its initial value. A trajectory needs a constant
// reference so that derivatives of local and global voltages coincide.
// Ground occupies slot zero in the connectivity forest.
inline Vec voltage_references(const Circuit& c, vector<bool>* isolated = nullptr,
                              const Vec* clamped = nullptr) {
    bool trajectory = isolated != nullptr;
    NodeGroups domains(c.nodes+1);
    for (const auto& d : c.devices) {
        int i = d.pin[0], j = d.pin[1];
        switch (d.kind) {
        case Kind::K:
            if (!trajectory) return {};
            // Mutual flux transfers no net charge between windings.
            break;
        case Kind::R:
            if (!trajectory) {
                domains.join(i+1,j+1);
                break;
            }
            [[fallthrough]];
        case Kind::V:
            // Count grounded references after all joins.
            if (i < 0 || j < 0) break;
            [[fallthrough]];
        case Kind::L: case Kind::I:
            domains.join(i+1,j+1);
            break;
        case Kind::C:
            // A constant C stores a constant extra charge C*(Vp0-Vn0)
            // across references. For changing C that term drives current.
            // Given initial voltages are physical terminal differences.
            if (trajectory && (c.opt.given || d.source.wave != Wave::DC)) domains.join(i+1,j+1);
            break;
        case Kind::E: case Kind::G:
            // A differential sense port transfers a voltage, never
            // charge. Its output can have an independent DC reference.
            domains.join(d.pin[2]+1,d.pin[3]+1);
            [[fallthrough]];
        case Kind::D: case Kind::Physics:
            if (!trajectory) return {};
            // The junction diode's private Vj is already a difference.
            // Keep external terminal pairs together, including nonlinear
            // storage whose slope depends on the physical terminal bias.
            if (d.kind == Kind::Physics &&
                !(voltage_cap(d) || nonlinear_coil(d) || junction_diode(d))) return {};
            domains.join(i+1,j+1);
            break;
        case Kind::NMOS: case Kind::PMOS:
            if (d.physics || (d.model.level != 1 && d.model.level != 54 &&
                              !d.model.cmg() && !d.model.psp())) return {};
            for (int pin : d.pin) domains.join(i+1,pin+1);
#ifdef MIRCH_BSIM4
            for (int n=0; n<d.bsim_count; ++n)
                domains.join(i+1,d.bsim_start+n+1);
#endif
#ifdef MIRCH_OSDI
            for (int n=0; n<d.osdi_count; ++n)
                if (!osdi_local(d,n)) domains.join(i+1,d.osdi_start+n+1);
#endif
            break;
        default: return {};
        }
    }
    // NodeGroups roots are minima. Group zero touches physical ground.
    // A second source makes the choice ambiguous. Local model quantities
    // such as series voltage drops have no reference at all.
    Vec drive(c.nodes+1);
    vector<bool> seen(c.nodes+1), sole(c.nodes+1);
    for (const auto& d : c.devices) if (d.kind == Kind::V || (trajectory && d.kind == Kind::R)) {
        int i = d.pin[0], j = d.pin[1];
        if (i >= 0 && j >= 0) continue;
        int root = domains.find(std::max(i,j)+1);
        if (!root) continue;
        // The SIN offset is constant even for a delayed, damped or
        // phase-shifted source. Its value at t=0 can include signal.
        bool sine = trajectory && !clamped && !c.opt.given && d.kind == Kind::V &&
                    d.source.wave == Wave::Sin && d.source.args[0] != 0;
        sole[root] = !seen[root] && (!trajectory || d.source.wave == Wave::DC || sine);
        drive[root] = 0;
        if (sole[root] && d.kind == Kind::V)
            drive[root] = (i < 0 ? -1 : 1)*(sine ? d.source.args[0] : d.source.at(0,d.value));
        seen[root] = true;
    }
    // A single grounding element also carries exactly zero current
    // if no capacitor links this component to anything else. Sum all
    // KCL rows: every device current and displacement cancels internally.
    if (isolated) {
        // A released clamp can leave an entire island at a large common
        // voltage. Translate the clamped state only for isolated returns
        // whose physical right limit is zero. Other domains stay global.
        if (clamped) std::fill(drive.begin(),drive.end(),0);
        for (const auto& d : c.devices) if (d.kind == Kind::C) {
            int a = domains.find(d.pin[0]+1), b = domains.find(d.pin[1]+1);
            if (a != b) sole[a] = sole[b] = false;
        }
        for (const auto& d : c.devices) if ((d.kind == Kind::V || d.kind == Kind::R) && d.source.wave == Wave::DC) {
            int i = d.pin[0], j = d.pin[1];
            if (i >= 0 && j >= 0) continue;
            int pin = std::max(i,j), root = domains.find(pin+1);
            if (!root || !sole[root]) continue;
            if (clamped) {
                if (d.kind == Kind::V && d.value) continue;
                drive[root] = (*clamped)[pin];
            }
            if (isolated->empty()) isolated->resize(c.nodes);
            (*isolated)[pin] = true;
        }
    }
    Vec reference;
    for (int i=0; i<c.nodes; ++i) {
        double dc = drive[domains.find(i+1)];
        if (!dc) continue;
        if (reference.empty()) reference.resize(c.nodes);
        reference[i] = dc;
    }
    return reference;
}

// Keep the sole grounding element so its reported voltage and current
// remain available. All other devices use the exact local ground.
inline void ground_isolated_returns(Circuit& c, const vector<bool>& isolated) {
    if (isolated.empty()) return;
    for (auto& d : c.devices) {
        if ((d.kind == Kind::V || d.kind == Kind::R) && (d.pin[0] < 0 || d.pin[1] < 0)) continue;
        bool changed = false;
        for (int& pin : d.pin) if (pin >= 0 && isolated[pin]) {
            pin = -1;
            changed = true;
        }
        if (changed && d.physics) {
            d.physics = std::make_shared<PhysicsDeviceData>(*d.physics);
            resolve_physics_pins(d,d.physics->resolved_pins);
        }
    }
}

} // namespace mirch
