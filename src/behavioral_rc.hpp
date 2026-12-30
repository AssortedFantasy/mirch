#pragma once

#include "behavior_events.hpp"
#include "compiled_plan.hpp"
#include "transient_feedback.hpp"

#include <algorithm>
#include <cmath>

namespace mirch {

// A grounded capacitor supplies an independent voltage state. Integrals
// can supply additional states, but no ideal source may impose a slope
// directly on the charge. A current law enables BDF's regenerative
// check on capacitor controls. Without one, retain the explicit release
// guard and require a step cap for the voltage feedback loop.
inline bool smooth_rc_feedback(const Circuit& c) {
    if (c.prebias || c.opt.rtol > 1e-5) return false;
    bool nonlinear = false, excited = false, storage = false, current = false;
    for (const auto& d : c.devices) {
        auto [p,n,u,v] = d.pin;
        switch (d.kind) {
        case Kind::R:
            if (!(d.value > 0)) return false;
            break;
        case Kind::C:
            if ((p < 0) == (n < 0) || !(d.value > 0) || d.source.wave != Wave::DC) return false;
            excited |= c.opt.given && d.ic != 0;
            storage = true;
            break;
        case Kind::I: case Kind::V:
            if (d.source.wave == Wave::DC) break;
            if (d.source.wave != Wave::Pulse && d.source.wave != Wave::PWL) return false;
            excited = true;
            break;
        case Kind::Physics: {
            if (!d.physics || !d.physics->behavior || d.physics->reads_time || d.physics->guarded ||
                !d.physics->current_inputs.empty()) return false;
            auto law = d.physics->model->build.target<BehaviorLaw>();
            if (!law || law->dynamic_condition || law->unlatched_condition ||
                std::ranges::any_of(law->states, &BehaviorLaw::State::differentiate)) return false;
            current |= d.branch < 0;
            nonlinear |= !physics_model_props(*d.physics->model).is_linear;
            break;
        }
        default: return false;
        }
    }
    if (!excited || !nonlinear || !storage) return false;
    if (!current && (c.opt.given || !std::isfinite(c.opt.maxstep))) return false;
    vector<bool> capacitor(c.nodes+1);
    for (const auto& d : c.devices) if (d.kind == Kind::C)
        capacitor[std::max(d.pin[0],d.pin[1])+1] = true;
    for (const auto& d : c.devices) {
        auto [p,n,u,v] = d.pin;
        if (d.kind == Kind::V || (d.physics && d.branch >= 0)) {
            if ((p < 0) == (n < 0) || capacitor[p+1] || capacitor[n+1]) return false;
        } else if (d.physics && ((p >= 0 && !capacitor[p+1]) || (n >= 0 && !capacitor[n+1])))
            return false;
    }
    auto controls = sdirk::Feedback(c,true,false).controllers();
    for (int i = 0; i < c.nodes; ++i) if (capacitor[i+1] && controls[i]) return true;
    return false;
}

} // namespace mirch
