#include "prebias.hpp"
#include "error.hpp"
#include "dc.hpp"
#include "switches.hpp"
#include "voltage_reference.hpp"
#include <cmath>

namespace mirch {

Vec prebias_start(Circuit& c, Stats& stats) {
    if (c.opt.given || !(c.prebias.release_at_zero ||
                         (c.prebias.current_ramp > 0 && c.prebias.current_ramp < c.opt.stop)))
        throw Error("E_IC", "Prebias requires a current ramp inside the transient and no given state.");
    const int n = c.size();
    const auto first = c.devices.size();
    c.devices.reserve(first + c.prebias.clamps.size());
    for (const auto& clamp : c.prebias.clamps) {
        if (clamp.node < 0 || clamp.node >= c.nodes || !std::isfinite(clamp.volts))
            throw Error("E_IC", clamp.origin + " Invalid prebias node or voltage.");
        auto& d = c.devices.emplace_back();
        d.kind = Kind::V;
        d.name = "prebias(" + c.names[clamp.node] + ")";
        d.origin = clamp.origin;
        d.pin[0] = clamp.node;
        d.value = clamp.volts;
        d.branch = c.size();
        c.names.push_back("i(" + d.name + ")");
    }

    // Use the actual OP, including private device nodes. Solving another
    // OP after releasing the voltage constraints can select a different
    // equilibrium, even at exactly the same current.
    Vec x = transient_bias(c,stats);
    stats.clamp_currents.assign(x.begin()+n, x.end());
    if (c.prebias.release_at_zero) {
        // A clamped DC branch current need not be the released current.
        // Preserve storage, then recompute the actual right-limit KCL.
        c.devices.resize(first);
        c.names.resize(n);
        x.resize(n);
        // Discover isolated returns only after removing the clamps.
        // Shift every node in each island by the same amount before
        // holding the capacitor drops. Private junction drops stay put.
        vector<bool> isolated;
        auto offsets = voltage_references(c,&isolated,&x);
        for (size_t i=0; i<offsets.size(); ++i) x[i] -= offsets[i];
        ground_isolated_returns(c,isolated);
        return project_event(c,x,0,stats);
    }
    for (auto i = first; i < c.devices.size(); ++i) {
        auto& d = c.devices[i];
        // The branch and current source both count positive to ground.
        // At t=0 the replacement preserves every original KCL equation.
        d.kind = Kind::I;
        d.value = 0;
        d.source.wave = Wave::PWL;
        d.source.args = {0, x[d.branch], c.prebias.current_ramp, 0};
        d.branch = -1;
    }
    x.resize(n);
    c.names.resize(n);
    return x;
}

} // namespace mirch
