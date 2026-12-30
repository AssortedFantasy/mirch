#pragma once

#include "circuit.hpp"
#include "error.hpp"
#include "physics_models.hpp"

namespace mirch {

// Compact model setup discovers extra voltage unknowns after parser probes
// have been resolved. Keep every branch index in the final (current) block.
inline void append_private_nodes(Circuit& c, const vector<string>& names) {
    if (names.empty()) return;
    if (names.size() > static_cast<size_t>(std::numeric_limits<int>::max() - c.size()))
        throw Error("E_MODEL", "Internal model nodes exceed the circuit size limit.");
    const int count = static_cast<int>(names.size());
    c.names.insert(c.names.begin() + c.nodes, names.begin(), names.end());
    for (auto& d : c.devices) {
        if (d.branch >= c.nodes) d.branch += count;
#ifdef MIRCH_OSDI
        if (d.osdi_binding && !d.osdi_binding->flows.empty()) {
            d.osdi_binding = std::make_shared<OsdiBinding>(*d.osdi_binding);
            for (int& i : d.osdi_binding->flows) i += count;
        }
#endif
        if (d.control >= c.nodes) d.control += count;
        if (d.physics && !d.physics->current_inputs.empty()) {
            if (!d.physics.unique()) d.physics = std::make_shared<PhysicsDeviceData>(*d.physics);
            for (auto& input : d.physics->current_inputs) input.second += count;
        }
    }
    for (auto& q : c.queries) {
        if (q.index >= c.nodes) q.index += count;
        if (q.negative >= c.nodes) q.negative += count;
    }
    c.nodes += count;
}

} // namespace mirch
