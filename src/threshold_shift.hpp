#pragma once

#include "device.hpp"
#include "error.hpp"
#include <cmath>

namespace mirch {

inline bool supports_threshold_shift(const Device& d) {
    return (d.kind == Kind::NMOS || d.kind == Kind::PMOS) && !d.model.physics_model;
}

// Bind once, after copying the selected card into this device. Every
// Level 1 path (including fast paths) consumes the effective signed VTO.
// Compact models consume the shift themselves at device setup.
inline void bind_threshold(Device& d, double shift) {
    d.delvto = shift;
    if (d.model.level == 1) {
        d.model.vto += shift;
        if (!std::isfinite(d.model.vto))
            throw Error("E_RANGE", d.name + " vto + delvto must be finite");
    }
}

} // namespace mirch
