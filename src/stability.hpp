#pragma once

#include <string>

namespace mirch {
struct Circuit;
struct System;

// Asymptotic decay of all finite modes of the homogeneous linear circuit.
// A transfer or a noise observation can miss an entire unstable subsystem.
struct Stability {
    std::string status = "unknown", method = "none", reason;
    std::string equilibrium = "unchecked";
    int finite_modes = -1, growing_modes = -1; // negative if not established
};
// If available, pass the bias Jacobians of this binding after AC correction.
Stability equilibrium_stability(const Circuit&,const System* derivatives=nullptr);
} // namespace mirch
