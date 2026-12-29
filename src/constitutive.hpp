#pragma once

#include "physics_ir.hpp"

namespace mirch {

// The input graph is a scalar Q(vp−vn) or Φ(i). Its symbolic slope is
// shared by the device stamp, slope jumps and terminal measurements.
void bind_constitutive_law(PhysicsModel&, PhysicsGraph, ExprId root, bool flux);

struct Device;
// Absolute value and differential slope, including the user's chosen
// reference for stored charge or flux.
std::pair<double,double> constitutive_bias(const Device&, double x);

} // namespace mirch
