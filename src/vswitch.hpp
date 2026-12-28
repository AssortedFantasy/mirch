#pragma once

#include "device.hpp"
#include "physics_models.hpp"

namespace mirch {

// VSWITCH has a single-valued continuous resistance, unlike SW and CSW.
const PhysicsModel& vswitch_model();

inline bool continuous_switch(const Device& d) {
    return d.physics && d.physics->model == &vswitch_model();
}

double vswitch_conductance(const Device&, double control);
double vswitch_control_slope(const Device&, double control, double current);

} // namespace mirch
