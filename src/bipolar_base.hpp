#pragma once
#include "bipolar.hpp"
#include "physics_models.hpp"

namespace mirch {

// Both spreading laws are separate, electrically connected four-pin
// devices. The intrinsic bipolar retains its original three junctions.
const PhysicsModel& base_model(bool crowding);
inline bool spreading_contact(const Device& d) {
    return d.physics && (d.physics->model == &base_model(true) ||
                         d.physics->model == &base_model(false));
}
void bind_base_contact(Device& contact, const Device& transistor, const Bipolar& model);

} // namespace mirch
