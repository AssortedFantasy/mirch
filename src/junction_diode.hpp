#pragma once

#include "diode.hpp"
#include "physics_models.hpp"

namespace mirch {

// For isothermal cards with storage, breakdown or a series contact.
// The original two-terminal Shockley fast path remains allocation-free.
const PhysicsModel& junction_diode_model();
inline bool junction_diode(const Device& d) {
    return d.physics && d.physics->model == &junction_diode_model();
}
void bind_junction(Model&, const vector<std::pair<string,double>>& fields);
bool valid_junction(const Vec& params, double kelvin);
void validate_junction(const Device&, const Vec& params, double kelvin);
DiodeData<double> junction_forward(const Device&, double kelvin);
double junction_transit(const Device&, double kelvin);
double junction_resistance(const Device&, double kelvin);
bool junction_breakdown(const Device&);
double junction_breakdown_current(const Device&, double kelvin, double v);
double junction_charge(const Device&, double kelvin, double v);
bool junction_storage(const Device&);
bool junction_depletion(const Device&);

} // namespace mirch
