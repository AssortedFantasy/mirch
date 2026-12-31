#pragma once

#include "diode.hpp"
#include "physics_models.hpp"

namespace mirch {

// For isothermal cards with storage, breakdown or a series contact.
// The original two-terminal Shockley fast path remains allocation-free.
const PhysicsModel& junction_diode_model();
const PhysicsModel& layout_diode_model();
inline bool junction_model(const PhysicsModel* model) {
    return model == &junction_diode_model() || model == &layout_diode_model();
}
inline bool junction_diode(const Device& d) {
    return d.physics && junction_model(d.physics->model);
}
inline bool layout_diode(const Device& d) {
    return d.physics && d.physics->model == &layout_diode_model();
}
void bind_diode_geometry(Device&, const vector<std::pair<string,double>>& fields);
struct DiodeLayout {
    double celsius, area, perimeter, bottom, edge, overlap, series;
};
DiodeLayout diode_layout(const Device&, double ambient_k);
double junction_multiplier(const Device&);
double junction_temperature(const Device&, double ambient_k);
double junction_conduction(const Device&, double ambient_k, double v);
bool junction_simple_shot(const Device&);
void bind_junction(Model&, const vector<std::pair<string,double>>& fields);
bool valid_junction(const Vec& params, double kelvin);
void validate_junction(const Device&, const Vec& params, double kelvin);
DiodeData<double> junction_forward(const Device&, double kelvin);
double junction_transit(const Device&, double kelvin);
double junction_resistance(const Device&, double kelvin);
bool junction_breakdown(const Device&);
double junction_charge(const Device&, double kelvin, double v);
bool junction_storage(const Device&);
bool junction_depletion(const Device&);

} // namespace mirch
