#pragma once

#include "physics_ir.hpp"

#include <memory>
#include <string>
#include <vector>

namespace mirch {

struct Device;
struct Circuit;
void bind_physics_card(Device&);
bool is_thermal_node(const Circuit&, int index);
// Slot in Device::pin for the upstream thermal node, or -1 for other laws.
int thermal_sink_pin(const Device&);

// Declarative physical law catalog — every law written ONCE via PhysicsModel.
const PhysicsModel& jfet_model();
void bind_jfet_temperature(Device&, double temp_k);
const PhysicsModel& ekv_mos_model();
const PhysicsModel& moving_cap_model();
const PhysicsModel& voltage_cap_model();
bool positive_capacitance(double vc1, double vc2);
const PhysicsModel& sat_inductor_model();
const PhysicsModel& thermal_diode_model();
const PhysicsModel& thermal_resistor_model();
const PhysicsModel& thermal_case_model();
const PhysicsModel& level1_mos_model();
const PhysicsModel& shockley_diode_model();

// Lookup by model id.
const PhysicsModel* find_physics_model(const std::string& id);

// Per-device instance binding to a PhysicsModel stored on Device::physics.
struct PhysicsDeviceData {
    const PhysicsModel* model = nullptr;
    // User equations own their generated law. Controls after the first
    // two live here so fixed arity devices keep their small pin array.
    std::shared_ptr<const PhysicsModel> behavior;
    // Own a user-supplied two-terminal constitutive relation. Its ports
    // carry stored charge or flux, never behavioral control inputs.
    std::shared_ptr<const PhysicsModel> constitutive;
    std::vector<int> extra_pins;
    // Current controls bind an input port to a solved branch row.
    // Keep branch indices out of the physical node arrays.
    std::vector<std::pair<int,int>> current_inputs;
    bool reads_time = false;
    bool guarded = false;
    bool reads_temperature = false;
    std::vector<double> params; // Length model->params.size() (last entry filled with temp_k)
    // Optional model-card identity for grouping & Session/Sensitivity inspection.
    std::string model_name;
    // Resolved physical pin indices (external pins + private internal nodes + branch index).
    // Filled after prepare_physics() and branch assignment.
    std::vector<int> resolved_pins;
    // Which parameters are exposed to user-visible sensitivity (name + param index).
    std::vector<std::pair<std::string, int>> exposed_params;
};

// Cached AdjointKernel and HessianKernel lookups per PhysicsModel id (compiled once per model type).
const AdjointKernel& cached_adjoint_kernel(const PhysicsModel& model);
const HessianKernel& cached_hessian_kernel(const PhysicsModel& model);

} // namespace mirch
