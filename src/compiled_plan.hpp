#pragma once

#include "mirch.hpp"
#include "physics_ir.hpp"
#include "physics_models.hpp"
#include "physics_simd.hpp"

#include <memory>
#include <string>
#include <vector>

namespace mirch {

bool use_compiled_plan(const Circuit&);

// Immutable CSC sparsity structure and pre-summed constant Jacobian bases shared
// directly between CompiledPlan (device scatter) and Linear (sparse/dense LU).
struct CscPattern {
    int n = 0;
    std::vector<int> col;            // size n+1
    std::vector<int> row;            // size nnz
    struct Fixed { int row, col, slot; };
    std::vector<Fixed> constraints;
    struct Product { int col, slot; };
    std::vector<Product> products;
    std::vector<int> starts;         // size n+1
    struct Target { int slot, col; };
    std::vector<Target> dynamic;     // slots touched by any dynamic dF or dQ
    std::vector<Target> scaled;      // slots with fixed dQ only (refresh on alpha change)

    std::vector<double> fixed_f;     // pre-summed constant dF/dx per CSC slot
    std::vector<double> fixed_q;     // pre-summed constant dQ/dx per CSC slot
    std::vector<double> fixed_f_abs; // sum |constant dF/dx| per CSC slot
    std::vector<double> fixed_q_abs; // sum |constant dQ/dx| per CSC slot

    std::vector<int> dyn_f_slots;    // slots reset to fixed_f before dynamic scatter
    std::vector<int> dyn_q_slots;    // slots reset to fixed_q before dynamic scatter
    std::vector<uint8_t> slot_high_mult; // 1 if slot gets >=3 contributions (compensated add)
    bool has_high_mult = false;

    int find_slot(int r, int c) const;
};

struct CompilerStats {
    size_t ir_devices = 0;
    size_t kernel_groups = 0;
    size_t folded_dc_rails = 0;
    size_t total_primal_nodes = 0;
    size_t total_specialized_nodes = 0;
    size_t total_bias_ops = 0;
    size_t total_hoisted_constants = 0;
    size_t csc_nnz = 0;
    size_t csc_dynamic_slots = 0;
    double compile_seconds = 0.0;
    SimdBackend backend = SimdBackend::Scalar;
};

struct CompiledPlanOptions {
    SimdBackend backend = SimdBackend::Auto;
    bool fold_dc_rails = false;
    bool compile_builtin_nonlinear = false; // Compile Level-1 MOS and Shockley D through Physics IR
};

// Circuit-Coupled Physics Compiler + Direct-to-CSC Assembler for one frozen Circuit.
class CompiledPlan {
    struct Impl;
    std::unique_ptr<Impl> impl_;

public:
    explicit CompiledPlan(const Circuit& c, CompiledPlanOptions opt = {});
    ~CompiledPlan();
    CompiledPlan(CompiledPlan&&) noexcept;
    CompiledPlan& operator=(CompiledPlan&&) noexcept;

    bool has_nonlinear() const;
    bool has_nonlinear_charge() const;
    bool has_time_varying_charge() const;
    bool has_opaque_devices() const;
    bool uses_folded_rails() const;

    // Collect all explicit time breakpoints from time-varying Physics IR devices.
    void breakpoints(std::vector<double>& out) const;

    // Evaluate Newton step-limiting damping factor across all Physics IR devices.
    double damping(const Vec& x, const Vec& dx) const;

    // Direct-to-CSC evaluation: executes SoA AVX-512/AVX2/Scalar kernels and scatters
    // directly into sys.csc->df_val and sys.csc->dq_val (zero triplet buffers!).
    // source_time evaluates independent V/I sources; physics_time evaluates time-varying IR devices.
    void evaluate_direct(const Vec& x, double source_time, double physics_time,
                         System& sys, Vec* currents = nullptr, bool include_dq = true);

    // Exact analytic time derivative dQ/dt(x, time) from compiled Physics IR (right-continuous).
    void evaluate_dq_dt(const Vec& x, double time, Vec& dq_dt_out);

    // Exact transpose-vector product (dF/dx)^T * u_f + (dQ/dx)^T * u_q via Physics IR VJP.
    void evaluate_vjp_x(const Vec& x, double time, const Vec& u_f, const Vec& u_q, Vec& out) const;

    // Fast Stage-3 temperature re-hoisting (no IR rebuild or differentiation!).
    void update_temperature(double temp_c);

    // Fast Stage-2+3 instance parameter re-hoisting for one device index.
    bool update_instance_params(size_t device_index, const std::vector<double>& params);

    // Diagnostics & compilation statistics.
    CompilerStats stats() const;
};

// Stamp a single PhysicsDeviceData device into DeviceOutput (used by legacy stamp() / AC / checks).
void stamp_physics_device(const Device& d, double temp_c, const Vec& x, double time,
                          DeviceOutput& s, Vec* currents, const double* voltage_drop = nullptr);

// Compute exact analytic dQ/dt for one PhysicsDeviceData at (x, time).
void physics_device_dq_dt(const Device& d, double temp_c, const Vec& x, double time, Vec& dq_dt);

// Check structural properties of a single PhysicsDeviceData (cached by model id).
struct PhysicsModelProps {
    bool is_linear = true;
    bool has_charge = false;
    bool has_nonlinear_charge = false;
    bool has_time_varying_charge = false;
    bool has_static_gate_path = false;
    std::vector<std::pair<int, int>> df_sparsity;
    std::vector<std::pair<int, int>> dq_sparsity;
};
const PhysicsModelProps& physics_model_props(const PhysicsModel& model);

// Resolve pin array for a PhysicsDeviceData (external + internal nodes + branch).
void resolve_physics_pins(const Device& d, std::vector<int>& pins_out);

// Build PhysicsDeviceData for Level-1 MOS or Shockley Diode so built-ins share the exact same IR.
PhysicsDeviceData make_level1_mos_data(const Device& d, double temp_c);
PhysicsDeviceData make_shockley_diode_data(const Device& d, double temp_c);

} // namespace mirch
