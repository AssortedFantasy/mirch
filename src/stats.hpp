#pragma once

#include "types.hpp"

namespace mirch {

struct Stats {
    string method, dispatch;
    long long steps = 0, rejected = 0, newton = 0, solves = 0, factors = 0;
    long long factor_columns = 0;
    double worst_backward_error = 0;
    long long underflow_rows = 0, hb_samples = 0;
    string hb_order_probe; // nonlinear HB phasor comparison, or reason unavailable
    long long active_states = 0, device_evals = 0;
    long long logic_reused = 0, logic_computed = 0, logic_pruned = 0;
    long long feed_reused = 0, feed_computed = 0;
    double feed_step = 0;
    int feed_ramps = 0;
    long long dc_shunts = 0; // attempted temporary, positive conductance stages
    vector<int> dc_floating; // undetermined stack voltages in a measured operating point
    vector<int> ac_references; // one local voltage origin per floating AC component
    int bdf_order_limit = 0, bdf_peak_order = 0, bdf_order_drops = 0;
    long long trap_restarts = 0;
    double bdf_scaled_residual = 0;
    Vec clamp_currents; // signed A from each prebiased node to ground at t=0
    vector<std::pair<string,double>> neutral_stack; // free node, V for zero initial net charge
    double dc_stack_update = 0; // largest accepted MOS stack correction (V) above normal limits
    long long dc_supply_steps = 0, dc_relaxations = 0; // attempted fallback stages
};

} // namespace mirch
