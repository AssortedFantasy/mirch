#pragma once

#include "circuit.hpp"
#include <array>

namespace mirch::sdirk {

constexpr double gamma = 1.0 - 0.7071067811865475244;
constexpr double ratio = (1 - gamma) / gamma;
// For smooth ODEs the stage defect is (gamma^2-gamma/2)*h^2*x''.
// Scale to the leading midpoint error of straight-line output.
constexpr double factor = 8 * (gamma/2 - gamma*gamma);

inline double tolerance(const Circuit& c, int i, double magnitude) {
    return (i < c.nodes ? c.opt.atol : c.opt.atol * 1e-3) + c.opt.rtol * magnitude;
}

bool nonlinear_storage(const Device&);

// One frozen circuit. A trial can update scratch space, but only commit
// changes the motion and curvature history used by later steps.
class Feedback {
    const Circuit& c;
    struct Control {
        int p, n;
        bool transistor, nonlinear_storage;
        int compact_gate = -1;
        std::pair<int,int> companion{-1,-1};
        double companion_motion = 0;
        double swing = 0, mean_h = 0;
        double prior_defect = 0, prior_rate = 0;
        bool winding = false, integral = false;
        auto operator<=>(const Control&) const = default;
    };

    vector<std::pair<int,int>> drivers; // driven terminal, independent branch
    Vec drive;
    vector<const Device*> coupled;
    Vec coupled_bias;
    vector<const Query*> sampled_charge;
    vector<Control> probes;
    vector<bool> derived;
    vector<std::array<int,4>> compact_pins;
    Vec port_motion, port_bias;
    double prior_h = 0;
    int limiting_p = -1, limiting_n = -1;
    double limiting_error = 0;

    void locate_controls(bool integrals);

public:
    Feedback(const Circuit&, bool linear_charge, bool sample_integrals, bool integrals = false);
    const vector<bool>& integral_outputs() const { return derived; }
    bool active() const { return !probes.empty(); }
    // G/E control terminals and F/H sensor branches for the static KCL projection.
    vector<bool> controllers() const;

    struct Trial {
        double t, end;
        const Vec& x;
        const Vec& first; // increment at gamma
        const Vec& last;  // endpoint increment
        const Vec& forcing;
        bool nonlinear;
    };
    double check(const Trial&, double error);
    // A later test can outrank this control in the same trial.
    const Device* limiting_vcvs(double error) const;
    // A projected knot changes the local slope. Recent excursions
    // remain meaningful, extrapolating curvature across it does not.
    void restart() { prior_h = 0; }
    void commit(const Vec& first, const Vec& last, double h, bool at_corner);
};

} // namespace mirch::sdirk
