#pragma once

#include "device.hpp"
#include "error.hpp"
#include "physics_models.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace mirch {

// The moving-capacitor IR law and programmatic C/L waveforms all represent
// positive, continuous coefficients. Corner solves need their one-sided
// rates independently of the charge stamps used for time integration.
inline bool ramp_cap(const Device& d) {
    return d.kind == Kind::Physics && d.physics && d.physics->model == &moving_cap_model();
}
// Evaluate the same user law as the DAE stamp for projection and
// terminal metering. Its argument is the branch voltage (Q) or current
// (Flux). All slopes use the symbolic derivative of the parsed law.
double constitutive_slope(const Device&, double x);
double constitutive_change(const Device&, double a, double b, double dx);
long double constitutive_work(const Device&, double a, double b);

inline bool flux_coil(const Device& d) {
    return d.kind == Kind::Physics && d.physics && d.physics->constitutive &&
           d.physics->model->num_branches() != 0;
}
inline bool voltage_cap(const Device& d) {
    return d.kind == Kind::Physics && d.physics && (d.physics->model == &voltage_cap_model() ||
           (d.physics->constitutive && !flux_coil(d)));
}
// For slope constraints, evaluate dQ/dV at the actual terminal bias.
inline double differential_cap(const Device& d, double v) {
    if (d.physics->constitutive) return constitutive_slope(d,v);
    const auto& p = d.physics->params;
    double c = p[0] * (1 + v*(p[1] + v*p[2]));
    if (!(c > 0) || !std::isfinite(c))
        throw Error("E_STORAGE", d.name + " has unresolved differential capacitance.");
    return c;
}
inline bool saturating_coil(const Device& d) {
    return d.kind == Kind::Physics && d.physics && d.physics->model == &sat_inductor_model();
}
inline bool nonlinear_coil(const Device& d) {
    return saturating_coil(d) || flux_coil(d);
}
inline bool capacitor_device(const Device& d) {
    return d.kind == Kind::C || ramp_cap(d) || voltage_cap(d);
}
inline bool driven_storage(const Device& d) {
    return (d.kind == Kind::C || d.kind == Kind::L) && d.source.wave != Wave::DC;
}
inline bool moving_storage(const Device& d) {
    return driven_storage(d) || ramp_cap(d);
}
inline double storage(const Device& d, double t) {
    double value;
    if (ramp_cap(d)) {
        const auto& a = d.physics->params;
        value = std::lerp(a[0], a[1], std::clamp((t-a[2])/(a[3]-a[2]), 0., 1.));
    } else value = d.source.at(t,d.value);
    if (!(value > 0) || !std::isfinite(value))
        throw Error("E_RANGE", d.name + " needs a positive finite storage coefficient.");
    return value;
}

// Right derivative. At the arriving end of a step keep the previous
// segment's slope for piecewise-linear motion.
inline double storage_rate(const Device& d, double t) {
    if (ramp_cap(d)) {
        const auto& a = d.physics->params;
        return t < a[2] || t >= a[3] ? 0 : (a[1]-a[0])/(a[3]-a[2]);
    }
    const auto& s = d.source;
    if (s.wave == Wave::Sin) return s.sin_slope(t);
    if (s.wave == Wave::Tone) {
        const auto& a = s.args;
        constexpr double circle = 2*std::numbers::pi;
        return -a[1]*circle*a[2]*std::sin(circle*(a[2]*t + std::remainder(a[3],360.)/360));
    }
    double next = s.next(t);
    return std::isfinite(next) ? (storage(d,next)-storage(d,t))/(next-t) : 0;
}
} // namespace mirch
