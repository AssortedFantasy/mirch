#pragma once

#include "probe.hpp"

namespace mirch {

// Preserve both the device identity (terminal voltage, private contacts)
// and any solved output branch. Power probes always use the full circuit.
inline bool bind_power(Query& q, const Circuit& c, int device, Analysis analysis) {
    if (analysis != Analysis::Op && analysis != Analysis::Tran) return false;
    const auto& d = c.devices.at(device);
    if (d.kind == Kind::T || d.kind == Kind::K || d.kind == Kind::OSDI) return false;
    bool available = bind_current(q,c,device,analysis);
    if (!available && analysis == Analysis::Op)
        available = d.kind == Kind::NPN || d.kind == Kind::PNP ||
            (d.physics && (d.physics->behavior || d.physics->model == &jfet_model() ||
                           d.physics->model == &thermal_resistor_model() ||
                           d.physics->model == &thermal_diode_model()));
    if (!available) return false;
    q.power = true;
    q.device_current = device;
    return true;
}

inline void validate_power(const Query& q) {
    if (q.power && (q.crossing() || q.metric == Metric::Settled))
        throw Error("E_PROBE","Power can turn within one segment. Use a voltage or current as the trigger.");
}

// Reference each port to the same local terminal. The three independent
// drops of a four-terminal device suffice by terminal current conservation.
struct PowerPoint {
    std::array<double,3> v{}, i{};
    int ports = 1;
    long double watts() const;
};

struct PowerCurve {
    PowerPoint left, right;
    double saturation = 0, scale = 0; // Shockley diode on an affine voltage span
    long double at(double u) const;
    long double derivative(double u) const;
    double turn() const;
    long double mean(double a, double b, bool square = false) const;
};

} // namespace mirch
