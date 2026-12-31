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

// The work of a DC voltage source is its physical voltage times
// transferred charge, even for a floating or translated supply.
inline bool dc_source_power(const Circuit& c, const Query& q) {
    if (!q.power || q.index < 0) return false;
    const auto& d = c.devices[q.device_current];
    return d.kind == Kind::V && d.source.wave == Wave::DC;
}

inline double dc_source_voltage(const Circuit& c, const Query& q) {
    return c.devices[q.device_current].value + c.power_offset(q.device_current);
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
    bool ohmic = false;
    double turn() const;
    double extremum(double u) const;
    double contact(double level, double a, double b, bool rising) const;
    long double mean(double a, double b, bool square = false) const;
};

} // namespace mirch
