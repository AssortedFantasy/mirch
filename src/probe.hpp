#pragma once

#include "vswitch.hpp"
#include "circuit.hpp"
#include "storage.hpp"
#include <algorithm>

namespace mirch {

inline bool mos_drain(const Device& d) {
    return d.kind == Kind::NMOS || d.kind == Kind::PMOS;
}

// A solved branch has an index in x. An algebraic current needs the
// instance itself, including edits applied after probe binding in a stream.
inline bool bind_current(Query& q, const Circuit& c, int device, Analysis analysis) {
    const auto& d = c.devices.at(device);
    q.current = true;
    q.index = d.branch;
    if (q.index >= 0) return true;
    if (mos_drain(d) && (analysis == Analysis::Op || analysis == Analysis::AC || analysis == Analysis::Tran)) {
        q.device_current = device;
        return true;
    }
    if (analysis == Analysis::AC) {
        if (d.kind != Kind::R && d.kind != Kind::G && !voltage_cap(d) && !continuous_switch(d) &&
            !(d.kind == Kind::C && d.source.wave == Wave::DC)) return false;
        q.device_current = device;
        return true;
    }
    if (analysis != Analysis::Op && analysis != Analysis::Tran) return false;
    if (d.kind != Kind::R && d.kind != Kind::I && d.kind != Kind::G &&
        d.kind != Kind::F && d.kind != Kind::D && d.kind != Kind::Switch &&
        !voltage_cap(d) && !continuous_switch(d) && !(d.kind == Kind::C && d.source.wave == Wave::DC))
        return false;
    q.device_current = device;
    return true;
}

inline bool has_device_current(const Circuit& c) {
    return std::any_of(c.queries.begin(), c.queries.end(),
                       [](const Query& q) { return q.device_current >= 0; });
}

// Evaluate at an accepted state. Between samples the meter also needs
// terminal voltages for diode conduction and capacitor charge.
double read_probe(const Circuit&, const Query&, const Vec&, double t,
                  const struct DCNodes* wide = nullptr,
                  const class CapacitorCurrents* capacitors = nullptr);

} // namespace mirch
