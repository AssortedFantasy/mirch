#pragma once

#include "circuit.hpp"
#include "storage.hpp"

#include <algorithm>
#include <cmath>

namespace mirch {

// A parallel contact or a contact ending on an algebraic node need not
// have an MNA current coordinate. At 1 V the next binary64 value across
// 1 mOhm is 222 fA away. Keep the same two words for Ohm's law as for
// the charge increments, including at the DC / transient handoff.
struct RcContact {
    int p, n;
    double g;

    static bool network(const Circuit& c) {
        return std::ranges::all_of(c.devices, [](const Device& d) {
            return d.kind==Kind::R || d.kind==Kind::V || d.kind==Kind::I ||
                   (d.kind==Kind::C && !driven_storage(d));
        });
    }

    static bool eligible(const Device& d) {
        return d.kind==Kind::R && d.branch<0 && d.pin[0]>=0 && d.pin[1]>=0 && d.pin[0]!=d.pin[1];
    }

    explicit RcContact(const Device& d) : p(d.pin[0]), n(d.pin[1]), g(1/d.value) {}

    double correct(const Vec& tail, Vec& flow) const {
        double correction = g*(tail[p]-tail[n]);
        flow[p] += correction;
        flow[n] -= correction;
        return correction;
    }

    void refine(const Vec& x, const Vec& tail, Vec& flow, Vec& scale) const {
        double correction = correct(tail,flow);
        double current = g*(x[p]-x[n]);
        double change = std::abs(current+correction)-std::abs(current);
        scale[p] += change;
        scale[n] += change;
    }
};

} // namespace mirch
