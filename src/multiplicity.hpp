#pragma once

#include "device.hpp"

#include <cmath>

namespace mirch {

// N copies have identical local voltages. Sum their entire F and Q stamps
// at the common ports AND the internal nodes, preserving total rail currents.
inline bool scale_parallel(Device& d, int n) {
    auto times = [n](double& x) { return std::isfinite(x *= n); };
    switch (d.kind) {
    case Kind::R:
        d.value /= n;
        return std::isnormal(d.value) && std::isfinite(1 / d.value);
    case Kind::C:
    case Kind::G:
        return times(d.value);
    case Kind::D: {
        auto card = d.model.diode();
        if (!times(card.is)) return false;
        d.model.set_diode(card);
        return true;
    }
    case Kind::I: {
        auto& a = d.source.args;
        if ((d.source.wave == Wave::Pulse || d.source.wave == Wave::Sin)
            && !(times(a[0]) && times(a[1]))) return false;
        if (d.source.wave == Wave::PWL)
            for (size_t j = 1; j < a.size(); j += 2)
                if (!times(a[j])) return false;
        return times(d.value) && times(d.source.ac);
    }
    case Kind::NMOS:
    case Kind::PMOS:
        if (d.model.level != 1) return false;
        return times(d.model.kp) && times(d.model.cgs) && times(d.model.cgd);
    default:
        return false;
    }
}

} // namespace mirch
