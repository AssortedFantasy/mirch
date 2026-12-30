#pragma once

#include "bipolar.hpp"
#include "circuit.hpp"
#include "sine.hpp"

namespace mirch {

// All storage is in intrinsic bipolar junctions. Prescribed slopes are
// smooth after startup, including through ideal DC offsets and ammeters.
inline bool sinusoidal_bipolar(const Circuit& c) {
    if (c.prebias || c.opt.given) return false;
    bool charged = false, sine = false;
    for (const auto& d : c.devices) {
        switch (d.kind) {
        case Kind::NPN: case Kind::PNP:
            if (d.model.bipolar->cjs) return false;
            charged |= d.model.bipolar->stores_charge();
            break;
        case Kind::R: break;
        case Kind::V: case Kind::I:
            if (d.source.wave == Wave::DC) break;
            if (d.source.wave != Wave::Sin || sine::delay(d.source.args)) return false;
            sine = true;
            break;
        default: return false;
        }
    }
    return charged && sine;
}

} // namespace mirch
