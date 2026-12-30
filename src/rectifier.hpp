#pragma once

#include "circuit.hpp"
#include "junction_diode.hpp"
#include "magnetics.hpp"
#include "sine.hpp"

namespace mirch {

// A sinusoidally driven transformer can ring at a leakage-L / junction-C
// frequency far above its excitation. Restrict converter controls to
// passive filters started at DC, with resistive junction contacts.
inline bool sine_rectifier(const Circuit& c) {
    if (c.prebias || c.opt.given || c.opt.rtol>1e-4) return false;
    bool drive=false, coupled=false, storage=false, load=false, diode=false;
    for (const auto& d : c.devices) {
        if (junction_diode(d)) {
            if (junction_storage(d)) {
                if (!junction_resistance(d,c.opt.temp_c+273.15)) return false;
                diode=true;
            }
            continue;
        }
        if (d.physics) return false;
        switch (d.kind) {
        case Kind::K: coupled=true; break;
        case Kind::C: storage |= d.value>0; break;
        case Kind::R:
            if (d.value<=0) return false;
            load=true;
            break;
        case Kind::L: case Kind::D: case Kind::I: break;
        case Kind::V:
            if (d.source.wave==Wave::DC) continue;
            if (d.source.wave!=Wave::Sin || sine::delay(d.source.args)) return false;
            drive |= d.source.args[1]!=0;
            continue;
        default: return false;
        }
        if (d.source.wave!=Wave::DC) return false;
    }
    return drive && coupled && storage && load && diode && validate_couplings(c);
}

// A DC supply and an independent current kick can start a free
// nonlinear tank. Use the charge method for the long ringing tail,
// retaining its regenerative error check and winding order guard.
inline bool current_driven_tank(const Circuit& c) {
    if (c.prebias || c.opt.given || c.opt.rtol>1e-4) return false;
    bool drive=false, tank=false, storage=false, channel=false, junction=false;
    for (const auto& d : c.devices) {
        if (junction_diode(d)) {
            if (junction_storage(d)) {
                if (!(junction_resistance(d,c.opt.temp_c+273.15)>0)) return false;
                junction=true;
            }
            continue;
        }
        if (d.physics) return false;
        switch (d.kind) {
        case Kind::V: if (d.source.wave!=Wave::DC) return false; break;
        case Kind::I:
            if (d.source.wave==Wave::PWL) drive=true;
            else if (d.source.wave!=Wave::DC) return false;
            break;
        case Kind::NMOS: case Kind::PMOS:
            if (d.model.level!=1) return false;
            channel=true;
            break;
        case Kind::L: tank=true; break;
        case Kind::C: storage |= d.value>0; break;
        case Kind::R: if (!(d.value>0)) return false; break;
        case Kind::K: case Kind::D: break;
        default: return false;
        }
    }
    return drive && tank && storage && channel && junction && validate_couplings(c);
}

} // namespace mirch
