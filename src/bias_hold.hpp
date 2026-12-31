#pragma once

#include "bipolar.hpp"
#include "circuit.hpp"
#include "junction_diode.hpp"
#include "stats.hpp"
#include "system.hpp"

#include <algorithm>
#include <cmath>

namespace mirch {

// The instantaneous current projection assumes a compact MOS / fixed RC network.
// A fully prescribed sweep can also include bipolar terminal charge.
// A hold only needs time-independent elements between drive changes.
// Their stored charge and flux stay constant at fixed DC bias.
enum class CompactUse { Projection, Terminals, Hold };
inline bool compact_drives(const Circuit& c, CompactUse use = CompactUse::Projection) {
    bool compact = false, level1 = false, controller = false, dc_only = true;
    for (const auto& d : c.devices) {
        if (d.physics) {
            if (use != CompactUse::Hold || d.source.wave != Wave::DC) return false;
            const auto& law = *d.physics;
            if (junction_diode(d) || law.model == &jfet_model() || law.constitutive ||
                law.model == &voltage_cap_model() || law.model == &sat_inductor_model()) continue;
            // A stateless voltage readout cannot initiate motion. Keep
            // clocked, guarded and integrating controls on normal steps.
            if (law.behavior && !law.reads_time && !law.guarded && law.current_inputs.empty()
                && !law.model->num_internal_nodes()) {
                controller |= d.branch >= 0;
                continue;
            }
            return false;
        }
        switch (d.kind) {
        case Kind::V: case Kind::I:
            if (d.source.wave == Wave::DC) continue;
            dc_only = false;
            // Only the instantaneous current projection knows the
            // arriving SIN slope. A hold still requires affine pieces.
            if (use == CompactUse::Projection && d.source.wave == Wave::Sin) continue;
            if (d.source.wave != Wave::PWL && d.source.wave != Wave::Pulse) return false;
            continue;
        case Kind::R: case Kind::C: break;
        case Kind::E: case Kind::G: case Kind::F: case Kind::H:
        case Kind::L: case Kind::K:
        case Kind::D:
            if (use != CompactUse::Hold) return false;
            break;
        case Kind::NPN: case Kind::PNP:
            if (use == CompactUse::Projection) return false;
            compact |= use == CompactUse::Terminals && d.model.bipolar && d.model.bipolar->stores_charge();
            break;
        case Kind::NMOS: case Kind::PMOS:
            // Only the built-in MOS and time-independent compact adapters.
            if (d.model.level == -1) return false;
            level1 |= d.model.level == 1;
            compact |= d.model.level == 54 || d.model.cmg() || d.model.psp();
            break;
        default: return false;
        }
        if (d.source.wave != Wave::DC) return false;
    }
    // A stateless MOS1 controller can have an unstable DC root.
    // Admit only DC excitation here. Let any imposed perturbation,
    // even a delayed one, run through the usual transient checks.
    return compact || (dc_only && level1 && controller);
}

// An unperturbed DC solution is also a constant solution of F + dQ/dt = 0,
// even at an unstable operating point. A Newton correction of the rounded
// DC bias can seed regeneration. Certify from DC one segment at a time up to
// the first drive change. Never infer equilibrium from small motion.
inline bool bias_hold(const Circuit& c, const Stats& stats, const System& sys,
                      const Vec& currents, double* scaled = nullptr, double t = 0) {
    if (c.opt.given || c.prebias || !stats.dc_floating.empty()) return false;
    // A zero instantaneous derivative of a sine is insufficient.
    if (!compact_drives(c, CompactUse::Hold)) return false;
    for (const auto& d : c.devices)
        if (d.source.wave!=Wave::DC && d.source.right_slope(t)!=0) return false;
    // Recheck the transient stamp of the rounded DC state without any
    // dQ/h roundoff allowance. Both the primary and endpoint budgets hold.
    double worst = 0;
    for (int i=0; i<c.size(); ++i) {
        double floor = c.opt.atol * (i<c.nodes ? 1e-3 : 1);
        double limit = .01*(floor + c.opt.rtol*std::abs(sys.f[i]));
        if (i<c.nodes) limit = std::min(limit,.5*(floor + c.opt.rtol*currents[i]));
        double ratio = std::abs(sys.f[i])/limit;
        if (!(ratio<=1) || !std::isfinite(limit)) return false;
        worst = std::max(worst,ratio);
    }
    if (scaled) *scaled = worst;
    return true;
}

} // namespace mirch
