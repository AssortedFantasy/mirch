#pragma once
#include "vswitch.hpp"
#include "circuit.hpp"
#include "diode.hpp"
#include "physics_models.hpp"
#include <cmath>

namespace mirch {

// Both frontends reach this point after selecting model cards, before
// building temperature-dependent devices and expanding internal nodes.
inline void validate_temperature(const Circuit& c, const Options& opt, const string& label) {
    const double celsius = opt.temp_c;
    if (!std::isfinite(celsius) || celsius <= -273.15)
        throw Error("E_RANGE", label + " must be finite and exceed absolute zero");
    if (celsius == 27) return;
    bool thermal = false;
    for (const Device& d : c.devices) {
        const bool mos = d.kind == Kind::NMOS || d.kind == Kind::PMOS;
        if (mos && d.model.level == 1)
            throw Error("E_MODEL", label + " " + d.origin + " " + d.name + " supports only 27 C");
        bool ntc = d.physics && d.physics->model == &thermal_resistor_model() &&
                   d.physics->params.at(d.physics->model->find_param("beta")) > 0;
        // A fixed resistance can still be a thermal noise source.
        // Bind ambient consistently for bias, time-domain and periodic
        // runs. The noise request need not be known when binding.
        if (d.kind == Kind::R && !d.model.noiseless && !d.model.basic().passive.fixed_temp)
            thermal = true;
        if ((d.kind == Kind::R || d.kind == Kind::C) && d.model.basic_card) {
            const auto& p = d.model.basic().passive;
            thermal |= p.polynomial || p.exponential || (d.kind == Kind::R && p.dtemp);
        }
        thermal |= d.kind == Kind::OSDI || d.kind == Kind::D || d.kind == Kind::NPN || d.kind == Kind::PNP ||
                   (d.kind == Kind::Physics && ((d.model.physics_model && !continuous_switch(d)) || ntc ||
                    (d.physics && d.physics->reads_temperature))) ||
                   (mos && (d.model.level == 2 || d.model.level == 54 || d.model.uses_osdi()));
    }
    if (!thermal) throw Error("E_MODEL", label + " requires a temperature-dependent device");
}

} // namespace mirch
