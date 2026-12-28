#pragma once

#ifdef MIRCH_BSIM4
#include "geometry_bins.hpp"
#include <algorithm>
#endif

namespace mirch::detail {

inline constexpr double compact_step = 1./16384;

#ifdef MIRCH_BSIM4
// Check the closed segment for one field, or the rectangle enclosing both
// stencils when one checked binding changes both dimensions.
inline void check_bin_box(const Device& d, double wlo, double whi, double llo, double lhi) {
    const bool width = wlo != whi, length = llo != lhi;
    auto reject = [&](const string& reason) {
        auto field = width && length ? ".w and " + d.name + ".l" : width ? ".w" : ".l";
        throw Error("E_SENSITIVITY", d.name + field + " stencil " + reason +
                    ". Rebind finite edits or use --no-compact-geometry.");
    };
    const Model& m = d.model;
    if (!m.bsim_family) {
        // Exact references bypass family selection. Respect any stated
        // validity bounds even when the name has no numbered suffix.
        if (m.bsim_params) for (const auto& [key,bound] : *m.bsim_params) {
            if ((key == "wmin" && wlo < bound) || (key == "wmax" && whi > bound) ||
                (key == "lmin" && llo < bound) || (key == "lmax" && lhi > bound))
                reject("violates " + key + " on exact card " + m.name);
        }
        return;
    }

    const auto& family = *m.bsim_family;
    try {
        const auto& active = family.select(d.w,d.l);
        if (active.parameters.lock() != m.bsim_params)
            reject("no longer selects " + m.name);
        auto verify = [&](double w, double l) {
            const auto& bin = family.select(w,l);
            if (&bin != &active)
                reject("crosses a bin boundary from " + m.name + " to " + bin.name);
        };
        verify(wlo,llo);
        verify(whi,lhi);
        if (width && length) {
            verify(wlo,lhi);
            verify(whi,llo);
        }

        // A competing rectangle can hide between samples. Check its
        // corners clipped to the stencil. The ngspice47 acceptance rule
        // only expands a rectangle, so a clipped corner is also a witness
        // when the competition reaches the stencil by tolerance alone.
        for (const auto& bin : family.bins)
            for (double w : {bin.wmin, bin.wmax})
                for (double l : {bin.lmin, bin.lmax})
                    if ((wlo < w && w < whi) || (llo < l && l < lhi))
                        verify(std::clamp(w,wlo,whi),std::clamp(l,llo,lhi));
    } catch (const Error& e) {
        if (e.code != "E_BIN") throw;
        reject("leaves the valid region of " + m.name + ". " + e.what());
    }
}

inline void check_bin(const Device& d, bool width, bool length) {
    const double dw = width ? compact_step : 0, dl = length ? compact_step : 0;
    check_bin_box(d,d.w*(1-dw),d.w*(1+dw),d.l*(1-dl),d.l*(1+dl));
}
#endif

} // namespace mirch::detail
