#pragma once

#include "circuit.hpp"
#include "error.hpp"

#include <algorithm>
#include <cmath>

namespace mirch {

// Both .dc cards and stream requests use closed grids in SI units.
inline void finish_dc_axis(DCAxis& grid) {
    if (!grid.step || (grid.stop != grid.start && (grid.stop > grid.start) != (grid.step > 0)))
        throw Error("E_RANGE", ".dc requires a nonzero step toward the stop value");
    // A closed grid makes a missing endpoint explicit. Allow for
    // roundoff in all three literals, including offset cancellation.
    auto span = (long double)grid.stop - grid.start;
    auto n = std::round(span/grid.step);
    if (!(n >= 0 && n < 100000))
        throw Error("E_RANGE", ".dc supports at most 100000 points");
    auto scale = std::max({std::abs(span),std::abs((long double)grid.start),
                           std::abs((long double)grid.stop)});
    auto tolerance = std::min(8*std::numeric_limits<double>::epsilon()*scale,
                              1e-6L*std::abs(grid.step));
    if (std::abs(n*grid.step - span) > tolerance || (!n && span))
        throw Error("E_RANGE", ".dc step must divide the interval into a whole number of steps");
    grid.count = int(n)+1;
    double last = grid.start;
    for (int i=1; i<grid.count; ++i) {
        double next = grid.at(i);
        if (!std::isfinite(next) || (grid.step > 0 ? next <= last : next >= last))
            throw Error("E_RANGE", ".dc points must be distinct and finite. Increase the step.");
        last = next;
    }
}

inline void check_dc_size(const DCSweep& grid) {
    if (grid.outer.count > 100000 / grid.inner.count)
        throw Error("E_RANGE", ".dc supports at most 100000 points across both axes");
}

inline void check_dc_source(const Device& d) {
    if ((d.kind != Kind::V && d.kind != Kind::I) || d.source.wave != Wave::DC)
        throw Error("E_ANALYSIS", d.origin + " .dc requires a constant independent voltage or current source");
}

} // namespace mirch
