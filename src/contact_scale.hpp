#pragma once
#include "circuit.hpp"

#include <algorithm>
#include <cmath>

namespace mirch {

// In CMG 107 each contact adds an exact copy of V(pin) - V(internal)
// to preserve its low bits in KCL. The two operand voltages already
// undergo independent interpolation tests. Scale a third test on the
// difference by the larger operand, retaining the test on its own
// magnitude when larger. A small DC drop alone does not imply that
// the two voltages need picovolt interpolation at a slope change.
// This is for local error only. Never change a Newton or KCL test.
class ContactScale {
#ifdef MIRCH_OSDI
    vector<int> pin;
#endif
public:
    explicit ContactScale([[maybe_unused]] const Circuit& c) {
#ifdef MIRCH_OSDI
        for (const auto& d : c.devices) if (d.model.level == 107 && d.osdi_count == 4) {
            // Module::check_mos verifies the order di, si, ddrop, sdrop.
            if (pin.empty()) pin.resize(c.size(), -2);
            pin[d.osdi_start+2] = d.pin[0];
            pin[d.osdi_start+3] = d.pin[2];
        }
#endif
    }

    double magnitude([[maybe_unused]] int i, [[maybe_unused]] const Vec& start,
                     [[maybe_unused]] const Vec& end, double value) const {
#ifdef MIRCH_OSDI
        if (!pin.empty() && pin[i] >= -1)
            return std::max({value, std::abs(get(start,pin[i])), std::abs(get(end,pin[i])),
                             std::abs(start[i-2]), std::abs(end[i-2])});
#endif
        return value;
    }
};

} // namespace mirch
