#pragma once
#include "types.hpp"
#include <cfloat>
#include <string_view>

namespace mirch::mi {

// Integer powers of independent electrical, geometric and thermal base units.
// Only checked expressions may become untyped SI doubles at the solver edge.
struct Dimension {
    int volts = 0, amps = 0, seconds = 0, metres = 0, kelvins = 0;
    bool operator==(const Dimension&) const = default;
};
inline constexpr Dimension scalar_dim{}, voltage_dim{1}, current_dim{0,1},
    time_dim{0,0,1}, length_dim{0,0,0,1}, temperature_dim{0,0,0,0,1},
    frequency_dim{0,0,-1},
    resistance_dim{1,-1}, conductance_dim{-1,1}, capacitance_dim{-1,1,1},
    inductance_dim{1,-1,1}, power_dim{1,1}, energy_dim{1,1,1},
    charge_dim{0,1,1}, flux_dim{1,0,1}, area_dim{0,0,0,2}, kp_dim{-2,1};
struct Quantity {
    double value = 0;
    Dimension dim{};
    // Keep guard digits for later arithmetic. For example 1kOhm * 1nF
    // should reach the same closed endpoint as 1us. value remains the SI
    // double consumed by the solver and by command-line quantity clients.
    long double wide = value;
#if LDBL_MANT_DIG == DBL_MANT_DIG
    double tail = 0;
#endif
};

Quantity parse_quantity(std::string_view literal);
string unit_name(Dimension dim);
double require(const Quantity&, Dimension expected, std::string_view label);
} // namespace mirch::mi
