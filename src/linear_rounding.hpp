#pragma once

#include "wide_float.hpp"

namespace mirch::detail {

// A correct solution rounded to binary64 can miss the componentwise
// tolerance at the bottom of the subnormal range. Bound the excess by
// half a quantum per affected unknown, only for an entirely tiny row.
// On a narrow exponent range, keep the scaled row's units throughout.
template<class Terms>
bool subnormal_rounding(long double excess, long double scale, int shift, Terms terms) {
    if (scale > 1e-300L) return false;
    long double allowance = 0;
    terms([&](long double a, double x) {
        if (std::abs(x) >= std::numeric_limits<double>::min()) return;
        if constexpr (narrow_exponent)
            allowance += std::scalbn(std::abs(double(a)),shift-1075);
        else
            allowance += 0.5L * std::numeric_limits<double>::denorm_min() * std::abs(a);
    });
    return excess <= allowance;
}

} // namespace mirch::detail
