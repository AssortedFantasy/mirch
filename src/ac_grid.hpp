#pragma once

#include "types.hpp"
#include "error.hpp"
#include <cmath>

namespace mirch {
inline Vec ac_grid(double lo, double hi, double points, bool log, const string& code) {
    if (!(std::isfinite(hi) && lo > 0 && hi > lo && points >= 2 && points <= 1000000 && std::trunc(points)==points))
        throw Error(code, "Expected 0 < low < high and 2 to 1000000 points");
    Vec hz(static_cast<size_t>(points));
    hz.front() = lo;
    hz.back() = hi;
    for (size_t i=1;i+1<hz.size();++i)
        hz[i] = log ? std::exp(std::lerp(std::log(lo),std::log(hi),i/(points-1)))
                    : std::lerp(lo,hi,i/(points-1));
    return hz;
}

} // namespace mirch
