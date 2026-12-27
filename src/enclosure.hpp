#pragma once

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <numeric>

namespace mirch::enclosure {
inline bool supported() {
#ifdef __FAST_MATH__
    return false;
#endif
    return std::numeric_limits<long double>::is_iec559 &&
           std::numeric_limits<long double>::max_exponent >= 4096 &&
           std::fegetround() == FE_TONEAREST && std::nextafter(0.L,1.L) != 0;
}

// Enclose arithmetic on the parsed binary64 component values. Round one
// adjacent long-double step outward after each operation.
using Real = long double;
inline Real up(Real x) { return std::nextafter(x, std::numeric_limits<Real>::infinity()); }
inline Real down(Real x) { return std::nextafter(x, -std::numeric_limits<Real>::infinity()); }
struct Band {
    Real lo, hi;
    Band(Real x = 0) : lo(x), hi(x) {}
    Band(Real l, Real h) : lo(l), hi(h) {}
    Real mid() const { return std::midpoint(lo, hi); }
    Real mag() const { return std::max(std::abs(lo), std::abs(hi)); }
    Real floor() const { return std::max({lo, -hi, Real(0)}); }
    Band widen(Real e) const {
        return e == 0 ? *this : Band(down(lo-e), up(hi+e));
    }
};
inline Band operator+(Band a, Band b) {
    if (a.lo == 0 && a.hi == 0) return b;
    if (b.lo == 0 && b.hi == 0) return a;
    return {down(a.lo+b.lo), up(a.hi+b.hi)};
}
inline Band operator-(Band a, Band b) {
    if (a.lo == a.hi && a.lo == b.lo && b.lo == b.hi) return 0;
    return a + Band(-b.hi, -b.lo);
}
inline Band operator*(Band a, Band b) {
    if (a.mag() == 0 || b.mag() == 0) return 0;
    auto [l,h] = std::minmax({a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi});
    return {down(l), up(h)};
}
inline Band operator/(Band a, Real positive) {
    if (a.mag() == 0) return 0;
    return {down(a.lo/positive), up(a.hi/positive)};
}
} // namespace mirch::enclosure
