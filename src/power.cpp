#include "power.hpp"
#include <bit>
#include <cmath>
#include <cstdint>
#include <numeric>

namespace mirch {

long double PowerPoint::watts() const {
    long double total = 0;
    for (int j=0; j<ports; ++j) total += static_cast<long double>(v[j])*i[j];
    return total;
}

long double PowerCurve::at(double u) const {
    auto blend = [u](long double a, long double b) { return std::lerp(a,b,static_cast<long double>(u)); };
    if (saturation) {
        const long double v = blend(left.v[0],right.v[0]);
        return v*saturation*std::expm1(v/scale);
    }
    long double total = 0;
    for (int j=0; j<right.ports; ++j) {
        total += blend(left.v[j],right.v[j])*blend(left.i[j],right.i[j]);
    }
    return total;
}

long double PowerCurve::derivative(double u) const {
    if (saturation) {
        const long double v = std::lerp(left.v[0],right.v[0],u), z = v/scale;
        return saturation*(std::expm1(z) + z*std::exp(z))*(static_cast<long double>(right.v[0])-left.v[0]);
    }
    long double total = 0;
    for (int j=0; j<right.ports; ++j) {
        const long double dv = static_cast<long double>(right.v[j])-left.v[j];
        const long double di = static_cast<long double>(right.i[j])-left.i[j];
        total += dv*std::lerp(left.i[j],right.i[j],u) + di*std::lerp(left.v[j],right.v[j],u);
    }
    return total;
}

double PowerCurve::extremum(double u) const {
    // Both Ohm and Shockley dissipate zero power exactly at zero bias,
    // even if the normalized time of that zero does not round exactly.
    return saturation || ohmic ? 0 : double(at(u));
}

// The caller supplies a monotone portion of a single accepted interval.
// Search representable fractions to bound work even next to zero. This
// handles both VI quadratics and reverse/forward diode power without
// quadratic cancellation or a Newton step across the turning point.
double PowerCurve::contact(double level, double a, double b, bool rising) const {
    auto lo = std::bit_cast<std::uint64_t>(std::max(0.,a));
    auto hi = std::bit_cast<std::uint64_t>(b);
    while (hi-lo > 1) {
        auto mid = std::midpoint(lo,hi);
        auto y = at(std::bit_cast<double>(mid));
        if (rising ? y >= level : y <= level) hi = mid;
        else lo = mid;
    }
    // Use the closer endpoint rather than biasing arrivals late. An
    // exact closed-window contact can be separated by a single tick.
    const auto x = std::bit_cast<double>(lo), y = std::bit_cast<double>(hi);
    return std::abs(at(x)-level) < std::abs(at(y)-level) ? x : y;
}

double PowerCurve::turn() const {
    // VI is quadratic between affine endpoints. A Shockley junction has
    // its only stationary power at zero bias, including in reverse bias.
    const long double a = saturation ? left.v[0] : derivative(0);
    const long double b = saturation ? right.v[0] : derivative(1);
    return a == b ? infinity : a/(a-b);
}

long double PowerCurve::mean(double a, double b, bool square) const {
    const double mid = std::midpoint(a,b), half = (b-a)/2;
    auto f = [&](double u) {
        const long double p = at(u);
        return square ? p*p : p;
    };
    if (!saturation) {
        // Three-point Gauss is exact through degree five, including VI
        // and (VI)^2. Endpoint power interpolation misses a polarity reversal.
        const double h = std::sqrt(.6)*half;
        return (5*(f(mid-h)+f(mid+h))+8*f(mid))/18;
    }
    const long double va = std::lerp(left.v[0],right.v[0],a);
    const long double vb = std::lerp(left.v[0],right.v[0],b);
    const long double high = std::max(va,vb), span = std::abs(va-vb);
    if (span < .25L*scale) {
        // Tiny symmetric voltages nearly cancel the exponential moments.
        // Integrate the stable expm1 form over this short normalized span.
        constexpr double x[] = {.1834346424956498,.5255324099163290,.7966664774136267,.9602898564975363};
        constexpr double w[] = {.3626837833783620,.3137066458778873,.2223810344533745,.1012285362903763};
        long double sum = 0;
        for (int k=0; k<4; ++k) sum += w[k]*(f(mid-half*x[k])+f(mid+half*x[k]));
        return sum/2;
    }
    // E[V^k exp(n V/Vt)] by integration by parts from the high endpoint.
    auto moment = [&](int n) {
        const long double width = n*span/scale, tail = std::exp(-width);
        const long double m0 = -std::expm1(-width)/width, m1 = (m0-tail)/width;
        const long double factor = std::exp(n*high/scale);
        if (!square) return factor*(high*m0-span*m1);
        return factor*(high*high*m0-2*high*span*m1+span*span*(2*m1-tail)/width);
    };
    if (!square) return saturation*(moment(1)-(va+vb)/2);
    const long double is = saturation;
    return is*is*(moment(2)-2*moment(1)+(va*va+va*vb+vb*vb)/3);
}

} // namespace mirch
