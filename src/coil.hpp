#pragma once

#include "storage.hpp"

namespace mirch {

// z - tanh(z) starts at z³. For |z| < .01 the next term after
// degree nine contributes less than 1e-16 relative even to the
// leading small slope of the Isat and Lsat partials.
namespace coil_series {
constexpr double limit = .01;
constexpr double c3 = 1./3, c5 = -2./15, c7 = 17./315, c9 = -62./2835;
}

// A saturating winding owns its entire KVL row. Evaluate the exact
// change in its stored Q = -Phi, even when both absolute fluxes round
// to the same asymptote. For 0 <= a <= b, use
//   tanh(b)-tanh(a) = 2 exp(-2a) (1-exp(-2(b-a))) /
//                     ((1+exp(-2a)) (1+exp(-2b))).
// Keep the solved increment di even if adding it to i rounds it away.
inline double tanh_delta(double a, double b, double step) {
    double change;
    if (std::signbit(a) != std::signbit(b)) {
        change = std::tanh(b)-std::tanh(a);
    } else {
        double u = std::exp(-2*std::abs(a)), v = std::exp(-2*std::abs(b));
        double span = -std::expm1(-2*std::abs(step));
        change = std::copysign(2*std::max(u,v)*span/((1+u)*(1+v)), step);
    }
    return change;
}

inline double coil_delta(const Device& d, double i, double next, double di) {
    if (flux_coil(d)) return -constitutive_change(d,i,next,di);
    const auto& p = d.physics->params;
    double change = tanh_delta(i/p[1],next/p[1],di/p[1]);
    return -p[3]*di - ((p[0]-p[3])*p[1])*change;
}

// Partials of the flux increment in parameter order. With z = i/Isat,
// d(Isat*tanh(z))/dIsat = tanh(z) - z sech²(z). Difference the product
// using Δsech² = -(tanh(a)+tanh(b)) Δtanh, with the smaller bias as
// multiplier. This remains finite when both tanh values round to one.
inline std::array<double,4> coil_flux_partials(const Device& d, double i, double next, double di) {
    const auto& p = d.physics->params;
    double a = i/p[1], b = next/p[1], dz = di/p[1];
    double change = tanh_delta(a,b,dz);
    if (std::abs(a) > std::abs(b)) std::swap(a,b);
    if (std::abs(b) < coil_series::limit) {
        // Divide each power difference by b-a analytically. Use the
        // solved increment for that last factor, even across zero.
        using namespace coil_series;
        double aa = a*a, bb = b*b, pair = b*(a+b);
        double d3 = aa + pair;
        double d5 = aa*d3 + bb*pair;
        double d7 = aa*d5 + bb*bb*pair;
        double d9 = aa*d7 + bb*bb*bb*pair;
        double loss = c3*d3 + c5*d5 + c7*d7 + c9*d9;
        // Differentiating Isat*z^n at fixed current gives (1-n)*z^n.
        double slope = 2*c3*d3 + 4*c5*d5 + 6*c7*d7 + 8*c9*d9;
        return {di*(1-loss), (p[0]-p[3])*dz*slope, 0, di*loss};
    }
    double sech = 1/std::cosh(b);
    double slope = (1 + a*(std::tanh(a)+std::tanh(b)))*change - dz*sech*sech;
    return {p[1]*change, (p[0]-p[3])*slope, 0, di - p[1]*change};
}

} // namespace mirch
