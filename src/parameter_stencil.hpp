#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace mirch::stencil {
using Samples = std::array<double,5>;
struct Slope {
    double value, discrepancy;
    bool resolved;
};

// The samples are at -h, -h/2, 0, h/2, h. Two centered estimates alone
// agree perfectly at the vertex of abs(x). Also compare second-order
// left and right slopes, keeping the subtractions in extended precision.
inline Slope slope(const Samples& y, double h) {
    const long double a = y[0], b = y[1], c = y[2], d = y[3], e = y[4];
    const auto fine = d-b, coarse = (e-a)/2;
    const auto split = (4*((d-c)+(b-c))-((e-c)+(a-c)))/2;
    const auto disagreement = std::max(std::abs(fine-coarse), std::abs(split));
    const double value = (4*fine-coarse)/(3*h);
    const double error = disagreement/h;
    const auto noise = 128*std::numeric_limits<double>::epsilon()*std::abs(c);
    return {value,error,std::isfinite(value) && std::isfinite(error) &&
                        disagreement <= .002L*std::abs(fine) + noise};
}

} // namespace mirch::stencil
