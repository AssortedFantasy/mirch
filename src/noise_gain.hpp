#pragma once

#include "circuit.hpp"
#include "linear.hpp"

namespace mirch {

// One unit signal solve per frequency. All noise observations reuse it.
class NoiseGain {
    Linear forward;
    Entries matrix;
    vector<long double> row_scale;
    int positive = -1, negative = -1;
public:
    NoiseGain() = default;
    Vec solve(const Circuit&, const System&, const Device& input, double omega,
              const Entries& transpose, Linear& adjoint, Stats&);
    // Multiply by a roundoff allowance before comparing with the signal gain.
    long double scale(const Entries& transpose, const Query&, const Vec& x, const Vec& z) const;
};

} // namespace mirch
