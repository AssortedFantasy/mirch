#pragma once

#include "circuit.hpp"
#include "linear.hpp"

namespace mirch {

// Forest of series R/L branches ending in open terminals. Its shape is
// shared across the sweep, but a probe can drive a different path in each
// adjoint. Only undriven edges have zero current.
class OpenLeads {
    struct Edge { int node, parent, branch; bool idle; };
    vector<Edge> order;
public:
    explicit OpenLeads(const Circuit&);
    void restore(const Query&, Vec& z);
};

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
