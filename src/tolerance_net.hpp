#pragma once

#include "circuit.hpp"
#include "stats.hpp"
#include <unordered_map>

namespace mirch::tolerance {
struct Edge {
    int a, b;
    double r, tol;
    bool active;
};
struct Proof {
    double alpha;
    Vec voltage, flow;
};
struct SignStep {
    Vec x, z, dx, dz;
    string fixed;
};
struct Side {
    double outer, witness_lo, witness_hi; // signed objective, both sides maximize
    string signs;
    Proof global, upper, lower;
    int mixed_steps = 0;
    vector<SignStep> steps;
};
struct Network {
    const Circuit& deck;
    int n, p, q;
    Vec rail, b;
    vector<int> free_id, parent, order;
    vector<Edge> edges;
    vector<string> names;
    // Keys are exact, already-resolved physical resistor names.
    Network(const Circuit&, double fraction, std::unordered_map<string,double> individual);
    // Orientation s=+1 maximizes v(p)-v(q), s=-1 its negative.
    double bound(int s, const Proof&, const string* fixed = nullptr) const;
    double residual(const Vec& voltage, const Vec& d, bool adjoint) const;
};
struct Envelope {
    Side low, high;
    Stats stats;
    string refinement = "off";
};
Envelope optimize(const Network&, bool refine);
} // namespace mirch::tolerance
