#pragma once
#include "tolerance_net.hpp"

namespace mirch::tolerance {
// Harmonic-extension bound on edge transfers in the undeformed graph.
class Projector {
    struct Term { unsigned row; float weight; };
    Vec inverse;
    vector<vector<Term>> columns;
    Vec apply(const Vec&, bool checked) const;
public:
    explicit Projector(const Network&);
    Vec radius(const Network&, const Vec& center, const Vec& voltage, bool adjoint) const;
};
}
