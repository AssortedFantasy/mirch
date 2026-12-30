#pragma once

#include "circuit.hpp"
#include "stats.hpp"

namespace mirch {

// One storage voltage in a fixed linear network. A positive resistance
// looking back from the capacitor rules out regenerative motion.
class DrivenCapacitor {
    struct Drive { const Source* source; double gain; };
    vector<Drive> sine;
    int plus = -1, minus = -1;
    double endpoint = 0;
    void add(Vec& rhs, double current) const {
        if (plus >= 0) rhs[plus] += current;
        if (minus >= 0) rhs[minus] -= current;
    }

public:
    bool stable(const Circuit&, Stats&);
    bool active() const { return !sine.empty(); }
    void lift(Vec& first, Vec& last, double t, double end, double alpha);
    void residual(Vec& rhs) const { add(rhs,-endpoint); }
};

} // namespace mirch
