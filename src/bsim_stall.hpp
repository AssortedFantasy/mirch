#pragma once

#include "circuit.hpp"
#include "error.hpp"

namespace mirch {

// A sequence of successful one-tick steps interspersed with Newton
// failures can outlive the ordinary per-step retry counter.
class BsimStall {
#ifdef MIRCH_BSIM4
    double start = 0;
    int count = 0;
    Vec previous;
public:
    void check(const Circuit&, const Vec& accepted, double t, double h, bool exhausted, const Error&);
#else
public:
    void check(const Circuit&, const Vec&, double, double, bool, const Error&) {}
#endif
};

} // namespace mirch
