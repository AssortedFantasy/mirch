#pragma once

#include "circuit.hpp"
#include "error.hpp"

namespace mirch {

#ifdef MIRCH_BSIM4
// On an interval between adjacent timestamps with all voltages prescribed,
// replace the departing displacement by its incoming limit in the KCL RHS.
Vec bsim_kink(const Circuit&, const Vec& left, const Vec& right, const Vec& rate, const Vec& f);
string bsim_stall_context(const Circuit&, const Vec&, int row);
#else
inline string bsim_stall_context(const Circuit&, const Vec&, int) { return {}; }
#endif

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
