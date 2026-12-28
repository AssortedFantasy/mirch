#pragma once

#include "circuit.hpp"
#include "result.hpp"

namespace mirch {

struct Stats;
struct System;

// A 10 microohm contact near 0.7 V has a 5.42 fA current grid even
// with 64 significand bits. Use a wider accumulator where available.
// The solver still checks every physical residual on either path.
struct DCNodes {
#if defined(__SIZEOF_FLOAT128__)
    using Wide = __float128;
#else
    using Wide = long double;
#endif
    vector<Wide> v;
    Wide wide_drop(int p, int n) const {
        return (p < 0 ? 0.L : v[p]) - (n < 0 ? 0.L : v[n]);
    }
    double drop(int p, int n) const { return double(wide_drop(p,n)); }
};

Vec transient_bias(const Circuit&, Stats&);
// Frozen switch event with right-hand voltage-source slopes indexed by branch.
Vec initial_with_rates(const Circuit&, Stats&, const Vec&, const Vec& left);
Vec op_refined(const Circuit&, Stats&, DCNodes&);
void stamp_refined(const Circuit&, const Vec&, const DCNodes&, System&, Vec& currents);
Results measure_op(const Circuit&, Stats&);
Results measure_bias(const Circuit&, Stats&, const Vec&, const DCNodes&);

} // namespace mirch
