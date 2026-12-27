#pragma once

#include "mirch.hpp"

namespace mirch {

// A 10 microohm contact near 0.7 V has a 5.42 fA current grid even
// with 64 significand bits. Use a wider accumulator where available.
// The solver still checks every physical residual on either path.
struct DCNodes {
#if defined(__SIZEOF_FLOAT128__)
    vector<__float128> v;
#else
    vector<long double> v;
#endif
    double drop(int p, int n) const {
        return double((p < 0 ? 0.L : v[p]) - (n < 0 ? 0.L : v[n]));
    }
};

Vec transient_bias(const Circuit&, Stats&);
Vec op_refined(const Circuit&, Stats&, DCNodes&);
void stamp_refined(const Circuit&, const Vec&, const DCNodes&, System&, Vec& currents);
Results measure_op(const Circuit&, Stats&);

} // namespace mirch
