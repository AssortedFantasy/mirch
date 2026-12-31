#pragma once
#include "types.hpp"

#include <cmath>

namespace mirch::extraction {
// Cyclic Jacobi rotations. The row vectors u[p] store the eigenvectors,
// allowing unit-stride triangular solves when returning to physical units.
inline bool diagonalize(vector<vector<long double>>& h, vector<vector<long double>>& u,
                        long double absolute = 0) {
    using Real = long double;
    constexpr Real eps = std::numeric_limits<Real>::epsilon();
    const int n = h.size();
    for (int i = 0; i < n; ++i) u[i][i] = 1;
    for (int sweep = 0; sweep < 32; ++sweep) {
        bool done = true;
        for (int p = 0; p < n; ++p) {
            if (!absolute && !(h[p][p] > 0)) return false;
            for (int q = p + 1; q < n; ++q) {
                Real b = h[p][q], d = (h[q][q] - h[p][p]) / 2;
                // With a nonzero absolute threshold, permit algebraic
                // modes. The caller rechecks their physical residuals.
                if (absolute ? std::abs(b)<=absolute
                             : std::abs(b)<=4*eps*std::sqrt(h[p][p]*h[q][q])) continue;
                done = false;
                Real t = b / (d + std::copysign(std::hypot(d,b),d));
                Real c = 1 / std::sqrt(1 + t*t), s = c * t;
                h[p][p] -= t*b;
                h[q][q] += t*b;
                h[p][q] = h[q][p] = 0;
                for (int i = 0; i < n; ++i) {
                    Real x = u[p][i], y = u[q][i];
                    u[p][i] = c*x - s*y;
                    u[q][i] = s*x + c*y;
                    if (i == p || i == q) continue;
                    x = h[p][i];
                    y = h[q][i];
                    h[p][i] = h[i][p] = c*x - s*y;
                    h[q][i] = h[i][q] = s*x + c*y;
                }
            }
        }
        if (done) return true;
    }
    return false;
}
} // namespace mirch::extraction
