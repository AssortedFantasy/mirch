#pragma once

#include "types.hpp"

#include <cmath>
#include <limits>

namespace mirch::dense {
using Real = long double;
using Row = vector<Real>;
using Matrix = vector<Row>;

inline bool cholesky(Matrix& a) {
    const int n = a.size();
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            Real v = a[i][j];
            for (int k = 0; k < j; ++k) v -= a[i][k] * a[j][k];
            if (j == i) {
                // A tiny pivot even after diagonal scaling can indicate a
                // floating island or a numerically unresolved time constant.
                if (!(v > (1e10L * std::numeric_limits<Real>::epsilon()) * a[i][i])) return false;
                a[i][i] = std::sqrt(v);
            } else {
                a[i][j] = v / a[j][j];
            }
        }
    }
    return true;
}

inline void forward(const Matrix& l, Row& b) {
    for (int i = 0; i < int(l.size()); ++i) {
        for (int k = 0; k < i; ++k) b[i] -= l[i][k] * b[k];
        b[i] /= l[i][i];
    }
}

inline void backward(const Matrix& l, Row& b) {
    for (int i = int(l.size()) - 1; i >= 0; --i) {
        for (int k = i + 1; k < int(l.size()); ++k) b[i] -= l[k][i] * b[k];
        b[i] /= l[i][i];
    }
}
} // namespace mirch::dense
