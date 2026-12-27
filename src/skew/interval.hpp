#pragma once
#include "error.hpp"
#include "types.hpp"

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <numeric>

namespace mirch::skew {
using R = long double;

// For every primitive operation, widen both ends by one representable
// number. The data are the binary64 parameters supplied by parse().
inline void arithmetic() {
#ifdef __FAST_MATH__
    throw Error("E_FP", "Skew bounds require a build without fast math.");
#endif
    if (!std::numeric_limits<R>::is_iec559 || std::fegetround() != FE_TONEAREST ||
        std::numeric_limits<R>::digits < 64 || std::nextafter(R(0), R(1)) == 0)
        throw Error("E_FP", "Skew bounds require extended IEEE arithmetic rounded to nearest.");
}
inline R up(R x) {
    R y = std::nextafter(x, R(infinity));
    if (!std::isfinite(y)) throw Error("E_RANGE", "Unresolved interval in skew query.");
    return y;
}
inline R down(R x) { return -up(-x); }

struct Box {
    R lo, hi;
    Box(R a=0) : lo(a), hi(a) {}
    Box(R a, R b) : lo(a), hi(b) {}
    bool zero() const { return lo==0 && hi==0; }
    R mag() const { return std::max(std::abs(lo),std::abs(hi)); }
    Box operator-() const { return {-hi,-lo}; }
    Box& operator+=(Box y);
};
inline Box join(Box a, Box b) {
    return {std::min(a.lo,b.lo),std::max(a.hi,b.hi)};
}
inline Box operator+(Box a, Box b) {
    if (a.zero()) return b;
    if (b.zero()) return a;
    return {down(a.lo+b.lo),up(a.hi+b.hi)};
}
inline Box& Box::operator+=(Box y) { return *this = *this+y; }
inline Box operator-(Box a, Box b) { return a + -b; }
inline Box operator*(Box a, Box b) {
    if (a.zero() || b.zero()) return {};
    auto [l,h] = std::minmax({a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi});
    return {down(l),up(h)};
}
inline Box operator/(Box a, Box b) {
    if (b.lo <= 0 && b.hi >= 0)
        throw Error("E_SKEW", "Singular or unresolved conductance or capacitance matrix.");
    return a * Box(down(1/b.hi),up(1/b.lo));
}

using Row = vector<Box>;
using Matrix = vector<Row>;

inline Row multiply(const Row& x, const Matrix& a) {
    Row y(x.size());
    for (size_t i=0; i<x.size(); ++i)
        if (!x[i].zero())
            for (size_t j=0; j<x.size(); ++j) y[j] += x[i]*a[i][j];
    return y;
}
inline Box dot(const Row& a, const Row& b) {
    Box y;
    for (size_t i=0; i<a.size(); ++i) y += a[i]*b[i];
    return y;
}

// Solve for all right-hand sides at once, with midpoint pivot selection.
// A pivot must exclude zero for the entire interval.
inline void eliminate(Matrix& a) {
    int n = a.size();
    for (int j=0; j<n; ++j) {
        int p = j;
        for (int k=j+1; k<n; ++k)
            if (a[k][j].mag() > a[p][j].mag()) p=k;
        std::swap(a[p],a[j]);
        Box inv = Box(1)/a[j][j];
        for (size_t k=j+1; k<a[j].size(); ++k) a[j][k] = a[j][k]*inv;
        for (int i=0; i<n; ++i) if (i!=j && !a[i][j].zero())
            for (size_t k=j+1; k<a[j].size(); ++k)
                a[i][k] += -a[i][j]*a[j][k];
    }
}
} // namespace mirch::skew
