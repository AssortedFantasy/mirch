#include "noise_gain.hpp"
#include "ac_ports.hpp"

#include <algorithm>
#include <complex>
#include <cmath>

namespace mirch {
namespace {
using Complex = std::complex<long double>;
Complex at(const Vec& v, int i) {
    return i < 0 ? Complex{} : Complex{v[2*i],v[2*i+1]};
}
long double magnitude(const Vec& v, int i) {
    if (i < 0) return 0;
    return std::abs(static_cast<long double>(v[2*i])) + std::abs(v[2*i+1]);
}
bool reciprocal(const Device& d) {
    return d.kind == Kind::R || d.kind == Kind::C || d.kind == Kind::L ||
           d.kind == Kind::I || d.kind == Kind::V;
}
} // namespace

Vec NoiseGain::solve(const Circuit& c, const System& s, const Device& input, double omega,
                     const Entries& transpose, Linear& adjoint, Stats& stats) {
    // The selected drive has unit amplitude, independent of the AC sweep's amplitude.
    positive = input.kind == Kind::V ? input.branch : input.pin[1];
    negative = input.kind == Kind::V ? -1 : input.pin[0];
    Vec x(2*c.size());
    if (positive >= 0) x[2*positive] += 1;
    if (negative >= 0) x[2*negative] -= 1;
    row_scale.assign(c.size(),0);
    if (positive >= 0) row_scale[positive] += 1;
    if (negative >= 0) row_scale[negative] += 1;

    if (std::all_of(c.devices.begin(),c.devices.end(),reciprocal)) {
        // Complex symmetric, so the signal and adjoint share one factorization.
        adjoint.solve(transpose,x,stats);
    } else {
        matrix.clear();
        append_ac_matrix(s,omega,matrix);
        forward.solve(matrix,x,stats);
    }

    // Accumulate |b| + |A||x| before merging duplicate stamps. The transpose
    // row indexes the primal column. Real expansion duplicates each term.
    for (auto [row,col,value] : transpose)
        if (!(row & 1))
            row_scale[col/2] += std::abs(value)*magnitude(x,row/2);
    return x;
}

long double NoiseGain::scale(const Entries&, const Query& q, const Vec& x, const Vec& z) const {
    // h = c^T x = z^T b, dh = dc^T x + z^T db - z^T dA x. Independent
    // componentwise perturbations give a first-order cancellation indicator.
    // Comparing gain to a fixed floor would also discard real attenuations.
    long double bound = magnitude(x,q.index) + magnitude(x,q.negative);
    for (size_t i=0;i<row_scale.size();++i)
        bound += magnitude(z,static_cast<int>(i))*row_scale[i];

    auto primal = at(x,q.index) - at(x,q.negative);
    auto dual = at(z,positive) - at(z,negative);
    if (std::abs(primal-dual) > 1e-8L*std::abs(dual)) return infinity;
    return bound;
}
} // namespace mirch
