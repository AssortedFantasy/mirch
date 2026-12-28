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

OpenLeads::OpenLeads(const Circuit& c) {
    // A mutual or controlled stamp can drive an otherwise open branch.
    // Restrict the proof to uncoupled reciprocal networks.
    if (!std::all_of(c.devices.begin(),c.devices.end(),reciprocal)) return;
    struct Node { int degree = 0; size_t edges = 0; };
    vector<Node> row(c.nodes);
    for (size_t i=0; i<c.devices.size(); ++i) {
        const auto& d = c.devices[i];
        if (d.kind == Kind::I) continue; // absent from the adjoint matrix
        for (int p : {d.pin[0], d.pin[1]}) if (p >= 0) {
            if (d.kind == Kind::R || d.kind == Kind::L) {
                ++row[p].degree;
                row[p].edges ^= i; // sole remaining edge when degree reaches one
            } else row[p].degree += 2; // never peel a shunt or voltage constraint
        }
    }
    for (int p=0; p<c.nodes; ++p) {
        int node = p;
        while (node >= 0 && row[node].degree == 1) {
            size_t i = row[node].edges;
            const auto& d = c.devices[i];
            int parent = d.pin[0] == node ? d.pin[1] : d.pin[0];
            order.push_back({node,parent,d.kind == Kind::L ? d.branch : -1,false});
            row[node].degree = 0;
            if (parent >= 0) {
                --row[parent].degree;
                row[parent].edges ^= i;
            }
            node = parent;
        }
    }
}

void OpenLeads::restore(const Query& q, Vec& z) {
    // The RHS is the observation, not the input. Carry both endpoints
    // inward, then propagate the exact equalities back toward the tips.
    int a = q.index, b = q.negative;
    for (auto& e : order) {
        bool pos = a == e.node || (e.branch >= 0 && a == e.branch);
        bool neg = b == e.node;
        e.idle = !pos && !neg;
        if (pos) a = e.parent;
        if (neg) b = e.parent;
    }
    for (auto it=order.rbegin(); it!=order.rend(); ++it) if (it->idle) {
        for (int k : {0,1}) {
            z[2*it->node+k] = it->parent < 0 ? 0 : z[2*it->parent+k];
            if (it->branch >= 0) z[2*it->branch+k] = 0;
        }
    }
}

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

long double NoiseGain::scale(const Vec& rhs, const Vec& x, const Vec& z) const {
    // h = c^T x = z^T b, dh = dc^T x + z^T db - z^T dA x. Independent
    // componentwise perturbations give a first-order cancellation indicator.
    // Comparing gain to a fixed floor would also discard real attenuations.
    long double bound = 0;
    Complex primal{};
    for (int i=0; i<int(row_scale.size()); ++i) {
        bound += magnitude(z,i)*row_scale[i];
        if (rhs[2*i] || rhs[2*i+1]) {
            primal += at(rhs,i)*at(x,i);
            bound += magnitude(rhs,i)*magnitude(x,i);
        }
    }

    auto dual = at(z,positive) - at(z,negative);
    if (std::abs(primal-dual) > 1e-8L*std::abs(dual)) return infinity;
    return bound;
}
} // namespace mirch
