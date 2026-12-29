#include "ac_null.hpp"
#include "wide_float.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <numbers>
#include <numeric>

namespace mirch {
namespace {

using detail::Expansion;
using Pair = std::array<Expansion,2>;

Phasor rounded(const Pair& a) {
    return {a[0].value(),a[1].value()};
}

bool product(Pair& z, const Pair& a, const Pair& b, int sign) {
    return z[0].add_product(a[0],b[0],sign) && z[0].add_product(a[1],b[1],-sign) &&
           z[1].add_product(a[0],b[1],sign) && z[1].add_product(a[1],b[0],sign);
}

bool finite(Phasor v) {
    return std::isfinite(v.real()) && std::isfinite(v.imag());
}

// Near a notch one quadrature can be quadratic in the detuning while
// the other is linear. Rounding N and D before complex division can even
// reverse the sign of that component. Keep the cross products too.
Phasor quotient(const Pair& top, const Pair& bottom) {
    auto num = rounded(top), den = rounded(bottom);
    if (num == 0.) return {};
    double norm = std::norm(den);
    if (den.real() && den.imag() && std::isnormal(norm)) {
        Pair z;
        if (z[0].add_product(top[0],bottom[0],1) && z[0].add_product(top[1],bottom[1],1) &&
            z[1].add_product(top[1],bottom[0],1) && z[1].add_product(top[0],bottom[1],-1)) {
            auto value = rounded(z)/norm;
            if (finite(value)) return value;
        }
    }
    return num/den;
}

} // namespace

// Dirichlet matrix-tree theorem. A free node takes the voltage of its
// root, averaged over forests weighted by the product of selected branch
// admittances. Multiply every weight by the same product of all R first:
// only omitted R and selected jωC remain. This retains the exact binary64
// component values even when rounding 1/R or ωC would erase the signal.
// At most C(9,4) = 126 subsets per AC point. A single DC transfer
// has no sweep or complex weights, so allow C(12,6) = 924 subsets.
// A larger or unsupported circuit keeps its ordinary answer.
struct AcNull::Forests {
    static constexpr int nodes = max_nodes+1; // ground at zero
    struct Tree {
        Expansion weight;
        std::array<int,nodes> root;
        unsigned factors = 0; // device indices in this monomial
        int caps = 0;
    };
    vector<Tree> trees;
    std::array<double,nodes> drive{};
    Pair bottom;
    Phasor denominator;

    bool build(const Circuit& c) {
        struct Edge { int p,n; double value; bool cap; unsigned id; };
        std::array<Edge,max_dc_edges> branches;
        std::array<bool,nodes> fixed{true};
        int free = c.nodes, count = 0;
        double omega = 2 * std::numbers::pi * c.opt.freq;
        for (unsigned k = 0; k < c.devices.size(); ++k) {
            const auto& d = c.devices[k];
            int a = d.pin[0]+1, b = d.pin[1]+1;
            if (d.kind == Kind::V) {
                if ((!a) == (!b) || fixed[a+b]) return false;
                fixed[a+b] = true;
                drive[a+b] = a ? d.source.ac : -d.source.ac;
                --free;
            } else if (d.kind == Kind::R || d.kind == Kind::C) {
                if (a == b) continue;
                if (count == (c.opt.analysis == Analysis::TF ? max_dc_edges : max_edges)) return false;
                branches[count++] = {a,b,d.value,d.kind == Kind::C,k};
            } else return false;
        }

        Expansion scratch;
        for (unsigned mask = 0; mask < (1u<<count); ++mask) {
            if (std::popcount(mask) != free) continue;
            // Reject cycles and joins of two fixed nodes. With exactly
            // 'free' joins this leaves one fixed node per component.
            Tree t;
            std::iota(t.root.begin(),t.root.end(),0);
            auto find = [&](int i) {
                while (i != t.root[i]) i = t.root[i];
                return i;
            };
            bool valid = true;
            for (int j = 0; j < count; ++j) if (mask & (1u<<j)) {
                int a = find(branches[j].p), b = find(branches[j].n);
                if (a == b || (fixed[a] && fixed[b])) {
                    valid = false;
                    break;
                }
                if (fixed[a]) std::swap(a,b);
                t.root[a] = b;
            }
            if (!valid) continue;
            for (int i = 1; i <= c.nodes; ++i) t.root[i] = find(i);

            t.weight.add(1);
            auto multiply = [&](double x) {
                scratch.clear();
                if (!scratch.add_scaled(t.weight,x)) return false;
                std::swap(t.weight,scratch);
                return true;
            };
            for (int j = 0; j < count; ++j) {
                const Edge& e = branches[j];
                if (e.cap != bool(mask & (1u<<j))) continue;
                t.factors |= 1u << e.id;
                if (!multiply(e.value)) return false;
                if (e.cap) {
                    if (!multiply(omega)) return false;
                    ++t.caps;
                }
            }
            // j raised to the number of selected capacitors
            if (!bottom[t.caps & 1].add_scaled(t.weight,t.caps & 2 ? -1 : 1)) return false;
            trees.push_back(std::move(t));
        }
        denominator = rounded(bottom);
        return denominator != 0. && finite(denominator);
    }

    // An R, C or frequency occurs in a monomial zero, one or (for
    // frequency) 'caps' times. Its logarithmic derivative just multiplies
    // by that count. A voltage derivative changes only the root voltage.
    bool evaluate(int p, int n, Phasor& v, const Circuit& c, vector<Phasor>* slopes = nullptr) const {
        struct Direction { Pair top, bottom; };
        vector<Direction> partial(slopes ? c.devices.size()+1 : 0);
        Pair top;
        Expansion delta;
        for (const auto& t : trees) {
            int a = t.root[p+1], b = t.root[n+1];
            int axis = t.caps & 1, sign = t.caps & 2 ? -1 : 1;
            delta.clear();
            if (drive[a] != drive[b]) {
                if (!delta.add_scaled(t.weight,drive[a]) || !delta.add_scaled(t.weight,-drive[b]))
                    return false;
                top[axis].add_scaled(delta,sign);
            }
            if (!slopes) continue;
            for (unsigned k = 0; k < partial.size(); ++k) {
                int degree = k == c.devices.size() ? t.caps : bool(t.factors & (1u<<k));
                if (degree) {
                    if (!partial[k].top[axis].add_scaled(delta,sign*degree) ||
                        !partial[k].bottom[axis].add_scaled(t.weight,sign*degree)) return false;
                } else if (k < c.devices.size() && c.devices[k].kind == Kind::V) {
                    const auto& pin = c.devices[k].pin;
                    int root = std::max(pin[0],pin[1])+1;
                    int slope = ((a == root) - (b == root)) * (pin[0] >= 0 ? 1 : -1);
                    partial[k].top[axis].add_scaled(t.weight,sign*slope);
                }
            }
        }
        Phasor value = quotient(top,bottom);
        if (!finite(value) || (value == 0. && rounded(top) != 0.)) return false;
        if (value.imag() == 0.) value.imag(0.);
        v = value;

        Pair square;
        if (slopes && !product(square,bottom,bottom,1)) return false;
        for (const auto& d : partial) {
            // Keep the numerator of (N'D - ND') / D² through the
            // subtraction too. A balanced bridge is insensitive to load.
            Pair numerator;
            if (!product(numerator,d.top,bottom,1) || !product(numerator,top,d.bottom,-1))
                return false;
            auto dv = quotient(numerator,square);
            if (!finite(dv)) return false;
            slopes->push_back(dv);
        }
        return true;
    }
};

Phasor AcNull::small(int p, int n, Phasor v) {
    if (limit < 0) {
        limit = 0;
        if (c.devices.size() > max_edges + max_nodes || !c.cascades.empty())
            return v;
        double scale = 0;
        for (const auto& d : c.devices) {
            if (d.kind == Kind::V) scale = std::max(scale,std::abs(d.source.ac));
            else if (d.kind != Kind::R && d.kind != Kind::C) return v;
        }
        // A gate for extra work only. Even arbitrarily small signals
        // survive if the numerator is nonzero.
        limit = relative_limit*scale;
    }
    if (!(limit > 0 && std::abs(v.real()) <= limit && std::abs(v.imag()) <= limit))
        return v;
    if (!sums) {
        sums = std::make_shared<Forests>();
        if (!sums->build(c)) {
            limit = 0;
            return v;
        }
    }
    sums->evaluate(p,n,v,c);
    return v;
}

vector<Phasor> AcNull::gradient(int p, int n, Phasor v) const {
    vector<Phasor> slopes;
    if (sums && limit > 0 && p >= -1 && n >= -1 && p < c.nodes && n < c.nodes && p != n &&
        std::abs(v.real()) <= limit && std::abs(v.imag()) <= limit &&
        !sums->evaluate(p,n,v,c,&slopes)) slopes.clear();
    return slopes;
}

} // namespace mirch
