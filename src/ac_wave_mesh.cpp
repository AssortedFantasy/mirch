#include "error.hpp"
#include "ac_stars.hpp"
#include "scattering.hpp"

#include <algorithm>
#include <cfloat>
#include <complex>
#include <cmath>
#include <numbers>
#include <numeric>
#include <type_traits>

namespace mirch {
namespace {
using namespace stars;

struct Part {
    int edge;
    bool cap;
    double value;
};

int rebase(int pin, int reference) {
    return pin == reference ? -1 : pin < 0 ? reference : pin;
}

struct Network : Plan {
    vector<Part> parts;
    vector<int> ports;

    bool build(const Circuit& c, const vector<WavePort>& terminals, int reference = -1) {
        if (!c.cascades.empty() || c.devices.size() + size_t(c.nodes) + terminals.size() >
            size_t(std::numeric_limits<int>::max()) - (1<<24)) return false;
        for (const auto& d : c.devices)
            if ((d.kind != Kind::R && d.kind != Kind::C) || d.pin[0] == d.pin[1] ||
                d.source.wave != Wave::DC) return false;
        return compile(c.nodes,vector<bool>(c.nodes),0,[&](auto connect) {
            for (const auto& d : c.devices)
                parts.push_back({slot(connect(rebase(d.pin[0],reference),rebase(d.pin[1],reference))),
                                 d.kind == Kind::C, d.value});
            for (const auto& t : terminals) {
                int e = connect(t.p,t.n);
                ports.push_back(e);
                parts.push_back({slot(e),false,t.ohms});
            }
            original = edges.size();
        });
    }
};

template<class Real>
double mag(std::complex<Real> z) {
    return std::abs(double(z.real())) + std::abs(double(z.imag()));
}

// Each reference impedance stays in the graph as an ordinary branch. One
// ampere in parallel with it gives an incident voltage of Z/2. All drives
// share the same elimination. No inverse of the unloaded network is needed.
template<class Real>
struct Waves {
    using Z = std::complex<Real>;
    const Network& g;
    vector<Z> y, inv, stamps, rhs, drop, residual;
    vector<int> main;
    vector<double> scale;
    double tree_r = 0;
    vector<int> cut, chords;
    bool refine = false, wide_range = false, unresolved = false;

    explicit Waves(const Network& g) : g(g), y(g.edges.size()), inv(g.order.size()),
        stamps(g.original), rhs(g.order.size()), drop(g.edges.size()), residual(rhs.size()),
        main(rhs.size()), scale(rhs.size()) {}

    bool factor(double omega) {
        double min_y = infinity, max_y = 0, min_g = infinity, total_b = 0;
        for (auto [e,cap,value] : g.parts) {
            double size = cap ? omega*value : 1/value;
            if (!(size >= 1e-100 && size <= 1e100)) return false;
            if (cap) total_b += size;
            else min_g = std::min(min_g,size);
            min_y = std::min(min_y,size);
            max_y = std::max(max_y,size);
            stamps[e] += cap ? Z{0, Real(omega)*value} : Z{1/Real(value), 0};
        }
        // Wide ratios can erase the same small signal in BOTH directions,
        // leaving reciprocal but incorrect transmission. Retry before that
        // regime. Beyond 18 decades also reconstruct the strong branches.
        wide_range = max_y > min_y*1e8;
        if (std::is_same_v<Real,double> && wide_range) {
            // At low frequency a tiny quadrature component need not mean
            // a weak return. For any drop, Cauchy-Schwarz along its tree
            // path bounds |d|² by tree()*sum_e (G+B)_e |d_e|². Require
            // at least 7/8 of this energy to remain in the resistors.
            if (max_y > min_g*1e8 || !(total_b*tree() < .125)) return false;
            for (int e : g.ports) if (g.edges[slot(e)].b >= 0) return false;
        }
        refine = !std::is_same_v<Real,double> && max_y > min_y*1e18;
        std::copy(stamps.begin(),stamps.end(),y.begin());
        for (const auto& s : g.order) {
            const int* row = &g.spokes[s.first];
            Z sum{};
            int i = row[0], m = 0;
            for (int j=0; j<s.count; ++j) {
                sum += y[slot(row[j])];
                if (mag(y[slot(row[j])]) > mag(y[slot(row[m])])) m = j;
            }
            if (!(mag(sum) >= 1e-100 && mag(sum) <= 1e100)) return false;
            main[i] = m;
            inv[i] = std::conj(sum) / std::norm(sum);
            auto p = s.pairs;
            for (int j=0; j<s.count; ++j) {
                auto& a = y[slot(row[j])];
                a *= inv[i];
                for (int k=j+1; k<s.count; ++k)
                    y[slot(g.pairs[p++])] += a * y[slot(row[k])];
            }
        }
        return true;
    }

    // A tree of strong branches can absorb small current residuals
    // without magnifying them into large voltage errors.
    double tree() {
        if (tree_r) return tree_r;
        int n = int(rhs.size());
        vector<int> parent(n+1), order;
        for (int i=0; i<int(stamps.size()); ++i)
            if (mag(stamps[i])) order.push_back(i);
        std::sort(order.begin(),order.end(),[&](int a, int b) {
            return mag(stamps[a]) > mag(stamps[b]);
        });
        std::iota(parent.begin(),parent.end(),0);
        auto root = [&](int i) {
            ++i;
            while (parent[i] != i) {
                parent[i] = parent[parent[i]];
                i = parent[i];
            }
            return i;
        };
        vector<vector<int>> adjacent(n+1);
        for (int e : order) {
            int i = g.edges[e].a, j = g.edges[e].b;
            int a = root(i), b = root(j);
            if (a == b) {
                chords.push_back(e);
                continue;
            }
            parent[a] = b;
            tree_r += 1/mag(stamps[e]);
            adjacent[i+1].push_back(~e);
            adjacent[j+1].push_back(e);
        }
        // Directed tree edges point from child to parent, leaves last.
        cut = adjacent[0];
        for (size_t k=0; k<cut.size(); ++k) {
            int e = cut[k];
            const auto& t = g.edges[slot(e)];
            for (int child : adjacent[1+(e < 0 ? t.b : t.a)])
                if (child != ~e) cut.push_back(child);
        }
        if (int(cut.size()) != n) tree_r = infinity;
        return tree_r;
    }

    // Reconstruct currents on the tree from cut balances. Keep the count
    // of injected amperes separate. A small leakage survives cancellation
    // of the opposing unit currents at the two terminals of a port.
    bool rebalance(WavePort port) {
        if (!std::isfinite(tree())) return false;
        vector<int> source(rhs.size());
        if (port.p >= 0) source[port.p] = 1;
        if (port.n >= 0) source[port.n] = -1;
        // Route each off-tree current only along the path joining its
        // endpoints. Accumulating it twice up to ground can leave a tiny
        // spurious current on an exactly idle articulation above the path.
        vector<int> parent(rhs.size()), depth(rhs.size());
        for (int e : cut) {
            const auto& edge = g.edges[slot(e)];
            int a = e < 0 ? edge.b : edge.a, b = e < 0 ? edge.a : edge.b;
            parent[a] = b;
            depth[a] = b < 0 ? 1 : depth[b]+1;
        }
        std::fill(rhs.begin(),rhs.end(),Z{});
        size_t budget = 64*stamps.size();
        for (int e : chords) {
            auto i = stamps[e]*drop[e];
            int a = g.edges[e].a, b = g.edges[e].b;
            while (a != b) {
                if (!budget) return false;
                --budget;
                if (b < 0 || (a >= 0 && depth[a] >= depth[b])) {
                    rhs[a] -= i;
                    a = parent[a];
                } else {
                    rhs[b] += i;
                    b = parent[b];
                }
            }
        }
        for (auto it=cut.rbegin(); it!=cut.rend(); ++it) {
            int e = slot(*it);
            int a = g.edges[e].a, b = g.edges[e].b;
            if (*it < 0) std::swap(a,b);
            Z flow = rhs[a]+Real(source[a]);
            drop[e] = directed(flow,*it) * std::conj(stamps[e])/std::norm(stamps[e]);
            if (b >= 0) source[b] += source[a];
        }
        return true;
    }

    void propagate() {
        for (const auto& s : g.order) {
            const int* row = &g.spokes[s.first];
            int i = row[0], m = main[i];
            if (rhs[i] == Z{}) continue;
            auto other = [&](int j) {
                const auto& e = g.edges[slot(row[j])];
                return row[j] < 0 ? e.a : e.b;
            };
            // Preserve sum_j y_j/S = 1. If the main neighbor sinks the
            // drive, cancel the two injections before adding small leaks.
            Z split{};
            for (int j=0; j<s.count; ++j) if (j != m) {
                Z current = y[slot(row[j])]*rhs[i];
                if (j) rhs[other(j)] += current;
                split += current;
            }
            if (m) {
                auto& out = rhs[other(m)];
                out = (out+rhs[i]) - split;
            }
            rhs[i] *= inv[i];
        }

        Z diff[width+1];
        for (auto it=g.order.rbegin(); it!=g.order.rend(); ++it) {
            const auto& s = *it;
            const int* row = &g.spokes[s.first];
            std::fill_n(diff,s.count,rhs[row[0]]);
            auto p = s.pairs;
            for (int j=0; j<s.count; ++j) {
                for (int k=j+1; k<s.count; ++k) {
                    int e = g.pairs[p++];
                    auto dv = directed(drop[slot(e)],e);
                    diff[j] -= y[slot(row[k])]*dv;
                    diff[k] += y[slot(row[j])]*dv;
                }
                drop[slot(row[j])] = directed(diff[j],row[j]);
            }
        }
    }

    double defect(WavePort port) {
        std::fill(residual.begin(),residual.end(),Z{});
        std::fill(scale.begin(),scale.end(),0.);
        auto add = [&](int i, Z v) {
            if (i < 0) return;
            residual[i] += v;
            scale[i] += mag(v);
        };
        add(port.p,-1);
        add(port.n,1);
        double loop = 0;
        for (size_t i=0; i<stamps.size(); ++i) {
            auto& e = g.edges[i];
            auto v = stamps[i]*drop[i];
            add(e.a,v);
            add(e.b,-v);
            if (e.b >= 0) {
                double mismatch = mag(drop[e.a]-drop[e.b]-drop[i]);
                loop += mag(stamps[i])*mismatch*mismatch;
            }
        }
        return loop;
    }

    bool column(WavePort port, double& worst) {
        std::fill(rhs.begin(),rhs.end(),Z{});
        if (port.p >= 0) rhs[port.p] = 1;
        if (port.n >= 0) rhs[port.n] = -1;
        propagate();
        if (refine && !rebalance(port)) return false;
        double loop = defect(port);
        double imbalance = 0, local = 0;
        for (size_t i=0; i<rhs.size(); ++i) {
            double r = mag(residual[i]);
            if (!std::isfinite(scale[i]) || !std::isfinite(r)) return false;
            imbalance += r;
            if (scale[i]) local = std::max(local,r/scale[i]);
        }
        // Rotate all admittances by -pi/4. Their real parts are
        // w/sqrt(2), w = G + omega*C. An inconsistent drop contributes
        // at most (1+sqrt(2))*sqrt(loop) in the w-weighted norm. When
        // relative KCL breaks down on an idle node, route the residual
        // to ground on the tree at a cost <= imbalance*sqrt(tree()).
        // Power normalization contributes 2/sqrt(Z). This is a numerical
        // screen on computed defects, not an interval bound on roundoff.
        double error = 5*std::sqrt(loop/port.ohms);
        if (local > 1e-10) error += 3*imbalance*std::sqrt(tree()/port.ohms);
        else error = std::max(error,local);
        if (!(error <= 1e-10)) return false;
        worst = std::max(worst,error);
        return true;
    }

    bool solve(const vector<WavePort>& ports, double omega, vector<Phasor>& out, Stats& stats) {
        ++stats.factors;
        if (!factor(omega)) return false;
        double worst = 0;
        size_t n = ports.size();
        out.resize(n*n);
        for (size_t j=0; j<n; ++j) {
            ++stats.solves;
            if (!column(ports[j],worst)) return false;
            long double power = 0;
            for (size_t i=0; i<n; ++i) {
                int e = g.ports[i];
                Z v = directed(drop[slot(e)],e)*Real(2);
                if (i == j) v -= Real(ports[i].ohms);
                const auto norm = std::sqrt(static_cast<long double>(ports[i].ohms)*ports[j].ohms);
                Phasor s{double(v.real()/norm),double(v.imag()/norm)};
                if (!(std::abs(s) <= 1+1e-10) || (!s.real() && v.real()) ||
                    (!s.imag() && v.imag())) return false;
                if (i == j && std::is_same_v<Real,double> && std::abs(s)<1e-6) return false;
                if (i < j) {
                    auto other = out[j*n+i];
                    auto [lo,hi] = std::minmax(ports[i].ohms,ports[j].ohms);
                    const auto floor = 8*std::numeric_limits<long double>::epsilon() *
                                       std::sqrt(static_cast<long double>(lo)/hi);
                    double tol = 1e-8*std::max(std::abs(s),std::abs(other));
                    if (wide_range && std::abs(s-other) > tol) {
                        if (std::is_same_v<Real,double>) return false;
                        unresolved = true;
                    } else if (std::abs(s-other) > floor + tol) return false;
                }
                power += std::norm(s);
                out[i*n+j] = s;
            }
            if (power > 1+1e-10L) return false;
        }
        stats.worst_backward_error = std::max(stats.worst_backward_error,worst);
        return true;
    }
};
} // namespace

bool rc_waves(const Circuit& c, const vector<WavePort>& ports, const Vec& hz,
              vector<vector<Phasor>>& points, Stats& stats) {
    Network network;
    if (!network.build(c,ports)) return false;
    for (double f : hz) {
        double omega = 2*std::numbers::pi*f;
        if (!(omega > 0) || !std::isfinite(omega)) return false;
        auto& row = points.emplace_back();
        if (Waves<double>(network).solve(ports,omega,row,stats)) continue;
#if defined(__SIZEOF_FLOAT128__) || LDBL_MANT_DIG >= 113
        // AArch64 Linux uses binary128 long double. GCC there need
        // not expose a separate __float128 type.
#if LDBL_MANT_DIG >= 113
        using Wide = long double;
#else
        using Wide = __float128;
#endif
        Waves<Wide> wide(network);
        bool solved = wide.solve(ports,omega,row,stats);
        if (solved && !wide.unresolved) continue;
        if (!wide.wide_range) return false;
        // A leak can sit below the absolute reciprocity screen yet even
        // have its sign reversed by cancellation. For pure RC networks
        // the datum is arbitrary. Try the busiest port terminals first
        // to keep return currents local. Bound the extra work even on
        // meshes with many ports.
        vector<int> count(c.nodes);
        for (auto p : ports) {
            if (p.p >= 0) ++count[p.p];
            if (p.n >= 0) ++count[p.n];
        }
        auto retry = [&] {
            auto it = std::max_element(count.begin(),count.end());
            if (it == count.end() || *it == 0) return false;
            int ref = int(it-count.begin());
            *it = 0;
            auto shifted = ports;
            for (auto& port : shifted) {
                port.p = rebase(port.p,ref);
                port.n = rebase(port.n,ref);
            }
            Network local;
            if (!local.build(c,shifted,ref)) return false;
            Waves<Wide> attempt(local);
            return attempt.solve(shifted,omega,row,stats) && !attempt.unresolved;
        };
        bool resolved = false;
        for (int k=0; k<4 && !resolved; ++k) resolved = retry();
        if (resolved) continue;
        if (!wide.unresolved) return false;
        throw Error("E_RESIDUAL","Cannot resolve weak reciprocal transmission at " +
                    std::to_string(f) + " Hz after changing the AC reference node.");
#endif
        return false;
    }
    stats.method = "ac-waves-mesh";
    return true;
}

} // namespace mirch
