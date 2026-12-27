#pragma once

#include "mirch.hpp"

#include <cfenv>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <numeric>
#include <sstream>

namespace mirch::faults {
using Clock = std::chrono::steady_clock;

inline void check_arithmetic() {
#ifdef __FAST_MATH__
    throw Error("E_FAULT_FP", "fault bounds require a build without fast math");
#endif
    if (!std::numeric_limits<long double>::is_iec559 ||
        std::numeric_limits<long double>::max_exponent < 4096 ||
        std::fegetround() != FE_TONEAREST || std::nextafter(0.L,1.L) == 0)
        throw Error("E_FAULT_FP", "fault bounds require extended IEEE arithmetic rounded to nearest");
}

// Enclose arithmetic on the parsed binary64 component values. Round one
// adjacent long-double step outward after each operation. The LU does not
// need directed rounding, since we bound its errors from physical KCL.
using Real = long double;
inline Real up(Real x) { return std::nextafter(x, Real(infinity)); }
inline Real down(Real x) { return std::nextafter(x, -Real(infinity)); }
struct Band {
    Real lo, hi;
    Band(Real x = 0) : lo(x), hi(x) {}
    Band(Real l, Real h) : lo(l), hi(h) {}
    Real mid() const { return std::midpoint(lo, hi); }
    Real mag() const { return std::max(std::abs(lo), std::abs(hi)); }
    Real floor() const { return std::max({lo, -hi, Real(0)}); }
    Band widen(Real e) const {
        return e == 0 ? *this : Band(down(lo-e), up(hi+e));
    }
};
inline Band operator+(Band a, Band b) {
    if (a.lo == 0 && a.hi == 0) return b;
    if (b.lo == 0 && b.hi == 0) return a;
    return {down(a.lo+b.lo), up(a.hi+b.hi)};
}
inline Band operator-(Band a, Band b) {
    if (a.lo == a.hi && a.lo == b.lo && b.lo == b.hi) return 0;
    return a + Band(-b.hi, -b.lo);
}
inline Band operator*(Band a, Band b) {
    if (a.mag() == 0 || b.mag() == 0) return 0;
    auto [l,h] = std::minmax({a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi});
    return {down(l), up(h)};
}
inline Band operator/(Band a, Real positive) {
    if (a.mag() == 0) return 0;
    return {down(a.lo/positive), up(a.hi/positive)};
}
inline void finite(Real x) {
    if (!std::isfinite(x) || !std::isfinite(double(x)))
        throw Error("E_FAULT_RANGE", "nonfinite or out-of-range fault result. Check resistance ratios");
}
// Ground is component 0. Each ideal voltage source tree contributes one
// free potential, plus the known terminal offsets from its root.
struct Port {
    int p, n;
    Band offset;
    Band drop(const Vec& x) const { return Band(get(x,p-1)) - Band(get(x,n-1)); }
};
struct Edge : Port {
    const Device& d;
    double r;
    Real alternate = infinity; // upward bound on resistance with this edge removed
    int other(int i) const { return i == p ? n : p; }
};

struct Graph {
    vector<Edge> edges;
    vector<vector<int>> adj;
    vector<Band> injection;
    vector<Real> conductance;
    Port probe{};
    vector<Port> nodes;
    vector<Real> length;
    explicit Graph(const Circuit& c) {
        if (c.opt.analysis != Analysis::Op || !c.cascades.empty() ||
            c.queries.size() != 1 || c.queries[0].current || c.queries[0].metric != Metric::Value)
            throw Error("E_FAULT_DECK", "use an operating point and one voltage measurement. Select it with --observe NAME");
        struct Link { int node, edge; double offset; };
        vector<vector<Link>> fixed(c.nodes+1);
        int id = 0;
        for (const auto& d : c.devices) {
            if (d.kind == Kind::R || d.kind == Kind::C || d.kind == Kind::I) continue;
            if (d.kind != Kind::V && d.kind != Kind::L)
                throw Error("E_FAULT_DEVICE", d.origin+" "+d.name+" requires a passive RLC, V, I circuit");
            int p = d.pin[0]+1, n = d.pin[1]+1;
            double voltage = d.kind == Kind::V ? d.source.at(0, d.value) : 0;
            fixed[n].push_back({p,id,voltage});
            fixed[p].push_back({n,id,-voltage});
            ++id;
        }
        vector<int> group(c.nodes+1,-1), parent(c.nodes+1,-1), queue;
        vector<Band> offset(c.nodes+1);
        int count = 0;
        for (int root = 0; root <= c.nodes; ++root) {
            if (group[root] >= 0) continue;
            group[root] = count++;
            queue.assign(1, root);
            for (size_t i = 0; i < queue.size(); ++i) {
                int u = queue[i];
                for (auto [v,e,dv] : fixed[u]) {
                    if (parent[u] == e) continue;
                    if (group[v] >= 0)
                        throw Error("E_FAULT_SOURCE", "ideal voltage constraints form a loop");
                    group[v] = group[u];
                    offset[v] = offset[u] + dv;
                    parent[v] = e;
                    queue.push_back(v);
                }
            }
        }
        auto port = [&](int p, int n) {
            return Port{group[p+1], group[n+1], offset[p+1]-offset[n+1]};
        };
        probe = port(c.queries.front().index, c.queries.front().negative);
        nodes.reserve(c.nodes+1);
        for (int i = -1; i < c.nodes; ++i) nodes.push_back(port(i,-1));
        adj.resize(count);
        injection.resize(count);
        conductance.resize(count);
        for (const auto& d : c.devices) {
            if (d.kind != Kind::I && d.kind != Kind::R) continue;
            Port t = port(d.pin[0], d.pin[1]);
            if (d.kind == Kind::I) {
                if (t.p == t.n) continue;
                double i = d.source.at(0, d.value);
                injection[t.p] = injection[t.p] - i;
                injection[t.n] = injection[t.n] + i;
            } else {
                if (!(d.value > 0) || !std::isfinite(1/d.value))
                    throw Error("E_FAULT_RANGE", d.name+" needs a finite positive resistance and conductance");
                if (t.p != t.n) {
                    adj[t.p].push_back(int(edges.size()));
                    adj[t.n].push_back(int(edges.size()));
                    for (int p : {t.p,t.n})
                        conductance[p] = up(conductance[p]+up(Real(1)/d.value));
                }
                edges.push_back({t,d,d.value});
            }
        }
    }

    // Every non-tree edge gives a bypass to each tree edge on its
    // fundamental cycle. Compress a marked child's parent link, so a
    // tree edge is processed once even if many paths overlap. Exactly
    // the unmarked edges are bridges. Root path lengths may overcount
    // shared segments, which is conservative for screening.
    void bypasses() {
        vector<int> parent(adj.size(), -1), depth(adj.size()), queue{0};
        length.assign(adj.size(),0);
        vector<bool> tree(edges.size());
        parent[0] = 0;
        for (size_t k = 0; k < queue.size(); ++k) {
            int u = queue[k];
            for (int e : adj[u]) {
                int v = edges[e].other(u);
                if (parent[v] >= 0) continue;
                parent[v] = e;
                depth[v] = depth[u]+1;
                tree[e] = true;
                length[v] = up(length[u] + edges[e].r);
                queue.push_back(v);
            }
        }
        if (queue.size() != adj.size())
            throw Error("E_FAULT_FLOAT", "nominal network has a component without a resistive path to ground");
        vector<int> next(adj.size()), cycles;
        std::iota(next.begin(), next.end(), 0);
        auto top = [&](int i) {
            while (next[i] != i) i = next[i] = next[next[i]];
            return i;
        };
        for (int i = 0; i < int(edges.size()); ++i) {
            if (tree[i]) continue;
            auto& e = edges[i];
            if (e.p == e.n) { e.alternate = 0; continue; }
            e.alternate = up(length[e.p]+length[e.n]);
            cycles.push_back(i);
        }
        auto weight = [&](int i) { return up(edges[i].alternate+edges[i].r); };
        std::sort(cycles.begin(), cycles.end(), [&](int a, int b) { return weight(a)<weight(b); });
        for (int i : cycles) {
            int u = top(edges[i].p), v = top(edges[i].n);
            while (u != v) {
                if (depth[u] < depth[v]) std::swap(u,v);
                Edge& e = edges[parent[u]];
                e.alternate = up(weight(i) - e.r);
                int ancestor = top(e.other(u));
                next[u] = ancestor;
                u = ancestor;
            }
        }
    }

    // A bounded search for edge-disjoint local paths. Ignoring longer
    // alternatives can increase the work, never exclude a real winner.
    void tighten(int id, vector<int>& used) {
        auto& target = edges[id];
        if (target.p == target.n || !std::isfinite(target.alternate)) return;
        int p = target.p, q = target.n;
        if (adj[p].size() > adj[q].size()) std::swap(p,q);
        Real g = 0;
        auto visit = [&](auto&& self, int u, Real path, int depth) -> bool {
            int budget = 16;
            for (int j : adj[u]) {
                if (!budget--) break;
                if (j == id || used[j] == id) continue;
                const auto& e = edges[j];
                int v = e.other(u);
                if (v == p) continue;
                Real r = up(path + e.r);
                if (v == q || (depth < 2 && self(self, v, r, depth+1))) {
                    used[j] = id;
                    if (v == q) g = down(g + down(1/r));
                    if (depth > 0) return true;
                }
            }
            return false;
        };
        visit(visit,p,0,0);
        if (g > 0) target.alternate = std::min(target.alternate, up(1/g));
    }
};

struct Solution {
    Vec x;
    Real error; // 1-norm of the physical KCL residual in amperes
};

struct Solver {
    const Graph& g;
    Stats& stats;
    Linear linear;
    Entries matrix;
    int edit;
    double replacement;
    double resistance(int j) const { return j == edit ? replacement : g.edges[j].r; }
    Solver(const Graph& graph, Stats& s, int changed = -1, double r = 0)
        : g(graph), stats(s), edit(changed), replacement(r) {
        matrix.reserve(4*g.edges.size());
        for (int j = 0; j < int(g.edges.size()); ++j) {
            const auto& e = g.edges[j];
            if (e.p == e.n || !resistance(j)) continue;
            double y = 1/resistance(j);
            for (int i : {e.p, e.n}) {
                if (!i) continue;
                matrix.push_back({i-1,i-1,y});
                if (int k = e.other(i)) matrix.push_back({i-1,k-1,-y});
            }
        }
    }
    // A null test port requests the physical forward solution. A port
    // requests one unit ampere in the source-suppressed network.
    Solution solve(const Port* test = nullptr) { return balance(test, nullptr); }
    Solution audit(Vec x) { return balance(nullptr, &x); }

private:
    Solution balance(const Port* test, Vec* trial) {
        vector<Band> currents(g.adj.size());
        if (test) {
            currents[test->p] = currents[test->p] + 1;
            currents[test->n] = currents[test->n] - 1;
        } else {
            currents = g.injection;
            for (int j = 0; j < int(g.edges.size()); ++j) {
                const auto& e = g.edges[j];
                if (e.p == e.n || !resistance(j) || !e.offset.mag()) continue;
                Band dc = e.offset/resistance(j);
                currents[e.p] = currents[e.p] - dc;
                currents[e.n] = currents[e.n] + dc;
            }
        }
        Vec x;
        if (trial) {
            x = std::move(*trial);
        } else {
            x.resize(currents.size()-1);
            for (size_t i = 1; i < currents.size(); ++i) x[i-1] = double(currents[i].mid());
            if (!x.empty()) linear.solve(matrix, x, stats);
        }
        for (int j = 0; j < int(g.edges.size()); ++j) {
            const auto& e = g.edges[j];
            if (e.p == e.n || !resistance(j)) continue;
            Band i = e.drop(x)/resistance(j);
            currents[e.p] = currents[e.p] - i;
            currents[e.n] = currents[e.n] + i;
        }
        Real error = 0;
        for (size_t j = 1; j < currents.size(); ++j)
            if (Real e = currents[j].mag()) error = up(error+e);
        finite(error);
        return {std::move(x), error};
    }

public:
    // Unit current on a port produces its effective resistance there.
    // Apply the same residual bound to the port drop itself.
    Band resistance_range(const Port& port, Vec* response = nullptr) {
        auto w = solve(&port);
        auto v = port.drop(w.x);
        if (response) *response = std::move(w.x);
        if (w.error >= 1 || v.hi < 0) return {0, infinity};
        return {std::max(Real(0),down(v.lo/up(1+w.error))), up(v.hi/down(1-w.error))};
    }

    // Maximum principle: the adjoint voltage induced by a unit test
    // current lies between the two port values, including ground. Thus
    // |probe error| <= effective resistance * ||residual||_1. Applying
    // this also to the adjoint gives a bound on that resistance itself.
    Real probe_bound(const Solution& adjoint) const {
        Real r = g.probe.drop(adjoint.x).hi;
        if (adjoint.error >= 1 || r < 0)
            throw Error("E_FAULT_CONDITION", "probe resistance unresolved. Check network conditioning");
        return up(r/down(1-adjoint.error));
    }
    Band voltage(const Solution& forward, const Solution& adjoint) const {
        if (g.probe.p == g.probe.n) return g.probe.offset;
        Real bound = probe_bound(adjoint);
        return (g.probe.drop(forward.x)+g.probe.offset).widen(up(bound*forward.error));
    }
};

inline string quote(const string& str) {
    std::ostringstream out;
    out << '"';
    for (unsigned char c : str) {
        if (c == '"' || c == '\\') out << '\\' << c;
        else if (c < 32) out << "\\u00" << std::hex << std::setw(2) << std::setfill('0') << int(c);
        else out << c;
    }
    return out.str()+'"';
}
// Leave room for the caller's conversion of decimal endpoints to binary64.
inline double outward(Real x, double toward) {
    if (x == 0) return 0;
    double result = std::nextafter(double(x), toward);
    finite(result);
    return result;
}
inline string interval(Band value) {
    std::ostringstream s;
    s << std::setprecision(17) << '[' << outward(value.lo,-infinity) << ','
      << outward(value.hi,infinity) << ']';
    return s.str();
}

} // namespace mirch::faults

namespace mirch { class BoundCase; }
namespace mirch::faults {
bool wire(const BoundCase&, double limit, const vector<string>& paths, const string& to, bool scan, Clock::time_point);
bool bridge(const Circuit&, double limit, bool ground, bool scan, bool fresh, Clock::time_point);
}
