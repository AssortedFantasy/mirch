#include "error.hpp"
#include "tolerance_net.hpp"
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <type_traits>

namespace mirch::tolerance {
namespace {
// Prefer extended range. The proof only requires an exact embedding of
// binary64. A narrower accumulator can produce a wider enclosure or an
// explicit range error, never a silent change to the decision threshold.
using Real = std::conditional_t<(std::numeric_limits<long double>::digits > 53),
                                long double, double>;

// The certificate uses binary64 inputs exactly as read by the parser.
// Widen each primitive operation. No libm functions enter the proof other
// than nextafter, which returns the adjacent representable number.
Real up(Real x) {
    Real y = std::nextafter(x, Real(infinity));
    if (!std::isfinite(x) || !std::isfinite(y))
        throw Error("E_RANGE", "nonfinite tolerance enclosure");
    return y;
}
struct Interval {
    Real lo, hi;
    Interval(Real x = 0) : lo(x), hi(x) {}
    Interval(Real a, Real b) : lo(a), hi(b) {}
    Interval operator-() const { return {-hi, -lo}; }
    Interval operator+(Interval y) const {
        return {-up(-lo - y.lo), up(hi + y.hi)};
    }
    Interval operator-(Interval y) const { return *this + -y; }
};

Real penalty(Real r, Real delta, Interval flow, Interval drop) {
    // R = r(1 + delta) > 0. Account separately for each possible flow sign.
    Real lo = -up(-r * -up(-Real(1) - delta)), hi = up(r * up(Real(1) + delta));
    if (!(lo > 0 && lo <= hi)) throw Error("E_RANGE", "unresolved positive resistance");
    Real neg = up(drop.hi + up(-flow.lo * (flow.lo < 0 ? hi : lo)));
    Real pos = up(up(flow.hi * (flow.hi > 0 ? hi : lo)) - drop.lo);
    Real m = std::max(neg, pos);
    return up(up(m*m)/lo);
}

template<class T> bool gradual() {
    // Probe actual instructions. nextafter alone can manufacture the
    // correct bits while arithmetic flushes subnormal inputs or outputs.
    volatile T normal = std::numeric_limits<T>::min();
    volatile T half = normal / 2;
    return std::numeric_limits<T>::is_iec559 && std::numeric_limits<T>::radix == 2 &&
           half + half == normal && std::nextafter(T(0),T(1)) > 0;
}

void check_arithmetic() {
#ifdef __FAST_MATH__
    throw Error("E_FP", "rebuild tolerance certification without fast math");
#endif
    if (std::fegetround() != FE_TONEAREST || !gradual<double>() || !gradual<Real>())
        throw Error("E_FP", "certification requires IEEE round-to-nearest and gradual underflow");
}
} // namespace

Network::Network(const Circuit& c, double fraction, std::unordered_map<string,double> individual)
    : deck(c), n(c.nodes), rail(n+1), b(n+1), free_id(n+1,-1), parent(n+1,-1) {
    if (c.opt.analysis != Analysis::Op || c.queries.size() != 1 ||
        c.queries[0].current || !c.cascades.empty())
        throw Error("E_TOLERANCE", "Use an operating point and one voltage measurement. Select it with --observe NAME.");
    if (!(fraction >= 0 && fraction < 1))
        throw Error("E_TOLERANCE", "resistance fraction must lie in [0,1)");
    auto node = [&](int i) { return i < 0 ? n : i; };
    p = node(c.queries[0].index);
    q = node(c.queries[0].negative);
    vector<bool> fixed(n+1);
    fixed[n] = true;
    for (auto& d : c.devices) {
        if (d.source.wave != Wave::DC ||
            (d.kind != Kind::R && d.kind != Kind::I && d.kind != Kind::V))
            throw Error("E_TOLERANCE", d.name + " requires a DC R, I or grounded V device");
        int a = node(d.pin[0]), z = node(d.pin[1]);
        if (d.kind == Kind::V) {
            int i = std::min(a,z);
            if (std::max(a,z) != n || fixed[i])
                throw Error("E_TOLERANCE", d.name + " requires a distinct grounded voltage rail");
            fixed[i] = true;
            rail[i] = i == a ? d.value : -d.value;
        }
        if (d.kind == Kind::I) {
            b[a] -= d.value;
            b[z] += d.value;
        }
    }
    vector<vector<int>> incident(n+1);
    for (auto& d : c.devices) {
        if (d.kind != Kind::R) continue;
        int a = node(d.pin[0]), z = node(d.pin[1]);
        double tol = fraction;
        if (auto it = individual.find(d.name); it != individual.end()) {
            tol = it->second;
            if (!(tol >= 0 && tol < 1))
                throw Error("E_TOLERANCE", "invalid fraction for " + d.name);
            individual.erase(it);
        }
        if (!(d.value > 0 && std::isfinite(d.value)))
            throw Error("E_TOLERANCE", d.name + " requires positive resistance");
        int id = edges.size();
        bool active = a != z && !(fixed[a] && fixed[z]);
        edges.push_back({a,z,d.value,tol,active});
        names.push_back(d.name);
        if (active) {
            incident[a].push_back(id);
            incident[z].push_back(id);
        }
    }
    if (!individual.empty())
        throw Error("E_TOLERANCE", "unknown resistor " + individual.begin()->first);

    check_arithmetic();

    // Route all roundoff in a candidate current through a forest rooted in
    // fixed voltages. KCL is required only at free vertices.
    vector<int> queue;
    int count = 0;
    for (int i = 0; i <= n; ++i) {
        if (fixed[i]) queue.push_back(i);
        else free_id[i] = count++;
    }
    for (size_t j = 0; j < queue.size(); ++j) {
        int i = queue[j];
        for (int k : incident[i]) {
            auto& e = edges[k];
            int v = i == e.a ? e.b : e.a;
            if (fixed[v] || parent[v] >= 0) continue;
            parent[v] = k;
            order.push_back(v);
            queue.push_back(v);
        }
    }
    if (int(order.size()) != count)
        throw Error("E_SINGULAR", "a resistor component has no path to ground or a voltage rail");
}

// Exact identity with branch currents i and trial voltage v:
//   s H = s c'v + sum (u-i) (R i - drop(v)) / alpha
// when B u = b+s alpha c. Completing the square bounds each summand by
// (R u - drop(v))²/(4 alpha R). This is convex in positive R, hence the
// endpoints suffice even when every resistor can vary independently.
double Network::bound(int s, const Proof& proof, const string* fixed) const {
    const auto& v = proof.voltage;
    const auto& flow = proof.flow;
    if (!(proof.alpha > 0 && std::isfinite(proof.alpha)))
        throw Error("E_RANGE", "invalid polarization scale");
    vector<Interval> pending(n+1);
    for (auto& d : deck.devices) {
        if (d.kind != Kind::I) continue;
        if (d.pin[0] >= 0) pending[d.pin[0]] = pending[d.pin[0]] - d.value;
        if (d.pin[1] >= 0) pending[d.pin[1]] = pending[d.pin[1]] + d.value;
    }
    pending[p] = pending[p] + s*proof.alpha;
    pending[q] = pending[q] - s*proof.alpha;
    Real sum = 0;
    auto account = [&](int k, Interval u) {
        const auto& e = edges[k];
        Interval drop = Interval(v[e.a]) - v[e.b];
        Real error = fixed && (*fixed)[k] != '?' ? penalty(e.r, (*fixed)[k] == '+' ? e.tol : -e.tol, u, drop)
                           : std::max(penalty(e.r,-e.tol,u,drop), penalty(e.r,e.tol,u,drop));
        sum = up(sum + error);
    };
    for (int k = 0; k < int(edges.size()); ++k) {
        const auto& e = edges[k];
        if (!e.active || parent[e.a] == k || parent[e.b] == k) continue;
        pending[e.a] = pending[e.a] - flow[k];
        pending[e.b] = pending[e.b] + flow[k];
        account(k, flow[k]);
    }
    for (auto i = order.rbegin(); i != order.rend(); ++i) {
        int k = parent[*i];
        const auto& e = edges[k];
        int next = e.a == *i ? e.b : e.a;
        account(k, e.a == *i ? pending[*i] : -pending[*i]);
        pending[next] = pending[next] + pending[*i];
    }
    Real base = up(Real(s)*v[p] - Real(s)*v[q]);
    // This factor is an exact binary shift unless it overflows. An
    // infinite denominator would silently zero the entire correction.
    Real denominator = Real(4)*proof.alpha;
    if (!std::isfinite(denominator)) throw Error("E_RANGE", "polarization scale overflow");
    Real upper = up(base + up(sum/denominator));
    if (!(std::abs(upper) < std::numeric_limits<double>::max()))
        throw Error("E_RANGE", "certificate exceeds binary64 range");
    // One additional ulp also covers the round-tripped JSON decimal.
    return std::nextafter(double(upper), infinity);
}

// KCL mismatch in amperes for a trial center voltage. Rails carry the fixed
// physical biases in a forward solve and zero bias in the adjoint solve.
double Network::residual(const Vec& v, const Vec& d, bool adjoint) const {
    vector<Interval> r(n+1);
    if (adjoint) {
        r[p] = r[p] + 1;
        r[q] = r[q] - 1;
    } else {
        for (auto& dev : deck.devices) {
            if (dev.kind != Kind::I) continue;
            if (dev.pin[0] >= 0) r[dev.pin[0]] = r[dev.pin[0]] - dev.value;
            if (dev.pin[1] >= 0) r[dev.pin[1]] = r[dev.pin[1]] + dev.value;
        }
    }
    for (size_t k = 0; k < edges.size(); ++k) {
        auto& e = edges[k];
        if (!e.active) continue;
        auto voltage = Interval(v[e.a]) - v[e.b];
        Real low = -up(-e.r * -up(-Real(1) - d[k])), high = up(e.r * up(Real(1) + d[k]));
        if (!(low > 0 && high >= low)) throw Error("E_RANGE", "invalid center resistance");
        Interval flow{-up(-voltage.lo / (voltage.lo >= 0 ? high : low)),
                       up(voltage.hi / (voltage.hi >= 0 ? low : high))};
        r[e.a] = r[e.a] - flow;
        r[e.b] = r[e.b] + flow;
    }
    Real total = 0;
    for (int i : order) total = up(total + std::max(-r[i].lo, r[i].hi));
    return std::nextafter(double(total), infinity);
}
} // namespace mirch::tolerance
