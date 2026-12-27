#include "analysis.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>

namespace mirch {
namespace {
using Real = long double;

struct Link {
    int first = -1, second = -1;
    bool cap = false;
    bool add(int other) {
        if (first == -1) first = other;
        else if (second == -1) second = other;
        else return false;
        return true;
    }
};

struct Chain {
    vector<int> position;
    int n = 0, rail = -1;
    Real resistance = 0, capacitance = 0, voltage = 0, sign = 0;

    // One grounded source, n equal series resistors and one equal grounded
    // capacitor per free node. No assumptions about names or declaration order.
    bool match(const Circuit& c) {
        n = c.nodes - 1;
        if (n < 2 || c.devices.size() != 2u * n + 1) return false;
        vector<Link> link(c.nodes);
        for (const auto& d : c.devices) {
            int a = d.pin[0], b = d.pin[1], p = std::max(a,b);
            if (a == b) return false;
            if (d.kind == Kind::R) {
                if (a < 0 || b < 0 || !(d.value > 0)) return false;
                if (resistance && d.value != resistance) return false;
                resistance = d.value;
                if (!link[a].add(b) || !link[b].add(a)) return false;
            } else if (d.kind == Kind::C) {
                if (std::min(a,b) >= 0 || link[p].cap || !(d.value > 0) || d.ic != 0)
                    return false;
                if (capacitance && d.value != capacitance) return false;
                capacitance = d.value;
                link[p].cap = true;
            } else if (d.kind == Kind::V) {
                if (rail >= 0 || std::min(a,b) >= 0 || d.source.wave != Wave::DC)
                    return false;
                rail = p;
                sign = a < 0 ? -1 : 1;
                voltage = sign*d.value;
            } else return false;
        }
        if (rail < 0 || link[rail].cap || link[rail].second >= 0) return false;
        position.assign(c.nodes, -1);
        int p = rail, prev = -1;
        for (int i = 0; i <= n; ++i) {
            if (p < 0 || position[p] >= 0 || (i && !link[p].cap)) return false;
            position[p] = i;
            int next = link[p].first == prev ? link[p].second : link[p].first;
            prev = p;
            p = next;
        }
        return p == -1;
    }
};

struct Pole { Real rate, weight; };

// For the path Laplacian with a fixed input and an open far end, theta_k
// = (2k+1) pi/(2n+1). The projection of the initial all-ones deficit onto
// sin(i theta_k) is 2 cot(theta_k/2)/(2n+1). Rail current uses the first
// drop with the SPICE probe sign. Build only poles reached by evaluation.
struct Response {
    const Chain& chain;
    int a, b;
    Real scale, start, steady;
    vector<Pole> poles;

    Response(const Chain& c, const Query& q) : chain(c) {
        a = q.current ? 1 : (q.index < 0 ? -1 : c.position[q.index]);
        b = q.current ? 0 : (q.negative < 0 ? -1 : c.position[q.negative]);
        scale = q.current ? c.voltage*c.sign/c.resistance : c.voltage;
        start = scale*((a == 0) - (b == 0));
        steady = scale*((a >= 0) - (b >= 0));
    }

    Pole pole(int k) {
        if (k == int(poles.size())) {
            const Real denominator = 2.L*chain.n + 1;
            Real theta = std::numbers::pi_v<Real> * (2.L*k + 1) / denominator;
            Real s = std::sin(theta/2), c = std::cos(theta/2);
            auto basis = [&](int i) -> Real {
                if (i <= 0) return 0;
                if (i == chain.n) return k % 2 ? -c : c;
                // Reduce before multiplying by pi, even at a distant tap.
                long long phase = (2LL*k + 1)*i % (4LL*chain.n + 2);
                return std::sin(std::numbers::pi_v<Real> * phase / denominator);
            };
            poles.push_back({4*s*s / (chain.resistance*chain.capacitance),
                             scale * (basis(b) - basis(a)) * (2*c/(s*denominator))});
        }
        return poles[k];
    }

    // width == 0 requests a point value. Otherwise integrate from t to t+width.
    Real value(Real t, Real width = 0) {
        if ((!t && !width) || (a <= 0 && b <= 0) || a == b)
            return width ? start*width : start;
        // Use the exactly known initial value for early samples, avoiding
        // cancellation of the constant and the sum of all modal weights.
        bool early = (t + width) < chain.resistance*chain.capacitance/8;
        Real sum = early ? start : steady;
        if (width) sum *= width;
        for (int k = 0; k < chain.n; ++k) {
            auto [rate, weight] = pole(k);
            Real decay = std::exp(-rate*t);
            if (decay == 0) break; // rates are increasing
            if (early) {
                Real delta = std::expm1(-rate*t);
                if (width) {
                    Real z = rate*width;
                    Real correction = z < 1e-4L
                        ? z*(-0.5L + z*(1.L/6 + z*(-1.L/24 + z/120)))
                        : -std::expm1(-z)/z - 1;
                    delta = width * (delta + decay*correction);
                }
                sum += weight*delta;
            } else {
                Real term = weight*decay;
                if (width) term *= -std::expm1(-rate*width)/rate;
                sum += term;
            }
        }
        return sum;
    }

    bool measure(const Query& q, Result& r) {
        r = Result{unit(q)};
        if (q.metric == Metric::Value) r.value = value(q.at);
        else if (q.metric == Metric::Integral) {
            if (q.to > q.from) r.value = value(q.from, Real(q.to)-q.from);
        } else {
            // A nonnegative step has a nonnegative derivative at every node
            // (the state matrix is Metzler). Two tap differences need not.
            if (a > 0 && b > 0 && a != b) return false;
            bool rising = steady > start;
            if (q.metric == Metric::Min || q.metric == Metric::Max) {
                r.value = value((q.metric == Metric::Max) == rising ? q.to : q.from);
            } else if (q.metric == Metric::Rise || q.metric == Metric::Fall) {
                r.status = "no_crossing_in_window";
                if (q.count != 1 || rising != (q.metric == Metric::Rise) ||
                    q.level <= std::min(start,steady) || q.level >= std::max(start,steady))
                    return true;
                const Real guard = 1024 * std::numeric_limits<Real>::epsilon() * std::abs(scale);
                if (std::abs(start - q.level) <= guard || std::abs(steady - q.level) <= guard)
                    return false;
                Real lo = 0, hi = q.to;
                auto reached = [&](Real t) {
                    Real y = value(t);
                    return rising ? y >= q.level : y <= q.level;
                };
                if (!reached(hi)) return true;
                for (int j = 0; j < 256; ++j) {
                    Real mid = std::midpoint(lo, hi);
                    if (double(lo) == double(hi) || mid == lo || mid == hi) {
                        if (double(mid) >= q.from) {
                            r.status = "ok";
                            r.value = double(mid);
                        }
                        return true;
                    }
                    if (reached(mid)) hi = mid;
                    else lo = mid;
                }
                return false;
            } else return false;
        }
        return std::isfinite(r.value);
    }
};
} // namespace

bool ladder(const Circuit& c, Results& results, Stats& stats) {
    Chain chain;
    if (!chain.match(c)) return false;
    Real tau = chain.resistance * chain.capacitance;
    if (!(tau > 0) || !std::isfinite(tau) || !std::isfinite(4/tau) ||
        !std::isfinite(chain.voltage/chain.resistance)) return false;
    Results answer(c.queries.size());
    for (size_t i = 0; i < c.queries.size(); ++i)
        if (!Response(chain, c.queries[i]).measure(c.queries[i], answer[i])) return false;
    results = std::move(answer);
    stats.method = "ladder-rc";
    return true;
}
} // namespace mirch
