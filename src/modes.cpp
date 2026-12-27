#include "analysis.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace mirch {
namespace {
using Real = long double;
struct Term { Real rate, amplitude; };
using Series = vector<Term>;

// A zero of an exponential sum can be arbitrarily far from the next one.
// Divide by its slowest exponential (strictly positive), then differentiate.
// This removes one term. Recursively isolating the derivative's roots gives
// monotone intervals, including ones with a pulse hidden between the endpoints.
// We only need turning points, so a derivative zero without a sign change is
// harmless. Work in long double and bail out on ambiguous threshold tests.
struct Unresolved {};
struct Search {
    int work = 200000;
    Real eval(const Series& terms, Real t) {
        work -= int(terms.size());
        if (work < 0) throw Unresolved{};
        Real y = 0;
        for (auto [r, a] : terms)
            y += r == 0 ? a : a * std::exp(-r*t);
        if (!std::isfinite(y)) throw Unresolved{};
        return y;
    }

    Real root(const Series& f, Real level, Real left, Real right, bool rising) {
        for (int j = 0; j < 256; ++j) {
            Real mid = std::midpoint(left, right);
            if (double(left) == double(right) || mid == left || mid == right) return mid;
            Real v = eval(f, mid);
            if (v == level) return mid;
            if ((v < level) == rising) left = mid;
            else right = mid;
        }
        throw Unresolved{};
    }

    vector<Real> turns(const Series& f, Real a, Real b) {
        Series d;
        Real scale = 0;
        bool up = false, down = false;
        for (auto [rate, amp] : f) {
            if (!rate) continue;
            // Keep absolute rates until the new slowest rate is known.
            Real weight = -rate * amp;
            if (!std::isfinite(weight) || !weight) throw Unresolved{};
            scale = std::max(scale, std::abs(weight));
            up |= weight > 0;
            down |= weight < 0;
            d.push_back({rate, weight});
        }
        if (!up || !down || a == b) return {};
        Real base = d.front().rate;
        for (auto& term : d) {
            term.rate -= base;
            term.amplitude /= scale;
            if (!term.amplitude) throw Unresolved{};
        }
        auto cuts = turns(d, a, b);
        cuts.push_back(b);
        vector<Real> roots;
        Real lo = a, y = eval(d, a);
        for (Real hi : cuts) {
            Real z = eval(d, hi);
            if (z == 0 && hi < b) roots.push_back(hi);
            if ((y < 0 && z > 0) || (y > 0 && z < 0))
                roots.push_back(root(d, 0, lo, hi, z > y));
            y = z;
            lo = hi;
        }
        return roots;
    }
};
} // namespace

bool modes(const Query& q, double constant, const Vec& coeff, const Vec& rate, Result& result) {
    if (coeff.size() != rate.size()) return false;
    if (coeff.size() > 128 && q.metric != Metric::Value && q.metric != Metric::Integral)
        return false;
    Series f{{0, constant}};
    Real norm = std::abs(constant);
    for (size_t i = 0; i < coeff.size(); ++i) {
        if (coeff[i] == 0) continue;
        norm += std::abs(coeff[i]);
        f.push_back({rate[i], coeff[i]});
    }
    std::sort(f.begin()+1, f.end(), [](auto a, auto b) { return a.rate < b.rate; });
    size_t n = 1;
    for (size_t i = 1; i < f.size(); ++i) {
        if (f[n-1].rate == f[i].rate) f[n-1].amplitude += f[i].amplitude;
        else f[n++] = f[i];
    }
    f.resize(n);
    std::erase_if(f, [](auto t) { return t.rate && t.amplitude == 0; });

    result = Result{unit(q)};
    Search search;
    const Real a = q.from, b = q.to;
    try {
        if (q.metric == Metric::Value) {
            result.value = double(search.eval(f, q.at));
        } else if (q.metric == Metric::Integral) {
            Real area = constant * (b-a);
            for (auto [r, y] : f)
                if (r) area += y * std::exp(-r*a) * -std::expm1(-r*(b-a)) / r;
            result.value = double(area);
        } else if (q.metric == Metric::Min || q.metric == Metric::Max) {
            auto times = search.turns(f, a, b);
            times.push_back(b);
            Real peak = search.eval(f, a);
            for (Real t : times) {
                Real value = search.eval(f, t);
                peak = q.metric == Metric::Min ? std::min(peak, value) : std::max(peak, value);
            }
            result.value = double(peak);
        } else if (q.metric == Metric::Rise || q.metric == Metric::Fall) {
            result.status = "no_crossing_in_window";
            if (f.size() == 1) return true;
            Real level = q.level;
            if (constant == level) {
                // Don't turn the rounded exponential tail into an edge.
                // Divide y-level by exp(-slowest*t), which is positive at
                // every finite time. This also preserves interior crossings.
                f.erase(f.begin());
                Real slowest = f.front().rate;
                norm = 0;
                for (auto& term : f) {
                    term.rate -= slowest;
                    norm += std::abs(term.amplitude);
                }
                level = 0;
            }
            // Include a crossing exactly at the left boundary by retaining
            // the preceding segment. Starting at the level isn't an edge.
            auto times = search.turns(f, 0, b);
            times.push_back(b);
            const Real guard = 128 * std::numeric_limits<double>::epsilon() * norm;
            const bool rising = q.metric == Metric::Rise;
            Real t = 0, y = search.eval(f, t);
            // A threshold within coefficient roundoff of an extremum
            // cannot be decided by switching to a coarser time grid.
            auto uncertain = [&]() {
                result.status = "uncertain_crossing";
                return true;
            };
            if (std::abs(y - level) <= guard && a == 0) return uncertain();
            int remaining = q.count;
            for (Real u : times) {
                Real z = search.eval(f, u);
                if (std::abs(z - level) <= guard && u >= a) return uncertain();
                bool hit = rising ? y < level && z > level : y > level && z < level;
                if (hit && u >= a) {
                    double crossing = double(search.root(f, level, t, u, rising));
                    if (crossing >= a && --remaining == 0) {
                        result.value = crossing;
                        result.status = "ok";
                        break;
                    }
                }
                t = u;
                y = z;
            }
        } else return false;
    } catch (const Unresolved&) {
        return false;
    }
    return std::isfinite(result.value);
}
} // namespace mirch
