#include "analysis.hpp"
#include "settling.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace mirch {
namespace {
// Keep extra precision for differences, summing rail currents and forming RC
// products. The public measurement still has to be representable as a double.
using Real = long double;

// A small leakage branch can arrive between two equal and opposite loads.
// Retain its contribution independently of the order of the devices.
void accumulate(Real& sum, Real& correction, Real x) {
    if (x == 0) return;
    const Real next = sum+x;
    correction += std::abs(sum) >= std::abs(x) ? (sum-next)+x : (x-next)+sum;
    sum = next;
}

struct Node {
    int sign = 0, branch = -1; // ground or the orientation of an ideal voltage clamp
    double anchor = 0, smallest_r = infinity;
    Real g = 0, drive = 0, cap = 0;
    Real ic = 0, tau = 0;

    // Keep the small drop to the strongest rail separately. Subtracting
    // two rounded voltages can erase the entire current in a stiff branch.
    Real dc(Real ref = 0) const { return (anchor - ref) + drive; }
    Real start(Real ref = 0) const { return tau ? ic - ref : dc(ref); }
};

struct Term { Real tau, amplitude; };

// x(t) = dc + sum A exp(-t/tau). Store x(0) independently for early times.
struct Signal {
    Real start = 0, dc = 0, scale = 0;
    Real start_error = 0, dc_error = 0, term_error = 0;
    vector<Term> terms;

    void close_term() {
        if (terms.empty()) return;
        terms.back().amplitude += term_error;
        term_error = 0;
        if (terms.back().amplitude == 0) terms.pop_back();
    }

    void add(Real initial, Real final, Real tau, Real drive_scale, bool one_sign = false) {
        if (one_sign) {
            start += initial;
            dc += final;
        } else {
            accumulate(start,start_error,initial);
            accumulate(dc,dc_error,final);
            // Record the scale before combining opposing loads or equal poles.
            scale += std::max(std::abs(initial),std::abs(final)) + drive_scale;
        }
        if (initial == final) return;
        if (terms.empty() || terms.back().tau != tau) {
            close_term();
            terms.push_back({tau,0});
        }
        if (one_sign) terms.back().amplitude += initial-final;
        else accumulate(terms.back().amplitude,term_error,initial-final);
    }

    void combine() {
        start += start_error;
        dc += dc_error;
        start_error = dc_error = 0;
        close_term();
        if (terms.size() < 2) return;
        std::sort(terms.begin(), terms.end(), [](Term a, Term b) { return a.tau < b.tau; });
        size_t count = 0;
        for (size_t i=0; i<terms.size();) {
            const Real tau = terms[i].tau;
            Real sum = 0, correction = 0;
            do {
                accumulate(sum,correction,terms[i++].amplitude);
            } while (i < terms.size() && terms[i].tau == tau);
            if (sum+correction != 0) terms[count++] = {tau,sum+correction};
        }
        terms.resize(count);
    }

    Real at(Real t) const {
        if (t == 0 || terms.empty()) return start;
        if (t < terms.front().tau / 2) {
            Real x = start;
            for (auto [tau, a] : terms) x += a * std::expm1(-t / tau);
            return x;
        }
        Real x = dc;
        for (auto [tau, a] : terms) x += a * std::exp(-t / tau);
        return x;
    }

    Real integral(Real from, Real width) const {
        if (width == 0) return 0;
        // For a narrow interval integrate the departure from its left endpoint.
        // Directly subtracting two areas loses the first part of a charging ramp.
        if (!terms.empty() && width < terms.front().tau / 2) {
            Real x = at(from);
            for (auto [tau, a] : terms) {
                const Real z = width / tau;
                const Real correction = z < 1e-4L
                    ? z * (-0.5L + z * (1.L/6 + z * (-1.L/24 + z / 120)))
                    : -std::expm1(-z) / z - 1;
                x += a * std::exp(-from / tau) * correction;
            }
            return x * width;
        }
        Real result = dc * width;
        for (auto [tau, a] : terms)
            result -= a * tau * std::exp(-from / tau) * std::expm1(-width / tau);
        return result;
    }

    // The exponentials ordered slowest first are positive and decreasing
    // in that order at any t>0. Summation by parts proves the derivative
    // has one sign if every prefix sum of its coefficients has that sign.
    // Round down twice to cover the quotient and running sum.
    bool monotone() const {
        const Real direction = terms.back().amplitude > 0 ? 1 : -1;
        Real lower = 0;
        for (auto it = terms.rbegin(); it != terms.rend(); ++it) {
            const Real term = direction * it->amplitude / it->tau;
            lower = std::nextafter(lower + std::nextafter(term,-Real(infinity)), -Real(infinity));
            if (!(lower > 0)) return false;
        }
        return true;
    }

    // Return the only possible interior extremum, or request a general search.
    bool turning_point(Real& turn) const {
        turn = 0;
        if (terms.size() < 2) return true;
        auto [fast, a] = terms.front();
        auto [slow, b] = terms.back();
        if (terms.size() > 2) {
            return std::all_of(terms.begin(), terms.end(), [a](Term p) {
                return (p.amplitude > 0) == (a > 0);
            }) || monotone();
        }
        if ((a > 0) != (b > 0)) {
            const Real ratio = -(a * slow) / (b * fast);
            if (ratio > 1) turn = std::log(ratio) * fast * slow / (slow - fast);
        }
        return true;
    }

    Real crossing(Real level, bool rise, Real turn, Real stop) const {
        if (terms.empty()) return infinity;
        if (terms.size() == 1) {
            // The initial point has no incoming edge. The steady voltage is
            // approached asymptotically, even when a late sample rounds to it.
            if (rise ? !(start < level && level < dc) : !(start > level && level > dc))
                return infinity;
            const Real tau = terms.front().tau;
            const Real f = (level - start) / (dc - start);
            return f < 0.5L ? -tau * std::log1p(-f) : tau * std::log((dc - start) / (dc - level));
        }
        auto [slow, b] = terms.back();
        if (level == dc) {
            if (terms.size() != 2 || rise != (b > 0)) return infinity;
            auto [fast, a] = terms.front();
            const Real ratio = -a / b;
            return ratio > 1 ? std::log(ratio) * fast * slow / (slow - fast) : infinity;
        }

        // The last arc has derivative opposite to the slowest coefficient.
        // Each direction occurs on at most one arc. Only refine that arc.
        const bool last = rise == (b < 0);
        if (!last && turn == 0) return infinity;
        Real lo = last ? turn : 0, hi = last ? stop : std::min(stop, turn);
        if (!(lo < hi)) return infinity;
        const auto reached = [&](Real t) { return rise ? at(t) >= level : at(t) <= level; };
        if (reached(lo) || !reached(hi)) return infinity;
        while (true) {
            const Real mid = std::midpoint(lo, hi);
            if (mid == lo || mid == hi) return hi;
            if (reached(mid)) hi = mid;
            else lo = mid;
        }
    }

    // Keep every other query on its existing path even if this sum is
    // too large to isolate or its sign is ambiguous. A time grid cannot
    // settle the sign of a vanishing exponential tail.
    bool mixed(const Query& q, Result& result) const {
        const bool edge = q.metric == Metric::Rise || q.metric == Metric::Fall;
        if (!edge && q.metric != Metric::Min && q.metric != Metric::Max) return false;
        auto uncertain = [&]() {
            result = {unit(q),0,edge ? "uncertain_crossing" : "uncertain_extremum"};
            return true;
        };
        if (terms.size() > 128 || !std::isfinite(double(dc))) return uncertain();
        if (edge && double(dc) == q.level && dc != q.level) return uncertain();
        Vec coeff, rate;
        for (auto [tau, a] : terms) {
            const double r = 1/tau;
            if (!std::isnormal(r) || !std::isnormal(double(a)) ||
                (!rate.empty() && r >= rate.back())) return uncertain();
            coeff.push_back(double(a));
            rate.push_back(r);
        }
        return modes(q,double(dc),coeff,rate,result) || uncertain();
    }

    bool measure(const Query& q, double stop, Result& result) const {
        if (q.metric == Metric::Settled) {
            double entry = infinity;
            if (terms.size() == 1) {
                const bool rise = terms.front().amplitude < 0;
                entry = crossing(rise ? q.lower : q.upper,rise,0,stop);
            }
            return settle_suffix(q,result,scale,infinity,[&](const Query& probe, Result& r) {
                return measure(probe,stop,r);
            },entry);
        }
        result.unit = unit(q);
        if (q.metric == Metric::Value) {
            result.value = at(q.at);
        } else if (q.metric == Metric::Integral) {
            result.value = integral(q.from, Real(q.to) - q.from);
        } else {
            Real turn;
            if (!turning_point(turn)) return mixed(q,result);
            if (q.metric == Metric::Rise || q.metric == Metric::Fall) {
                const double t = crossing(q.level, q.metric == Metric::Rise, turn, stop);
                if (q.count == 1 && t >= q.from && t <= q.to && std::isfinite(t))
                    result.value = t;
                else
                    result.status = "no_crossing_in_window";
            } else if (q.metric == Metric::Min || q.metric == Metric::Max) {
                auto best = [&](Real a, Real b) { return q.metric == Metric::Max ? std::max(a,b) : std::min(a,b); };
                Real value = best(at(q.from), at(q.to));
                if (q.from < turn && turn < q.to) value = best(value, at(turn));
                result.value = value;
            } else return false;
        }
        return std::isfinite(result.value);
    }
};
} // namespace

bool exact_rc(const Circuit& c, Results& results, Stats& stats) {
    if (c.opt.analysis != Analysis::Tran) return false;
    // Identify the fixed rails before eliminating any resistors. A floating
    // source, a voltage loop or any unrecognized device needs general MNA.
    // Certify device types before allocating any per-node storage.
    vector<const Device*> rails;
    bool passive = true;
    for (const auto& d : c.devices) {
        if (d.kind == Kind::R || d.kind == Kind::C) {
            if (!(d.value > 0)) return false;
            if (c.opt.given && d.kind == Kind::C && d.ic != 0) passive = false;
        } else if (d.kind == Kind::V || d.kind == Kind::I) {
            if (d.source.wave != Wave::DC) return false;
            if (d.kind == Kind::I) { passive = false; continue; }
            int p = d.pin[0], n = d.pin[1];
            if ((p < 0) == (n < 0)) return false;
            rails.push_back(&d);
        } else return false;
    }
    vector<Node> nodes(c.nodes + 1); // node -1 is ground
    nodes[0].sign = 1;
    auto node = [&](int i) -> Node& { return nodes[i + 1]; };
    for (const auto* d : rails) {
        int p = d->pin[0], n = d->pin[1];
        Node& rail = node(std::max(p, n));
        if (rail.sign) return false;
        rail.sign = p >= 0 ? 1 : -1;
        rail.anchor = rail.sign * d->value;
        rail.branch = d->branch;
    }

    // A fanout with one rail per load has no nonzero KCL injections.
    // Allocate compensation and scale only when a sum actually exists.
    struct Drive { Real correction = 0, scale = 0; };
    vector<Drive> drives;
    auto inject = [&](Node& x, Real i) {
        if (i == 0) return;
        if (drives.empty()) drives.resize(nodes.size());
        auto& d = drives[&x-nodes.data()];
        accumulate(x.drive,d.correction,i);
        d.scale += std::abs(i);
    };
    auto scale = [&](const Node& x) {
        return drives.empty() ? Real(0) : drives[&x-nodes.data()].scale;
    };

    // A free node obeys C dv/dt + G v = drive. Multiple parallel
    // capacitors are allowed only if every imposed voltage agrees.
    for (const auto& d : c.devices) {
        Node& p = node(d.pin[0]);
        Node& n = node(d.pin[1]);
        if (d.kind == Kind::I) {
            if (!p.sign) inject(p,-d.value);
            if (!n.sign) inject(n,d.value);
        } else if (d.kind == Kind::R) {
            if (!p.sign && !n.sign) return false;
            Node& free = p.sign ? n : p;
            if (free.sign) continue;
            const Real g = 1.L / d.value;
            const double v = p.sign ? p.anchor : n.anchor;
            if (d.value < free.smallest_r) {
                if (free.g) inject(free,free.g * (Real(free.anchor) - v));
                free.anchor = v;
                free.smallest_r = d.value;
            }
            free.g += g;
            if (v != free.anchor) inject(free,g * (Real(v) - free.anchor));
        } else if (d.kind == Kind::C) {
            if (d.pin[0] >= 0 && d.pin[1] >= 0) return false;
            Node& free = d.pin[0] >= 0 ? p : n;
            if (free.sign) return false;
            const Real initial = d.pin[0] >= 0 ? d.ic : -d.ic;
            if (c.opt.given && free.cap && free.ic != initial) return false;
            free.ic = initial;
            free.cap += d.value;
        }
    }
    for (Node& x : nodes) {
        if (x.sign) continue;
        if (!(x.g > 0)) return false;
        if (!drives.empty()) {
            auto& d = drives[&x-nodes.data()];
            x.drive += d.correction;
            d.scale /= x.g;
        }
        x.drive /= x.g;
        if (c.opt.given) x.tau = x.cap / x.g;
        if (!std::isfinite(double(x.dc())) || !std::isfinite(double(x.start()))) return false;
    }

    // i(V) enters the source's positive pin. Assemble its KCL once across
    // the fanout, retaining only the distinct poles on each source.
    vector<Signal> currents;
    if (std::any_of(c.queries.begin(), c.queries.end(), [](const Query& q) { return q.current; })) {
        currents.resize(c.size() - c.nodes);
        // One source and discharged passive loads give like-signed
        // currents at both endpoints and like-signed exponential terms.
        // A settling question always needs the pre-cancellation scale.
        const bool one_sign = passive && rails.size() == 1 &&
            std::none_of(c.queries.begin(),c.queries.end(),[](const Query& q) {
                return q.current && q.metric == Metric::Settled;
            });
        for (const auto& d : c.devices) {
            if (d.kind != Kind::R && d.kind != Kind::I) continue;
            for (int k : {0, 1}) {
                const Node& rail = node(d.pin[k]);
                if (rail.branch < 0) continue;
                Signal& s = currents[rail.branch - c.nodes];
                if (d.kind == Kind::I) {
                    const Real i = (k ? 1 : -1) * rail.sign * d.value;
                    s.add(i, i, 0, 0);
                } else {
                    const Node& other = node(d.pin[1-k]);
                    const Real g = Real(rail.sign) / d.value;
                    s.add(g * other.start(rail.anchor), g * other.dc(rail.anchor),
                          other.tau, std::abs(g)*scale(other), one_sign);
                }
            }
        }
        for (auto& s : currents) s.combine();
    }

    Results output(c.queries.size());
    Signal difference;
    for (size_t i = 0; i < c.queries.size(); ++i) {
        const Query& q = c.queries[i];
        if (q.current) {
            if (q.negative != -1 || q.index < c.nodes || q.index >= c.size()) return false;
            if (!currents[q.index - c.nodes].measure(q, c.opt.stop, output[i])) return false;
        } else {
            const Node& p = node(q.index);
            const Node& n = node(q.negative);
            difference.start = difference.dc = difference.scale = 0;
            difference.terms.clear();
            const Real ref = p.anchor == n.anchor ? p.anchor : 0;
            // Superpose the rail response and its KCL correction. A drop
            // nearly cancelling the rail mismatch can disappear if we add
            // it to either absolute voltage before compensated summation.
            auto leg = [&](const Node& x, Real sign) {
                const Real rail = sign*(x.anchor-ref);
                difference.add(x.tau ? sign*(x.ic-ref) : rail,rail,x.tau,scale(x));
                if (x.drive)
                    difference.add(x.tau ? 0 : sign*x.drive,sign*x.drive,x.tau,0);
            };
            leg(p,1);
            leg(n,-1);
            difference.combine();
            if (!difference.measure(q, c.opt.stop, output[i])) return false;
        }
    }
    stats.method = "exact-rc";
    results = std::move(output);
    return true;
}
} // namespace mirch
