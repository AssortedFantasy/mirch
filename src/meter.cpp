#include "mirch.hpp"
#include <cmath>
#include <numeric>

namespace mirch {
string unit(const Query& q) {
    switch (q.metric) {
    case Metric::Rise:
    case Metric::Fall:
    case Metric::Settled: return "s";
    case Metric::Integral: return q.current ? "C" : q.thermal ? "K*s" : "V*s";
    case Metric::Phase: return "deg";
    default: return q.current ? "A" : q.thermal ? "K" : "V";
    }
}

Meter::Meter(const Circuit& c)
    : circuit(c), last(c.queries.size()), compensation(last.size()), arrivals(last.size()) {
    results.reserve(last.size());
    for (const auto& q : c.queries) {
        Result r{unit(q)};
        if (q.metric == Metric::Rise || q.metric == Metric::Fall)
            r.status = "no_crossing_in_window";
        if (q.metric == Metric::Settled) {
            r.status = "uncertain_settling";
            settlements.emplace_back();
        }
        if (q.metric == Metric::Min) r.value = infinity;
        if (q.metric == Metric::Max) r.value = -infinity;
        results.push_back(std::move(r));
    }
}

void Meter::sample(double t, const Vec& x, const Vec* mean_currents) {
    if (!std::isfinite(t) || (time < 0 ? t != 0 : t <= time))
        throw Error("E_TRACE", "Expected accepted samples starting at zero and increasing in time.");
    segment(t,x,false,mean_currents);
}

void Meter::jump(double t, const Vec& right) {
    if (time < 0 || t != time) throw Error("E_TRACE", "Right limit without matching left sample.");
    segment(t,right,true);
}

// The step was valid for integration but certain algebraic components
// did not meet the ordinary interpolation test at a source breakpoint
// or between adjacent representable times. Do not infer an event from
// the chord, even if its interpolated arrival rounds to a window edge.
void Meter::unresolved(double end, const Vec& exempted) {
    size_t settling = 0;
    for (size_t j = 0; j < results.size(); ++j) {
        const auto& q = circuit.queries[j];
        double delta = read(exempted,q);
        if (q.metric == Metric::Settled) {
            auto& suffix = settlements[settling++];
            if (delta != 0 && q.to > time && q.from < end) suffix.state = Settlement::Gap;
            continue;
        }
        if (delta == 0) continue;
        if (q.metric == Metric::Value && time < q.at && q.at < end)
            results[j].status = "unresolved_jump";
        if (arrivals[j].count >= q.count || q.to < time || end < q.from) continue;
        bool rise = q.metric == Metric::Rise && last[j] < q.level && last[j]+delta >= q.level;
        bool fall = q.metric == Metric::Fall && last[j] > q.level && last[j]+delta <= q.level;
        if (!rise && !fall) continue;
        // If a window edge cuts through this step, the ordinal inside
        // that window is also uncertain, even for a later arrival.
        if (arrivals[j].count+1 == q.count || q.from > time || q.to < end)
            results[j].status = "uncertain_crossing";
    }
}

void Meter::segment(double t, const Vec& x, bool jump, const Vec* mean_currents) {
    const double begin = time < 0 ? 0 : time;
    size_t settling = 0;
    for (size_t j = 0; j < results.size(); ++j) {
        const auto& q = circuit.queries[j];
        auto& r = results[j];
        const double y = read(x, q);
        if (!std::isfinite(y)) throw Error("E_TRACE", "Nonfinite sample for " + q.name);
        const double prev = time < 0 ? y : last[j];
        last[j] = y;
        if (q.metric == Metric::Settled) {
            double roundoff = 8 * std::numeric_limits<double>::epsilon() *
                              (std::abs(get(x,q.index)) + std::abs(get(x,q.negative)));
            settlements[settling++].segment(circuit.opt,q,r,begin,t,prev,y,roundoff,jump);
            continue;
        }

        auto at = [&](double s) {
            if (s == t) return y;
            return std::lerp(prev, y, (s - begin) / (t - begin));
        };
        if (q.metric == Metric::Value) {
            // A point exactly at a corner keeps its accepted left limit.
            if (time < q.at && q.at <= t) {
                r.value = at(q.at);
                r.sampling[0] = {begin, t};
            }
            continue;
        }
        const double a = std::max(begin, q.from), b = std::min(t, q.to);
        if (q.metric == Metric::Rise || q.metric == Metric::Fall) {
            auto& edge = arrivals[j];
            if (r.status == "uncertain_crossing") continue;
            // L-stable integration damps a stiff real mode but can alternate
            // across its limiting value. A contact inside the error scale
            // may be a tiny numerical overshoot. Keep the interpolated time
            // and seek evidence on the far side, even past the window.
            auto margin = [&] {
                return circuit.opt.atol * (q.current ? 1e-3 : 1) +
                       circuit.opt.rtol * std::abs(q.level) +
                       8 * std::numeric_limits<double>::epsilon() *
                           (std::abs(get(x,q.index)) + std::abs(get(x,q.negative)));
            };
            if (edge.pending) {
                double offset = q.metric == Metric::Rise ? y - q.level : q.level - y;
                if (offset < 0) {
                    r.status = "uncertain_crossing";
                    continue;
                }
                if (offset <= margin()) continue;
                edge.pending = false;
                if (edge.count == q.count) {
                    r.status = "ok";
                    r.confirmed_at = t;
                }
            }
            if (a > b || edge.count >= q.count) continue;
            // Count the arrival once, including a plateau's leading knot.
            // Intersect the event time with the closed window *after* testing
            // direction on the entire segment. Clipping first loses left hits.
            bool hit = q.metric == Metric::Rise ? prev < q.level && y >= q.level
                                                : prev > q.level && y <= q.level;
            if (!hit) continue;
            const long double fraction = (static_cast<long double>(q.level) - prev) /
                                         (static_cast<long double>(y) - prev);
            const double event = std::lerp(begin, t, double(fraction));
            if (event >= a && event <= b) {
                const double limit = margin();
                edge.pending = !jump && std::abs(y - q.level) <= limit &&
                               std::abs(prev - q.level) <= 4 * limit;
                if (++edge.count == q.count) {
                    r.value = event;
                    r.sampling[0] = {begin, t};
                    if (!edge.pending) {
                        r.status = "ok";
                        r.confirmed_at = t;
                    }
                }
            }
            continue;
        }
        if (a > b) continue;
        // A window ending at the corner does not extend to the right.
        if (time >= 0 && b == begin && (!jump || q.to == begin)) continue;
        const double ya = at(a), yb = at(b);
        switch (q.metric) {
        case Metric::Min: case Metric::Max: {
            const double value = q.metric == Metric::Min ? std::min(ya, yb) : std::max(ya, yb);
            // If the first sample wins, track the segment leaving it.
            // A later tie must not erase the winning bracket.
            if ((q.metric == Metric::Min ? value < r.value : value > r.value) ||
                (value == r.value && a == q.from && b > a)) {
                r.value = value;
                r.sampling[0] = {begin, t};
            }
            break;
        }
        case Metric::Integral: {
            if (b > a) ++r.sampling[0].segments;
            // Neumaier compensation preserves small signed contributions
            // between much larger charge and discharge pulses.
            double mean = std::midpoint(ya, yb);
            if (mean_currents && q.current && b > a) {
                if (a != begin || b != t)
                    throw Error("E_TRACE", "Cannot clip a stage current average for " + q.name);
                mean = read(*mean_currents,q);
            }
            const double area = (b - a) * mean;
            const double sum = r.value + area;
            compensation[j] += std::abs(r.value) >= std::abs(area)
                             ? (r.value - sum) + area : (area - sum) + r.value;
            r.value = sum;
            break;
        }
        default: throw Error("E_TRACE", "Unexpected time-domain operation for " + q.name);
        }
    }
    time = t;
}

Results Meter::finish() const {
    if (time != circuit.opt.stop)
        throw Error("E_TRACE", "Missing final sample at the requested stop time.");
    Results out = results;
    for (size_t j = 0; j < out.size(); ++j) {
        if (arrivals[j].pending) out[j].status = "uncertain_crossing";
        out[j].value += compensation[j];
        if (!std::isfinite(out[j].value))
            throw Error("E_TRACE", "Nonfinite result for " + circuit.queries[j].name);
    }
    return out;
}
} // namespace mirch
