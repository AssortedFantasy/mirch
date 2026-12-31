#include "ac_band.hpp"
#include "ac_ports.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <numbers>

namespace mirch {
namespace {
constexpr int max_points = 100000;
constexpr double tolerance = 8 * std::numeric_limits<double>::epsilon();

// Compute every point from the start. Repeated multiplication drifts,
// including at exact decade boundaries. Use a wide intermediate so a
// well-defined frequency can span more decades than a binary64 ratio.
long double logarithmic(const AcBand& b, int k) {
    long double exponent = static_cast<long double>(k) / b.n;
    long double factor = b.scale == AcBand::Oct ? std::exp2(exponent) : std::pow(10.L, exponent);
    if (std::isfinite(factor)) return b.start * factor;
    return std::exp(std::log((long double)b.start) + exponent * std::log(b.scale == AcBand::Oct ? 2.L : 10.L));
}

double at(const AcBand& b, int k) {
    if (k == 0) return b.start;
    if (b.scale == AcBand::Lin)
        return std::lerp(b.start, b.stop, double(k)/(b.n-1));
    auto hz = logarithmic(b,k);
    if (k+1 == b.count && std::abs(hz-b.stop) <= tolerance * (long double)b.stop)
        return b.stop;
    return double(hz);
}
} // namespace

const char* AcBand::name() const {
    return scale == Lin ? "lin" : scale == Dec ? "dec" : "oct";
}

AcBand AcBand::make(const string& spacing, double points, double lo, double hi) {
    if (spacing != "dec" && spacing != "oct" && spacing != "lin")
        throw Error("E_ARGUMENT", "Expected .ac freq=Hz or .ac dec|oct|lin N START STOP");
    if (!(points >= 1 && points <= 1000000 && std::trunc(points) == points))
        throw Error("E_RANGE", "AC spacing requires a positive integer N up to 1000000");
    if (!(lo > 0 && lo <= hi && std::isfinite((2*std::numbers::pi)*hi)))
        throw Error("E_RANGE", "AC requires 0 < start <= stop and finite angular frequencies");
    AcBand band{spacing == "lin" ? Lin : spacing == "oct" ? Oct : Dec, int(points), 0, lo, hi};
    if (band.scale == Lin) {
        if ((lo == hi) != (band.n == 1))
            throw Error("E_RANGE", "AC lin requires at least two points for a range, or one for equal endpoints");
        band.count = band.n;
    } else {
        // Upper bound, not a mandatory off-grid sample. Allow roundoff in
        // both input literals at what would otherwise be an exact endpoint.
        auto span = std::log((long double)hi) - std::log((long double)lo);
        auto intervals = span * points / std::log(band.scale == Oct ? 2.L : 10.L);
        if (intervals > max_points) throw Error("E_RANGE", "AC supports at most 100000 points");
        band.count = int(intervals) + 1;
        auto limit = (long double)hi * (1.L + tolerance);
        if (logarithmic(band,band.count) <= limit) ++band.count;
    }
    if (band.count > max_points) throw Error("E_RANGE", "AC supports at most 100000 points");
    // At the bottom of the binary64 range two distinct frequencies can
    // round to the same value. Check before accepting even a check-only run.
    double last = lo;
    for (int i=1; i<band.count; ++i) {
        double hz = at(band,i);
        if (!(hz > last && hz <= hi))
            throw Error("E_RANGE","AC frequencies must be distinct and finite. Reduce N.");
        last = hz;
    }
    return band;
}

Vec AcBand::frequencies() const {
    Vec result(count);
    for (int i=0; i<count; ++i) result[i] = at(*this,i);
    return result;
}

namespace {
// Treat a half turn within roundoff as directionally ambiguous.
bool half_turn(double degrees) {
    return std::abs(std::abs(degrees)-180.) <= 180.*tolerance;
}

// Work on the projected samples in Hz. A crossing or interpolated value
// carries its observed interval so the caller can judge grid resolution.
struct Curve {
    const vector<AcPoint>& points;
    size_t column;
    const Query& q;

    BandObservation sample(double hz) const {
        auto right = std::lower_bound(points.begin(),points.end(),hz,
            [](const AcPoint& p, double f) { return p.value < f; });
        if (right == points.end() || hz < points.front().value)
            return {"outside_sampled_band"};
        const Result& b = right->results[column];
        if (right->value == hz) return {b.status,b.value,hz,hz,hz};
        const auto& left = *std::prev(right);
        const Result& a = left.results[column];
        if (a.status != "ok") return {a.status};
        if (b.status != "ok") return {b.status};
        double u = (hz-left.value)/(right->value-left.value);
        double y = std::lerp(a.value,b.value,u);
        if (q.metric == Metric::Phase) {
            double turn = std::remainder(b.value-a.value,360.);
            if (half_turn(turn)) return {"ambiguous_phase"};
            y = std::remainder(a.value + turn*u,360.);
        }
        return {"ok",y,hz,left.value,right->value};
    }

    BandObservation reduce(const vector<BandObservation>& prior) const {
        if (q.when >= 0 && prior.at(q.when).status != "ok") return {prior[q.when].status};
        if (q.band == Metric::Find)
            return sample(q.when < 0 ? q.at : prior[q.when].hz);

        auto a = sample(q.from);
        if (a.status != "ok") return a;
        double end = q.to == infinity ? points.back().value : q.to;
        if (end < q.from || end > points.back().value) return {"outside_sampled_band"};
        auto low = a, high = a;
        long double mean = 0;
        BandObservation crossing{"no_crossing_in_window"};
        // Clip both ends to the requested window.
        for (size_t i=0; i<points.size(); ++i) {
            const auto& point = points[i];
            if (a.hz >= end) break;
            if (point.value <= q.from) continue;
            const auto& raw = point.results[column];
            auto b = point.value > end ? sample(end) :
                     BandObservation{raw.status,raw.value,point.value,point.value,point.value};
            if (b.status != "ok") return {b.status};
            if (q.metric == Metric::Phase) {
                if (half_turn(b.value-a.value)) return {"ambiguous_phase"};
                if (std::abs(b.value-a.value) > 180.) return {"phase_wrap"};
            }
            if (q.frequency_crossing()) {
                // Two endpoints on threshold within projection roundoff
                // do not identify an event. Near 0 dB or 0 degrees use
                // the projection of a relative phasor perturbation.
                double scale = std::abs(q.level);
                if (q.metric == Metric::Decibels) scale = std::max(scale,20/std::numbers::ln10);
                if (q.metric == Metric::Phase || q.metric == Metric::UnwrappedPhase)
                    scale = std::max(scale,180/std::numbers::pi);
                if (std::abs(a.value-q.level) <= tolerance*scale &&
                    std::abs(b.value-q.level) <= tolerance*scale) return {"ambiguous_crossing"};
                // Count exact hits on arrival. At an interior knot the
                // next segment must continue through the level. Reversing
                // there merely touches it, even for CROSS=last.
                double side = b.value;
                if (side == q.level && b.hz < end)
                    side = points[i+1].results[column].value;
                bool rise = a.value < q.level && side >= q.level;
                bool fall = a.value > q.level && side <= q.level;
                if ((rise && q.band != Metric::Fall) || (fall && q.band != Metric::Rise)) {
                    ++crossing.count;
                    if (q.count < 0 || q.count == crossing.count) {
                        // Opposite finite endpoints can have an infinite difference.
                        double width = b.value-a.value;
                        double u = std::isfinite(width) ? (q.level-a.value)/width :
                            (q.level/2-a.value/2)/(b.value/2-a.value/2);
                        crossing.hz = std::lerp(a.hz,b.hz,u);
                        crossing.value = crossing.hz - (q.when < 0 ? 0 : prior[q.when].hz);
                        crossing.lo = a.lo;
                        crossing.hi = b.hi;
                        crossing.status = "ok";
                    }
                }
            } else {
                if (b.value < low.value) low = b;
                if (b.value > high.value) high = b;
                if (q.band == Metric::Avg)
                    mean += std::midpoint(a.value,b.value) * ((b.hz-a.hz)/(end-q.from));
            }
            a = b;
        }
        if (q.frequency_crossing()) return crossing;
        if (q.band == Metric::Min) return low;
        if (q.band == Metric::Max) return high;
        if (q.band == Metric::Avg && q.from == end) return {"empty_interval"};
        double value = q.band == Metric::Avg ? double(mean) : high.value-low.value;
        if (!std::isfinite(value)) return {"out_of_range"};
        return {"ok",value};
    }
};

void observations(AcSeries& series, const vector<Query>& queries) {
    auto& points = series.points;
    for (size_t i=0; i<queries.size(); ++i) {
        const auto& q = queries[i];
        if (q.metric == Metric::UnwrappedPhase) {
            // Continue by the nearest whole turn. A zero or an exact
            // half turn leaves the subsequent sheet undetermined.
            double turns = 0, last = 0;
            bool lost = false;
            for (auto& p : points) {
                auto& r = p.results[i];
                if (lost) r.status = "ambiguous_phase";
                if (r.status != "ok") { lost = true; continue; }
                double delta = r.value-last;
                if (&p != &points.front()) {
                    if (half_turn(delta)) { r.status = "ambiguous_phase"; lost = true; }
                    else if (delta > 180) turns -= 360;
                    else if (delta < -180) turns += 360;
                }
                last = r.value;
                r.value += turns;
            }
        }
        if (q.band != Metric::Value && !series.failure) {
            if (series.observations.empty()) series.observations.resize(queries.size());
            series.observations[i] = Curve{points,i,q}.reduce(series.observations);
        }
    }
}
} // namespace

AcSeries ac_sweep(Circuit& c, Stats& stats, bool generic) {
    if (!c.opt.band.count || c.opt.analysis != Analysis::AC)
        throw Error("E_ANALYSIS","AC sweep requires a frequency band");
    if (!c.derived.empty())
        throw Error("E_ANALYSIS","AC sweeps require primitive phasor observations");
    struct Restore {
        Options& opt;
        double frequency;
        AcBand band;
        ~Restore() { opt.freq = frequency; opt.band = band; }
    } restore{c.opt, c.opt.freq, c.opt.band};
    c.opt.band = {};
    AcSeries series;
    series.points.reserve(restore.band.count);
    AcSweep sweep;
    for (double hz : restore.band.frequencies()) {
        c.opt.freq = hz;
        const auto prior = stats.newton;
        try {
            auto results = sweep.solve(c,stats,generic || !c.nodeset.empty());
            if (results.size() != c.queries.size())
                throw Error("E_RESULTS", "Incomplete AC measurement vector");
            for (const auto& r : results)
                if (!std::isfinite(r.value)) throw Error("E_RESULTS", "Nonfinite AC measurement");
            if (series.points.empty())
                series.stability = equilibrium_stability(c,sweep.factor ? &sweep.derivatives : nullptr);
            series.points.push_back({hz,stats.method,stats.newton-prior,std::move(results)});
        } catch (const Error& e) {
            series.failure = e;
            series.failed_value = hz;
            break;
        }
    }
    observations(series,c.queries);
    // Passive reductions need no general bias Jacobian.
    series.linearizations = sweep.linearizations;
    stats.method = "ac-sweep";
    return series;
}
} // namespace mirch
