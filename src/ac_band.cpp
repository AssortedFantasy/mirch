#include "ac_band.hpp"
#include "ac_ports.hpp"

#include <cmath>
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
    // Passive reductions need no general bias Jacobian.
    series.linearizations = sweep.linearizations;
    stats.method = "ac-sweep";
    return series;
}
} // namespace mirch
