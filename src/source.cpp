#include "error.hpp"
#include "driven_overdrive.hpp"
#include "sine.hpp"
#include <cmath>
#include <numbers>
#include <span>

namespace mirch {
namespace {
// Near a falling edge, computing the fraction from the start can
// round it to one and erase an otherwise resolvable small current.
double ramp(double t, double left, double right, double a, double b) {
    if (right-t < t-left && std::abs(b) < std::abs(a))
        return std::lerp(b,a,(right-t)/(right-left));
    return std::lerp(a,b,(t-left)/(right-left));
}

// Index of the first time strictly after t in a validated PWL pair array.
size_t upper(const Vec& a, double t) {
    size_t lo = 0, hi = a.size() / 2;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (a[2 * mid] <= t) lo = mid + 1;
        else hi = mid;
    }
    return 2 * lo;
}

void require_timing(const Vec& args) {
    if (args.size() != 7)
        throw Error("E_ANALYSIS", "PULSE timing defaults require a transient analysis.");
}

[[noreturn]] void unresolved() {
    throw Error("E_TIME_RESOLUTION",
                "PULSE edges cannot be represented at this time. Shorten the run or widen the edges.");
}

// Both evaluation and scheduling use these same rounded *absolute* times.
// Repeated addition drifts. Using fmod for evaluation can also put a scheduled
// corner on the wrong side of the modulo wrap.
std::array<double, 5> corners(const Vec& a, double t) {
    const long double delay = a[2], rise = a[3], fall = a[4], width = a[5], period = a[6];
    long double n = std::floor((t - delay) / period);
    if (!(n >= 0 && n < 0x1p53L)) unresolved();
    auto start = [&](long double k) { return delay + k * period; };
    // A rounded-down cycle start can give the preceding cycle via floor.
    if (double(start(n + 1)) <= t) ++n;
    else if (double(start(n)) > t) --n;

    const long double base = start(n);
    const double begin = double(base), end = double(start(n + 1));
    const double high = double(base + rise), down = double(base + (rise + width));
    const long double duration = rise + width + fall;
    // A decimal pulse filling its period can leave an artificial one-ulp
    // low plateau. Merge coincident low knots within input rounding.
    const double low = period - duration <= 2 * std::numeric_limits<double>::epsilon() * period
                     ? end : double(base + duration);
    if (!(begin <= t && t < end && begin < high && high <= down &&
          down < low && low <= end && std::isfinite(low))) unresolved();
    return {begin, high, down, low, end};
}

// Reduce the input phase before converting to radians. In particular,
// sin(180 degrees) must give exactly zero at bias even at high amplitude.
template<bool slope_only>
double sinusoid(const Vec& a, double t, std::span<double> rates = {}) {
    const long double age = std::max(0.L,static_cast<long double>(t)-sine::delay(a));
    const long double theta = sine::damping(a);
    const long double amplitude = theta ? a[1]*std::exp(-theta*age) : a[1];
    int quadrant = 0;
    long double phase = a.size() > 5 ? std::remquo(a[5],90.,&quadrant) : 0;
    const long double angle = sine::tau*(a[2]*age + phase/360);
    const bool odd = quadrant%2 != 0;
    const long double scale = (quadrant & 2) ? -amplitude : amplitude;
    auto value = [&] { return odd ? std::cos(angle) : std::sin(angle); };
    auto quadrature = [&] { return odd ? -std::sin(angle) : std::cos(angle); };
    const long double omega = sine::tau*a[2];
    if constexpr (slope_only) {
        long double slope = omega*quadrature();
        if (theta) slope -= theta*value();
        return double(scale*slope);
    }
    long double y = value();
    const double voltage = double(a[0]+scale*y);
    if (!rates.empty()) {
        // Each derivative multiplies x + iy by -theta + i*omega.
        // Add the DC offset only to the voltage, even if it swamps
        // the entire AC signal at double precision.
        long double x = quadrature();
        for (auto& rate : rates) {
            auto next = omega*x - theta*y;
            x = -theta*x - omega*y;
            y = next;
            rate = double(scale*y);
        }
    }
    return voltage;
}
} // namespace

void sine::motion(const Source& s, double t, Vec& derivatives) {
    derivatives[0] = sinusoid<false>(s.args,t,std::span(derivatives).subspan(1));
}

double Source::sin_slope(double t) const {
    if (t < sine::delay(args)) return 0;
    return sinusoid<true>(args,t);
}

double Source::at(double t, double dc) const {
    if (wave == Wave::DC) return dc;
    if (wave == Wave::Sin) return sinusoid<false>(args,t);
    if (wave == Wave::Tone || wave == Wave::Mix) {
        auto cosine = [t](double f, double phase) {
            return std::cos(2*std::numbers::pi*(f*t + std::remainder(phase,360.)/360));
        };
        if (wave == Wave::Tone) return args[0] + args[1]*cosine(args[2],args[3]);
        double lo = cosine(args[3],args[4]);
        return args[0]*cosine(args[1],args[2])*(args[5] ? std::tanh(args[5]*lo) : lo);
    }
    if (wave == Wave::PWL) {
        size_t i = upper(args, t);
        if (i == 0) return args[1];
        if (i == args.size()) return args.back();
        return ramp(t,args[i-2],args[i],args[i-1],args[i+1]);
    }
    // Bias-only analyses intentionally keep omitted timing fields
    // unspecified. No transient scale is needed to read the low level.
    if (t == 0 && args.size() != 7) return args[0];
    require_timing(args);
    if (t < args[2]) return args[0];
    auto [begin, high, down, low, end] = corners(args, t);
    if (t < high) return ramp(t,begin,high,args[0],args[1]);
    if (t <= down) return args[1];
    if (t < low) return ramp(t,down,low,args[1],args[0]);
    return args[0];
}

static detail::DoubleDouble affine_value(const Device& v, double t, double target, double dt,
                                         bool nearest) {
    using detail::DoubleDouble;
    const auto& args=v.source.args;
    auto value=[&](double left,double right,double a,double b) {
        if (nearest) {
            if (right-t < t-left) {
                std::swap(a,b);
                std::swap(left,right);
            }
            DoubleDouble u=(DoubleDouble(t)-left)/(DoubleDouble(right)-left);
            return DoubleDouble(a)+(DoubleDouble(b)-a)*u;
        }
        DoubleDouble s=(DoubleDouble(b)-a)/(DoubleDouble(right)-left);
        return (DoubleDouble(a)-target)+s*(DoubleDouble(t)-left+dt);
    };
    if (v.source.wave==Wave::PWL) {
        auto i=upper(args,t);
        if (i && i<args.size()) return value(args[i-2],args[i],args[i-1],args[i+1]);
    } else if (t>=args[2]) {
        auto [begin,high,down,low,end]=corners(args,t);
        if (t<high) return value(begin,high,args[0],args[1]);
        if (t>=down && t<low) return value(down,low,args[1],args[0]);
    }
    return v.source.at(t,v.value)-target;
}

detail::DoubleDouble affine_overdrive(const Device& v, double t, double target, double dt) {
    return affine_value(v,t,target,dt,false);
}

detail::DoubleDouble affine_current(const Device& d,double t) {
    auto value=affine_value(d,t,0,0,true);
    if (!std::isfinite(value.hi) || !std::isfinite(value.lo))
        return d.source.at(t,d.value);
    return value;
}

Source::Ramp Source::right_ramp(double t) const {
    if (wave == Wave::DC) return {};
    auto span = [](double a, double b, double left, double right) {
        auto tail=[](long double x,long double y,long double sum) {
            long double part=sum-x;
            return (x-(sum-part))+(y-part);
        };
        Ramp r{static_cast<long double>(b)-a,static_cast<long double>(right)-left};
        r.delta_tail=tail(b,-a,r.delta);
        r.width_tail=tail(right,-left,r.width);
        return r;
    };
    if (wave == Wave::PWL) {
        const size_t i = upper(args,t);
        if (!i || i == args.size()) return {};
        return span(args[i-1],args[i+1],args[i-2],args[i]);
    }
    if (wave != Wave::Pulse)
        throw Error("E_HB_DRIVE", "TONE and MIX require harmonic balance.");
    require_timing(args);
    if (t < args[2]) return {};
    const auto [begin,high,down,low,end] = corners(args,t);
    if (t < high) return span(args[0],args[1],begin,high);
    if (t >= down && t < low) return span(args[1],args[0],down,low);
    return {};
}

long double Source::right_slope(double t) const {
    if (wave == Wave::Sin) return sin_slope(t);
    auto r=right_ramp(t);
    return r.delta/r.width;
}

double Source::next(double t) const {
    if (wave == Wave::DC) return infinity;
    if (wave == Wave::Sin) return t < sine::delay(args) ? sine::delay(args) : infinity;
    if (wave == Wave::Tone || wave == Wave::Mix)
        throw Error("E_HB_DRIVE", "TONE and MIX require harmonic balance.");
    if (wave == Wave::PWL) {
        size_t i = upper(args, t);
        return i < args.size() ? args[i] : infinity;
    }
    require_timing(args);
    if (t < args[2]) return args[2];
    for (double edge : corners(args, t))
        if (edge > t) return edge;
    unresolved();
}
} // namespace mirch
