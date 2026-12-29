#pragma once

#include "query.hpp"
#include "result.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <numbers>

namespace mirch {

// Integrate the Fourier projection on the accepted trajectory. A panel
// spans at most three steps (3/64 cycle at the highest requested bin).
// Do not resample on a uniform grid, which can miss a short pulse entirely.
class HarmonicMeter {
    static constexpr double turn = 2*std::numbers::pi;
    using Complex = std::complex<double>;
    struct Sum {
        Complex value{}, correction{};
        void add(Complex contribution) {
            Complex y = contribution-correction;
            Complex next = value+y;
            correction = (next-value)-y;
            value = next;
        }
    };
    vector<Sum> bins;
    std::array<double,4> t{}, y{};
    int last = 0;
    double reference = 0, discrepancy = 0;
    double low = infinity, high = -infinity;

    void integrate(const Query& q, int i, int j) {
        // Four-point Gauss-Legendre applied to the interpolant times
        // each harmonic. A constant offset integrates to zero at every
        // positive harmonic. Subtract it before interpolating tiny AC.
        constexpr double node[] = {-.8611363115940526,-.3399810435848563,
                                     .3399810435848563, .8611363115940526};
        constexpr double weight[] = {.3478548451374539,.6521451548625461,
                                      .6521451548625461,.3478548451374539};
        const double a = std::max(t[i],q.from), span = t[j]-a;
        const double width = span/(q.to-q.from);
        for (int g=0; g<4; ++g) {
            double u = .5*(1+node[g]);
            double x = (a-t[i])+u*span;
            // Neville interpolation on shifted, irregular timestamps.
            double p[4]{};
            for (int k=i; k<=j; ++k) p[k] = y[k]-reference;
            for (int d=1; d<=j-i; ++d) {
                for (int k=i; k<=j-d; ++k) {
                    double alpha = (x-(t[k]-t[i]))/(t[k+d]-t[k]);
                    p[k] += alpha*(p[k+1]-p[k]);
                }
            }
            double w = width*(.5*weight[g]);
            // Compare the last two degrees on the same interval. Flag
            // a missing or poorly resolved divisor instead of reporting
            // large THD from interpolation leakage into a null.
            if (j-i >= 2) discrepancy += w*std::abs(p[i]-p[i+1]);
            double phase = turn*((a-q.from)/(q.to-q.from)+u*width);
            Complex factor{std::cos(phase),std::sin(phase)};
            Complex term{w*p[i],0};
            for (auto& bin : bins) {
                bin.add(term);
                term *= factor;
            }
        }
    }

    bool smooth() const {
        // Avoid ill-conditioned fits across a very short end step.
        const double span = t[last]-t[0];
        double slope[3]{};
        for (int i=0; i<last; ++i) {
            double dt = t[i+1]-t[i];
            if (dt < span/8) return false;
            slope[i] = (y[i+1]-y[i])*(span/dt);
        }
        // A continuous rectifier or clamp can change slope without
        // emitting a jump. Don't interpolate a polynomial through a
        // plateau or an abrupt change in curvature. On a quadratic
        // the middle secant is exactly interpolated by its neighbors.
        if (last == 2) return slope[0] != 0 && slope[1] != 0;
        if (last < 3) return true;
        double left = t[2]-t[0], right = t[3]-t[1];
        double predicted = std::lerp(slope[0],slope[2],left/(left+right));
        double scale = std::max({std::abs(slope[0]),std::abs(slope[1]),std::abs(slope[2])});
        return std::abs(slope[1]-predicted) <= scale/8;
    }

    void flush(const Query& q) {
        if (last == 0) return;
        if (smooth()) integrate(q,0,last);
        else for (int i=0; i<last; ++i) integrate(q,i,i+1);
        last = 0;
    }

public:
    explicit HarmonicMeter(int order) : bins(order+1) {}

    void segment(const Query& q, Result& r, double begin, double end,
                 double prev, double next, double corner) {
        if (end <= q.from) return;
        if (begin == end) { flush(q); return; } // zero-duration jump
        if (r.sampling[0].segments++ == 0) reference = prev;
        low = std::min({low,prev,next});
        high = std::max({high,prev,next});
        t[last] = begin;
        y[last] = prev;
        t[++last] = end;
        y[last] = next;
        if (last == 3 || end >= corner || end == q.to) flush(q);
    }

    void finish(Result& result, double rtol) const {
        if (result.status != "ok") return;
        auto series = std::make_shared<FourierSeries>();
        series->dc = reference+bins[0].value.real();
        if (!std::isfinite(series->dc)) throw Error("E_TRACE","Nonfinite .four DC component.");
        // Even accurate interpolation cannot recover a fundamental
        // buried under trajectory error. The nearer rail bounds the
        // mean AC excursion (within a factor two), accounting for a
        // brief pulse's low duty cycle. This is a screen, not a bound
        // on global integration error.
        double scale = std::max(std::abs(low),std::abs(high));
        double ripple = std::max(0.,std::min(series->dc-low,high-series->dc));
        double floor = std::max(128*std::numeric_limits<double>::epsilon()*scale,
                                rtol*ripple + 2*discrepancy);
        if (!std::isfinite(floor)) throw Error("E_TRACE","Nonfinite .four phase floor.");
        series->phase_floor = floor;
        double distortion = 0;
        for (size_t n=1; n<bins.size(); ++n) {
            auto z = bins[n].value;
            double peak = 2*std::abs(z);
            if (!std::isfinite(peak)) throw Error("E_TRACE","Nonfinite .four harmonic.");
            // Sine convention referenced to the start of the final cycle.
            double phase = peak > floor ? std::atan2(z.real(),z.imag())*360/turn : infinity;
            series->harmonics.push_back({peak,phase});
            if (n>1) distortion = std::hypot(distortion,peak);
        }
        const auto& first = series->harmonics.front();
        if (first.peak <= floor) result.status = "unresolved_fundamental";
        else {
            result.value = 100*(distortion/first.peak);
            if (!std::isfinite(result.value)) throw Error("E_TRACE","Nonfinite .four distortion.");
        }
        result.spectrum = std::move(series);
    }
};

} // namespace mirch
