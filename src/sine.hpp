#pragma once

#include "device.hpp"
#include "query.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace mirch::sine {

// SIN(offset peak frequency [delay [damping [phase_degrees]]])
inline double delay(const Vec& a) { return a.size() > 3 ? a[3] : 0; }
inline double damping(const Vec& a) { return a.size() > 4 ? a[4] : 0; }
constexpr long double tau = 2*std::numbers::pi_v<long double>;

inline bool valid(const Vec& a) {
    // The starting slope may be zero even when the peak slope overflows.
    long double peak = std::abs(a[1])*std::hypot(tau*a[2],damping(a));
    return a[2] > 0 && delay(a) >= 0 && damping(a) >= 0 &&
           std::isfinite(std::abs(a[0])+std::abs(a[1])) &&
           peak <= std::numeric_limits<double>::max();
}

// Fill [voltage, slope, ...] on the active sinusoid to the requested order.
void motion(const Source&, double t, Vec& derivatives);

// At the delay the voltage is continuous but the slope can jump. Project
// the arriving endpoint before applying the new slope to the right limit.
inline double arriving_slope(const Source& s, double t) {
    return t == delay(s.args) ? 0 : s.sin_slope(t);
}

// The time integrators impose an anti-aliasing limit even when both ends
// of a proposed step happen to agree. The delay itself is a breakpoint.
// A fast oscillator waiting for its trigger should cost no extra steps.
class Steps {
    struct Window { double start, period_step, theta; };
    vector<Window> varying;
    double fixed = infinity;
    vector<std::pair<double,double>> spectra;
public:
    // Resolve the highest requested harmonic in the final period.
    // Long startup intervals can still use the ordinary adaptive steps.
    void spectrum(const vector<Query>& queries) {
        for (const auto& q : queries) if (q.metric == Metric::Fourier) {
            double step = (q.to-q.from)/(64*q.k);
            if (spectra.empty() || spectra.back() != std::pair{q.from, step})
                spectra.emplace_back(q.from,step);
        }
    }
    void add(const Source& s, double fraction) {
        const auto& a = s.args;
        if (!a[1]) return;
        const double h = fraction/a[2];
        if (!delay(a) && !damping(a)) fixed = std::min(fixed,h);
        else varying.push_back({delay(a), h, damping(a)});
    }
    double limit(double t, double maxstep) const {
        double h = std::min(fixed,maxstep);
        for (auto [start, step] : spectra) h = std::min(h,std::max(start-t,step));
        for (auto [start, period_step, theta] : varying) {
            if (t < start) continue;
            double age = t-start;
            // Even DBL_MAX * exp(-1500) rounds to zero in binary64.
            // Both amplitude and slope were bounded at elaboration.
            if (theta*age > 1500) continue;
            h = std::min(h,period_step);
            // Resolve rapid damping near onset, then let the error
            // controller govern the tail as its absolute scale shrinks.
            if (theta) h = std::min(h,std::max(.125/theta,.125*age));
        }
        return h;
    }
};

} // namespace mirch::sine
