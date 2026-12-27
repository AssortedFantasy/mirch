#pragma once

#include "types.hpp"
#include <algorithm>
#include <cmath>

namespace mirch::directed {

// Piecewise cubic Hermite voltage in physical time. Adjacent spans share
// endpoint values. Their slopes can differ at prescribed input corners.
struct Span {
    double t, end, y, z, a, b; // a and b are slopes multiplied by duration

    double at(double time) const {
        if (time == t) return y;
        if (time == end) return z;
        return value((time-t)/(end-t));
    }
    double value(double s) const {
        double d = z-y;
        return y + s*(a + s*(3*d-2*a-b + s*(a+b-2*d)));
    }
    double slope(double s) const {
        double d = z-y;
        return a + s*(2*(3*d-2*a-b) + 3*s*(a+b-2*d));
    }

    // Bound the derivative by its quadratic Bernstein coefficients.
    double rate() const {
        return std::max({std::abs(a),std::abs(b),std::abs(3*(z-y)-a-b)})/(end-t);
    }
    // A narrow turn can briefly open a downstream channel even when
    // every tentative stage evaluates below threshold.
    double next_turn(double after) const {
        double mid = 3*(z-y)-a-b;
        if (std::min({a,b,mid}) >= 0 || std::max({a,b,mid}) <= 0) return end;
        double k[4];
        int n = knots(k);
        for (int i = 1; i < n; ++i) {
            double u = std::lerp(t,end,k[i]);
            if (u > after) return u;
        }
        return end;
    }
    // Isolate changes of direction to count pulses between step endpoints.
    int knots(double (&k)[4]) const {
        double p = 3*(a+b-2*(z-y)), q = 3*(z-y)-2*a-b;
        double disc = q*q-p*a;
        int n = 1;
        k[0] = 0;
        auto add = [&](double x) { if (x > 0 && x < 1) k[n++] = x; };
        if (p == 0) {
            if (q != 0) add(-a/(2*q));
        } else if (disc > 0) {
            double r = -q-std::copysign(std::sqrt(disc),q);
            add(r/p);
            if (r != 0) add(a/r);
            if (n == 3 && k[1] > k[2]) std::swap(k[1],k[2]);
        }
        k[n] = 1;
        return n;
    }
};

using Waveform = vector<Span>;

// A linear combination of two cubics is cubic on the common refinement.
// This permits moving thresholds such as v(out)-0.8*v(rail) even when
// the two signals came from independently stepped groups.
template<class Emit>
void combine(const Waveform& x, double a, const Waveform& y, double b, Emit emit) {
    size_t i = 0, j = 0;
    while (i < x.size() && j < y.size()) {
        const auto& u = x[i];
        const auto& v = y[j];
        double start = std::max(u.t,v.t), end = std::min(u.end,v.end);
        if (start < end) {
            auto slope = [&](const Span& s, double t) {
                double h = s.end-s.t;
                return s.slope((t-s.t)/h)*((end-start)/h);
            };
            emit(Span{start,end,a*u.at(start)+b*v.at(start),a*u.at(end)+b*v.at(end),
                      a*slope(u,start)+b*slope(v,start),a*slope(u,end)+b*slope(v,end)});
        }
        if (u.end <= v.end) ++i;
        if (v.end <= u.end) ++j;
    }
}

} // namespace mirch::directed
