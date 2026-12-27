#pragma once

#include "query.hpp"
#include "result.hpp"
#include "logic/events.hpp"
#include <algorithm>
#include <cmath>

namespace mirch::directed {

inline bool measure(const Waveform& w, const Query& q, Result& r, double tol, double& error) {
    r = Result{unit(q)};
    bool rise = q.metric == Metric::Rise;
    bool edge = rise || q.metric == Metric::Fall;
    bool peak = q.metric == Metric::Max;
    if (!edge && !peak && q.metric != Metric::Min && q.metric != Metric::Value) return false;
    double start = q.metric == Metric::Value ? q.at : q.from;
    auto it = std::lower_bound(w.begin(), w.end(), start,
                               [](const Span& s, double t){ return s.end < t; });
    if (it == w.end()) return false;
    if (q.metric == Metric::Value) {
        r.value = it->at(q.at);
        return std::isfinite(r.value);
    }
    int count = q.count;
    if (edge) r.status = "no_crossing_in_window";
    else r.value = it->at(q.from);
    for (; it != w.end() && it->t < q.to; ++it) {
        auto& s = *it;
        if (edge) {
            // Convex hull of the four Bernstein coefficients.
            if (q.level > std::max({s.y,s.y+s.a/3,s.z-s.b/3,s.z}) ||
                q.level < std::min({s.y,s.y+s.a/3,s.z-s.b/3,s.z})) continue;
            bool found = false;
            portions(s,q.from,q.to,q.level,[&](const Portion& piece) {
                if (found || !piece.event || piece.event->rise != rise || --count) return;
                auto& hit = *piece.event;
                r.status = "ok";
                r.value = hit.time;
                if (tol > 0) error = hit.slope != 0 ? tol/std::abs(hit.slope) : infinity;
                found = true;
            });
            if (found) return true;
        } else {
            double k[4];
            int n = s.knots(k);
            auto update = [&](double x) { r.value = peak ? std::max(r.value,x) : std::min(r.value,x); };
            for (int j = 1; j < n; ++j) {
                double t = std::lerp(s.t,s.end,k[j]);
                if (t >= q.from && t <= q.to) update(s.value(k[j]));
            }
            update(s.at(std::min(q.to,s.end)));
        }
    }
    return std::isfinite(r.value);
}

// Remove inherited breakpoints without hiding an intersample extremum.
// On each original interval the difference is another cubic. Its four
// Bernstein coefficients bound the error everywhere on that interval.
inline void simplify(Waveform& w, double tolerance) {
    if (w.size() < 2) return;
    size_t next = 0;
    auto reduce = [&](auto&& self, size_t lo, size_t hi) -> void {
        if (hi-lo == 1) {
            w[next++] = w[lo];
            return;
        }
        const auto& a = w[lo];
        const auto& b = w[hi-1];
        double h = b.end-a.t;
        Span fit{a.t,b.end,a.y,b.z,a.a*h/(a.end-a.t),b.b*h/(b.end-b.t)};
        for (size_t k = lo; k < hi; ++k) {
            const auto& s = w[k];
            double l = (s.t-a.t)/h, r = (s.end-a.t)/h;
            double dl = fit.value(l)-s.y, dr = fit.value(r)-s.z;
            if (std::max({std::abs(dl),std::abs(dr),
                          std::abs(dl+(fit.slope(l)*(r-l)-s.a)/3),
                          std::abs(dr-(fit.slope(r)*(r-l)-s.b)/3)}) > tolerance) {
                size_t mid = lo + (hi-lo)/2;
                self(self,lo,mid);
                self(self,mid,hi);
                return;
            }
        }
        w[next++] = fit;
    };
    reduce(reduce,0,w.size());
    w.resize(next);
    if (w.capacity() > 128 && w.capacity() > 4*next) w.shrink_to_fit();
}

} // namespace mirch::directed
