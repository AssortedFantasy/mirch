#pragma once

#include "query.hpp"
#include "result.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>

namespace mirch::line_detail {

// A pulse and its echoes have a common period but arbitrary phases.
// Between consecutive *first* arrivals the sum is periodic. Truncate only
// after bounding the entire remaining voltage and slope, independently
// of the number of periods. Ambiguous events go to ordinary propagation.
struct PulseTail {
    using Real = long double;
    using Index = std::int64_t;
    struct Echo { Real start, gain; };
    struct Knot { Real t, value; };
    Real period, rise, width, fall, delay, trip, product;

    Real pulse(Real t) const {
        if (t >= period) t -= period;
        if (t <= rise) return t/rise;
        if (t <= rise+width) return 1;
        return std::max(Real(0),(rise+width+fall-t)/fall);
    }

    vector<Knot> waveform(const vector<Echo>& echoes, size_t active, Real origin, Real bias) const {
        vector<Real> knots{0,period}, phases;
        for (size_t i=0; i<active; ++i) {
            Real phase = std::fmod(origin-echoes[i].start,period);
            for (Real x : {Real(0),rise,rise+width,rise+width+fall}) {
                x -= phase;
                if (x < 0) x += period;
                if (x > 0 && x < period) knots.push_back(x);
            }
            phases.push_back(phase);
        }
        std::sort(knots.begin(),knots.end());
        vector<Knot> result;
        for (Real t : knots) {
            if (!result.empty() && t == result.back().t) continue;
            Real y = bias;
            for (size_t i=0; i<active; ++i) y += echoes[i].gain*pulse(phases[i]+t);
            result.push_back({t,y});
        }
        result.back().value = result.front().value;
        return result;
    }

    bool measure(const Query& q, Real bias, Real drive, vector<Echo> waves,
                 Real atol, Result& out) const {
        bool at = q.metric == Metric::Value, area = q.metric == Metric::Integral;
        bool minimum = q.metric == Metric::Min, edge = q.metric == Metric::Rise || q.metric == Metric::Fall;
        if (!at && !area && !minimum && !edge && q.metric != Metric::Max) return false;
        Real from = at ? q.at : q.from, to = at ? q.at : q.to;
        if (edge && from == to) return false;
        out.unit = unit(q);
        const Real ratio = std::abs(product);
        if (!(ratio < 1 && trip < 1e5L*period)) return false;
        Real remaining = 0;
        for (auto w : waves) remaining += std::abs(w.gain);
        remaining /= 1-ratio;
        const Real scale = std::abs(bias) + std::abs(drive) + remaining;
        const Real target = std::min(1e-6L*atol, 1e-17L*scale);
        vector<Echo> echoes;
        if (drive) echoes.push_back({delay,drive});
        for (int j=0; remaining > target; ++j) {
            if (j == 96) return false;
            for (auto& w : waves) {
                echoes.push_back({delay+std::fma(Real(j),trip,w.start),w.gain});
                w.gain *= product;
            }
            remaining *= ratio;
        }
        std::sort(echoes.begin(),echoes.end(),[](Echo a, Echo b) { return a.start < b.start; });
        Real residual = remaining + 256*std::numeric_limits<double>::epsilon()*scale;
        Real slope_limit = remaining/std::min(rise,fall);
        Real answer = area ? 0 : minimum ? infinity : -infinity;
        Index wanted = q.count;
        Real epoch = 0;
        for (size_t i=0; i<=echoes.size() && epoch<=to; ++i) {
            Real until = i < echoes.size() ? echoes[i].start : to;
            Real l = std::max(from,epoch), h = std::min(to,until);
            if (l <= h) {
                auto knots = waveform(echoes,i,epoch,bias);
                auto replay = [&](Real a, Real b, Index first, Index count) {
                    if (count <= 0 || (edge && !wanted)) return true;
                    vector<Real> events;
                    for (size_t k=1; k<knots.size(); ++k) {
                        auto [t0,y0] = knots[k-1];
                        auto [t1,y1] = knots[k];
                        Real u = std::max(a,t0), v = std::min(b,t1);
                        if (v < u || (edge && v == u)) continue;
                        auto value = [&](Real x) { return std::lerp(y0,y1,(x-t0)/(t1-t0)); };
                        Real x = value(u), y = value(v);
                        if (edge) {
                            Real left = x-q.level, right = y-q.level;
                            if (std::min(std::abs(left),std::abs(right)) <= residual) return false;
                            if ((left < 0) == (right < 0)) continue;
                            // A sign change is unique only if an omitted wave
                            // cannot reverse the slope. Test both directions.
                            Real slope = std::abs(y-x)/(v-u);
                            if (slope <= slope_limit || remaining > slope*period*1e-12L ||
                                residual > slope*period*1e-6L) return false;
                            if ((q.metric == Metric::Rise) != (left < 0)) continue;
                            events.push_back(std::lerp(u,v,-left/(right-left)));
                        } else if (area) answer += count*(v-u)*std::midpoint(x,y);
                        else if (minimum) answer = std::min({answer,x,y});
                        else answer = std::max({answer,x,y});
                    }
                    if (!events.empty()) {
                        Index n = Index(events.size());
                        if (count <= (wanted-1)/n) wanted -= count*n;
                        else {
                            answer = epoch + (first + (wanted-1)/n)*period + events[(wanted-1)%n];
                            wanted = 0;
                        }
                    }
                    return true;
                };
                auto reduce = [&](Real time) {
                    Index k = Index(std::floor((time-epoch)/period));
                    // Remove the large whole-cycle term before the small
                    // phase offset. At one billion periods, subtracting the
                    // offset first loses bits visible on a 100 ps edge.
                    Real phase = std::fma(-Real(k),period,time)-epoch;
                    if (phase < 0 && k) { --k; phase += period; }
                    if (phase >= period) { ++k; phase -= period; }
                    return std::pair{k,std::clamp(phase,Real(0),period)};
                };
                auto [a,u] = reduce(l);
                auto [b,v] = reduce(h);
                if (!replay(u,a == b ? v : period,a,1)) return false;
                if (a < b && (!replay(0,period,a+1,b-a-1) || !replay(0,v,b,1))) return false;
                if (edge && !wanted) break;
            }
            epoch = until;
        }
        if (edge && wanted) out.status = "no_crossing_in_window";
        else out.value = double(answer);
        return std::isfinite(out.value);
    }
};
} // namespace mirch::line_detail
