#pragma once

#include "query.hpp"
#include "result.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>

namespace mirch::pulse {
using Real = long double;
using Index = std::int64_t;

struct Phase {
    Real u, end, h, tau;

    Real slope() const { return (end-u)/h; }
    Real input(Real t) const { return t == h ? end : u + t*slope(); }
    // 1 - (1-exp(-z))/z, evaluated without subtracting nearly equal terms.
    static Real ramp(Real z) {
        return z < 1e-3L ? z*(.5L + z*(-1.L/6 + z*(1.L/24 + z*(-1.L/120 + z/720))))
                         : 1+std::expm1(-z)/z;
    }
    Real load(Real x, Real t) const {
        if (t == 0) return x;
        const Real z = t/tau, f = -std::expm1(-z);
        if (z > 1) return input(t) + (x-u)*std::exp(-z) - slope()*tau*f;
        return x + (u-x)*f + slope()*t*ramp(z);
    }

    // For short windows the two KCL integrals can almost cancel.
    // Integrate the ramp response locally, keeping the deficit explicit.
    Real short_area(Real x, Real l, Real r, Real a, Real b) const {
        const Real dt = r-l, z = dt/tau;
        const Real lag = (x-u)*std::exp(-l/tau) + slope()*tau*std::expm1(-l/tau);
        const Real mean_ramp = z*(1.L/6 + z*(-1.L/24 + z*(1.L/120 + z*(-1.L/720 + z/5040))));
        const Real du = slope()*dt;
        if (a+b == 0) return dt*a*(lag*(1-ramp(z)) + du*(mean_ramp-.5L));
        return dt*(a*(load(x,l)-lag*ramp(z)+du*mean_ramp) + b*(input(l)+du/2));
    }
};

// The probe a*x + b*u on one phase has at most one stationary point.
// Negate falling-edge probes so that every search is for a rise.
struct Arc {
    Phase p;
    Real x, a, b;
    Real at(Real t) const {
        if (a+b == 0) {
            const Real z = t/p.tau;
            return a*((x-p.u)*std::exp(-z) + p.slope()*p.tau*std::expm1(-z));
        }
        return a*p.load(x,t) + b*p.input(t);
    }
    Real turn() const {
        const Real tail = (a+b)*p.slope();
        const Real initial = a*(p.u-x)/p.tau + b*p.slope();
        if (initial*tail >= 0) return 0;
        return std::min(p.h,p.tau*std::log1p(-initial/tail));
    }
    // The possibly rising portion lies between the minimum and the maximum.
    // Both bounds shift monotonically with cycle number.
    std::pair<Real,Real> arc() const {
        Real t = turn();
        if ((a+b)*p.slope() == 0) return {0,p.h};
        return (a+b)*p.slope() > 0 ? std::pair{t,p.h} : std::pair{Real(0),t};
    }
    bool bound(bool upper, Real level) const {
        auto [l,r] = arc();
        return upper ? at(r) >= level : at(l) < level;
    }
    Real crossing(Real level) const {
        auto [l,r] = arc();
        if (!(at(l) < level && at(r) >= level)) return infinity;
        for (;;) {
            const Real t = std::midpoint(l,r);
            if (t == l || t == r) return r;
            if (at(t) >= level) r = t;
            else l = t;
        }
    }
};

struct Pulse {
    std::array<Phase,4> phases;
    Real delay, period, initial, first, steady, tau;

    Pulse filter(Real initial_voltage, Real time_constant) const {
        Pulse next = *this;
        next.initial = initial_voltage;
        next.tau = time_constant;
        for (auto& p : next.phases) p.tau = time_constant;
        Real lo = phases[0].u;
        next.first = delay ? Phase{lo,lo,delay,time_constant}.load(initial_voltage,delay) : initial_voltage;
        next.steady = next.advance(0,4)/-std::expm1(-period/time_constant);
        return next;
    }

    Real base(Index k) const { return delay + k*period; }
    Real state(Index k) const {
        // The cycle map is x -> exp(-period/tau)*x + offset.
        const Real z = k*period/tau;
        return z < 1 ? first - (steady-first)*std::expm1(-z)
                     : steady + (first-steady)*std::exp(-z);
    }
    Real advance(Real x, int count) const {
        for (int j = 0; j < count; ++j)
            if (phases[j].h) x = phases[j].load(x,phases[j].h);
        return x;
    }

    Index cycle(double t, bool left) const {
        auto past = [&](Index k) { return left ? double(base(k)) >= t : double(base(k)) > t; };
        if (past(0)) return 0;
        Index k = Index((t-delay)/period);
        if (k && past(k)) --k;
        if (!past(k+1)) ++k;
        return k;
    }

    // Over a range of complete cycles, a rising arc contains a crossing
    // precisely when both monotone endpoint tests pass. Each test selects
    // a prefix or suffix of cycles. Intersect them, then rank the events.
    template <class Test>
    Index select(Index begin, Index end, Index& nth, Test valid) const {
        std::array<std::pair<Index,Index>,4> ranges{};
        for (int j = 0; j < 4; ++j) {
            if (!phases[j].h) continue;
            auto& [l,r] = ranges[j];
            l = begin;
            r = end;
            for (bool upper : {false,true}) {
                if (l == r) break;
                const bool first_ok = valid(j,l,upper);
                if (first_ok == valid(j,r-1,upper)) {
                    if (!first_ok) r = l;
                    continue;
                }
                Index low = l, high = r-1;
                while (high-low > 1) {
                    Index mid = std::midpoint(low,high);
                    if (valid(j,mid,upper) == first_ok) low = mid;
                    else high = mid;
                }
                if (first_ok) r = high;
                else l = high;
            }
        }
        auto before = [&](Index k) {
            Index count = 0;
            for (auto [l,r] : ranges) count += std::clamp(k,l,r)-l;
            return count;
        };
        if (before(end) < nth) {
            nth -= before(end);
            return end;
        }
        while (end-begin > 1) {
            Index mid = std::midpoint(begin,end);
            if (before(mid) >= nth) end = mid;
            else begin = mid;
        }
        nth -= before(begin);
        return begin;
    }

    bool measure(const Query& q, Real a, Real b, Result& result, Real* full = nullptr) const {
        const bool edge = q.metric == Metric::Rise || q.metric == Metric::Fall;
        const bool value = q.metric == Metric::Value;
        const bool area = q.metric == Metric::Integral;
        const bool peak = q.metric == Metric::Max || q.metric == Metric::Min;
        if (!edge && !value && !peak && !area) return false;
        const double from = value ? q.at : q.from, to = value ? q.at : q.to;
        Real level = q.level;
        if (q.metric == Metric::Fall) { a = -a; b = -b; level = -level; }
        // An exponential approach can round to a rail long before the
        // next corner. It never actually arrives at that rail.
        if (edge && a && !b) {
            const Real low = a*phases[0].u, high = a*phases[0].end;
            if (level <= std::min({low,high,a*initial}) ||
                level >= std::max({low,high,a*initial})) {
                result = {unit(q),0,"no_crossing_in_window"};
                return true;
            }
        }
        // A pure resistor-drop probe has a special zero. For an initial
        // voltage inside the rails, after the first ramp x is strictly
        // between them. The drop never crosses zero on a hold, even if
        // its exponentially small magnitude rounds away. Each subsequent
        // ramp has exactly one such crossing in its own direction.
        const bool zero_drop = edge && a+b == 0 && level == 0;
        if (zero_drop && phases[0].u != phases[0].end &&
            (initial-phases[0].u)*(initial-phases[0].end) > 0) return false;
        Index nth = q.count;
        Real answer = q.metric == Metric::Min ? infinity : -infinity;
        const bool narrow = area && a && to-from < 1e-3L*tau;
        Real drive_area = 0, start_x = 0, end_x = 0, local_area = 0;
        bool seen = false;
        auto visit = [&](Phase p, Real x, Real base) {
            if (!p.h || double(base) > to || double(base+p.h) < from) return;
            Arc arc{p,x,a,b};
            if (edge) {
                if (!nth) return;
                Real hit;
                if (zero_drop) {
                    if (a*p.slope() >= 0 || (base == delay && initial == p.u) ||
                        base >= to) return;
                    hit = tau*std::log1p((x-p.u)/(p.slope()*tau));
                    hit = std::clamp(hit,Real(0),p.h);
                } else hit = arc.crossing(level);
                const double t = double(base+hit);
                if (t >= from && t <= to && --nth == 0) answer = t;
                return;
            }
            auto local = [&](double t) {
                if (t <= double(base)) return Real(0);
                if (t >= double(base+p.h)) return p.h;
                return Real(t)-base;
            };
            const Real l = local(from), r = local(to);
            if (area) {
                if (narrow) local_area += p.short_area(x,l,r,a,b);
                if (!seen) start_x = p.load(x,l);
                end_x = p.load(x,r);
                drive_area += (r-l)*(p.input(l)+p.input(r))/2;
            } else if (value) {
                answer = arc.at(l);
            } else {
                for (Real t : {l,r,std::clamp(arc.turn(),l,r)})
                    answer = q.metric == Metric::Min ? std::min(answer,arc.at(t))
                                                     : std::max(answer,arc.at(t));
            }
            seen = true;
        };
        const Real low = phases[0].u;
        visit({low,low,delay,tau}, initial, 0);
        auto visit_cycle = [&](Index k) {
            Real offset = 0, x = state(k);
            for (auto p : phases) {
                if (!p.h) continue;
                visit(p,x,base(k)+offset);
                x = p.load(x,p.h);
                offset += p.h;
            }
        };
        if (to >= delay) {
            const Index first_k = cycle(from,true), last_k = cycle(to,false);
            visit_cycle(first_k);
            if (last_k > first_k + 1) {
                if (edge && nth) {
                    const Index k = select(first_k+1,last_k,nth,[&](int j, Index i, bool upper) {
                        if (zero_drop) return a*phases[j].slope() < 0;
                        return Arc{phases[j],advance(state(i),j),a,b}.bound(upper,level);
                    });
                    if (k != last_k) {
                        visit_cycle(k);
                        if (nth) return false; // arithmetic disagreed with the rank
                    }
                } else if (peak) {
                    // At each fixed phase the value is monotone over cycles.
                    visit_cycle(first_k+1);
                    if (last_k > first_k+2) visit_cycle(last_k-1);
                } else if (area) {
                    const Index n = last_k-first_k-1;
                    if (narrow) {
                        // Average n cycle starts geometrically. Every phase
                        // area is affine in its initial voltage.
                        const Real z = period/tau;
                        const Real fraction = (Phase::ramp(n*z)-Phase::ramp(z))/(1-Phase::ramp(z));
                        Real x = state(first_k+1);
                        x += (steady-x)*fraction;
                        for (auto p : phases) if (p.h) {
                            local_area += n*p.short_area(x,0,p.h,a,b);
                            x = p.load(x,p.h);
                        }
                    } else {
                        for (auto p : phases) drive_area += n*p.h*(p.u+p.end)/2;
                    }
                }
            }
            if (last_k > first_k) visit_cycle(last_k);
        }
        if (area && to == from) {
            answer = 0;
        } else if (narrow) {
            answer = local_area;
        } else if (area) {
            // Integrated KCL gives integral(x) = integral(u) - tau*delta(x).
            answer = (a+b)*drive_area - a*tau*(end_x-start_x);
        }
        if (full) *full = answer;
        result.unit = unit(q);
        if (edge && nth) result.status = "no_crossing_in_window";
        else result.value = answer;
        return std::isfinite(result.value) && (seen || edge);
    }
};
} // namespace mirch::pulse
