#include "pulse_load.hpp"
#include "extraction/periodic.hpp"
#include <algorithm>
#include <cmath>

namespace mirch::pulse {

void Signal::add(Real tau, Real weight, Real initial) {
    if (!weight && !initial) return;
    if (poles.empty() || poles.back().tau != tau) poles.push_back({tau,0,0});
    poles.back().weight += weight;
    poles.back().initial += initial;
    if (!poles.back().weight && !poles.back().initial) poles.pop_back();
}

void Signal::collect() {
    if (poles.size() < 2) return;
    std::sort(poles.begin(),poles.end(),[](Pole a, Pole b) { return a.tau < b.tau; });
    auto sorted = std::move(poles);
    poles.clear();
    for (auto p : sorted) add(p.tau,p.weight,p.initial);
}

namespace {
struct Sum {
    Real sum = 0, error = 0;
    void add(Real x) {
        Real total = sum+x;
        error += std::abs(sum) >= std::abs(x) ? (sum-total)+x : (x-total)+sum;
        sum = total;
    }
    Real value() const { return sum+error; }
};

// At an ordinary startup each normalized load begins at the low rail.
// A rising ramp starts with x >= u, so (x-u)' has negative initial
// slope and decays toward zero without changing sign. At the high
// hold x <= u, so (x-u)' is positive. Signs reverse for the other
// two phases. Every branch contributes the same sign on each phase,
// including the current through a direct resistive shunt.
class Rail {
    struct Load { Pole pole; Real first, steady; };
    vector<Load> loads;
    const Pulse& drive;
    const Real direct;
    int low_sign = 0;
    bool charged = false;

    static Real propagate(const Pole& p, Real residual, const Phase& phase, Real t) {
        if (!t) return residual;
        const Real z = t/p.tau;
        return residual*std::exp(-z) + p.weight*phase.slope()*p.tau*std::expm1(-z);
    }

    Real at(Index k, int j, const Phase& phase, Real t, Real level = 0) const {
        Sum answer;
        answer.add(direct*phase.input(t)-level);
        for (const auto& [p,first,steady] : loads) {
            Real d = p.initial;
            if (j >= 0) {
                const Real z = k*drive.period/p.tau;
                d = z < 1 ? first - (steady-first)*std::expm1(-z)
                          : steady + (first-steady)*std::exp(-z);
                for (int i=0; i<j; ++i)
                    d = propagate(p,d,drive.phases[i],drive.phases[i].h);
            }
            answer.add(propagate(p,d,phase,t));
        }
        return answer.value();
    }

public:
    Rail(const Pulse& drive, const Signal& s) : drive(drive), direct(s.direct) {}

    bool prepare(const Signal& s) {
        const Real swing = drive.phases[0].end - drive.phases[0].u;
        if (!swing) return false;
        // Solve once for the periodic low-corner deficit of a unit pulse.
        // Avoid subtracting a large DC offset when the low hold is long.
        auto unit = drive;
        for (auto& phase : unit.phases) {
            phase.u = phase.u == drive.phases[0].u ? 0 : 1;
            phase.end = phase.end == drive.phases[0].u ? 0 : 1;
        }
        int trend = 0;
        for (auto p : s.poles) {
            Real high = swing*p.weight;
            if (!high || p.initial < std::min(Real(0),high) ||
                p.initial > std::max(Real(0),high)) return false;
            int sign = high > 0 ? 1 : -1;
            if (low_sign && low_sign != sign) return false;
            low_sign = sign;
            charged |= p.initial != 0;
            Real first = p.initial*std::exp(-drive.delay/p.tau);
            Real steady = high*unit.filter(0,p.tau).steady;
            // Fixed-phase values must move monotonically over cycles.
            // Mixed startup directions use the general spectrum search.
            int direction = p.initial == 0 ? sign : (steady > first)-(steady < first);
            if (!direction || (trend && trend != direction)) return false;
            trend = direction;
            loads.push_back({p,first,steady});
        }
        return !loads.empty();
    }

    bool measure(const Query& q, Result& result) const {
        bool edge = q.metric == Metric::Rise || q.metric == Metric::Fall;
        bool maximum = q.metric == Metric::Max;
        if (!edge && !maximum && q.metric != Metric::Min) return false;
        Index nth = q.count;
        Real best = maximum ? -infinity : infinity;
        auto reached = [&](Index k,int j,const Phase& phase,Real t) {
            Real v = at(k,j,phase,t,q.level);
            // No finite hold reaches its asymptote. Preserve its sign
            // even if every decaying contribution has underflowed.
            if (v == 0 && direct*phase.input(t) == q.level) {
                if (j < 0 || (j == 0 && t == 0))
                    v = k || charged ? low_sign : 0;
                else if (j == 1 || (j == 0 && t == phase.h) || (j == 2 && t == 0))
                    v = -low_sign;
                else if (j == 3 || (j == 2 && t == phase.h))
                    v = low_sign;
            }
            return q.metric == Metric::Rise ? v >= 0 : v <= 0;
        };
        auto visit = [&](Index k,int j,const Phase& phase,Real base) {
            if (!phase.h || double(base) > q.to || double(base+phase.h) < q.from) return;
            if (!edge) {
                for (double t : {q.from,q.to}) {
                    const Real local = t <= double(base) ? 0 :
                                       t >= double(base+phase.h) ? phase.h : t-base;
                    const Real value = at(k,j,phase,local);
                    best = maximum ? std::max(best,value) : std::min(best,value);
                }
                return;
            }
            if (!nth || base >= q.to || reached(k,j,phase,0) || !reached(k,j,phase,phase.h)) return;
            Real l = 0, r = phase.h;
            while (double(base+l) != double(base+r)) {
                const Real m = std::midpoint(l,r);
                if (m == l || m == r) break;
                if (reached(k,j,phase,m)) r = m;
                else l = m;
            }
            double time = double(base+r);
            if (time >= q.from && time <= q.to && --nth == 0) best = time;
        };
        const Real low = drive.phases[0].u;
        visit(0,-1,{low,low,drive.delay,1},0);
        auto cycle = [&](Index k) {
            Real offset = 0;
            for (int j=0; j<4; ++j) {
                const auto& phase = drive.phases[j];
                visit(k,j,phase,drive.base(k)+offset);
                offset += phase.h;
            }
        };
        if (q.to >= drive.delay) {
            Index begin = drive.cycle(q.from,true), end = drive.cycle(q.to,false);
            cycle(begin);
            if (end > begin+1) {
                if (edge && nth) {
                    Index k = drive.select(begin+1,end,nth,[&](int j,Index i,bool upper) {
                        const auto& phase = drive.phases[j];
                        return upper == reached(i,j,phase,upper ? phase.h : 0);
                    });
                    if (k < end) {
                        cycle(k);
                        if (nth) return false;
                    }
                } else if (!edge) {
                    cycle(begin+1);
                    cycle(end-1);
                }
            }
            if (end > begin) cycle(end);
        }
        result = {unit(q)};
        if (edge && nth) result.status = "no_crossing_in_window";
        else result.value = double(best);
        return std::isfinite(result.value);
    }
};

// Linearity applies to point values and areas, never to the locations
// of crossings or peaks. For pure capacitor currents the area is exactly
// minus capacitance times voltage change, including the startup transient.
bool linear(const Signal& s, const Pulse& drive, const Query& q, Result& result) {
    Sum sum;
    Result r;
    Real x;
    if (s.direct) {
        if (!drive.measure(q,0,s.direct,r,&x)) return false;
        sum.add(x);
    }
    for (auto [tau,w,initial] : s.poles) {
        if (!w) {
            if (q.metric == Metric::Value) sum.add(initial*std::exp(-q.at/tau));
            else sum.add(-initial*tau*std::exp(-q.from/tau)*std::expm1((Real(q.from)-q.to)/tau));
            continue;
        }
        auto branch = drive.filter(drive.phases[0].u + initial/w,tau);
        if (!branch.measure(q,w,-w,r,&x)) return false;
        sum.add(x);
    }
    result = {unit(q), double(sum.value())};
    return std::isfinite(result.value);
}

// For opposing weights or mixed startup directions, use the extracted
// solver's bounded search over blocks of complete cycles.
bool mixed(const Signal& s, const Pulse& drive, const Device& v, const Options& opt,
           const Query& q, Result& result) {
    if (!extraction::Periodic::supported(v.source.args,opt)) return false;
    const Real lo = drive.phases[0].u, swing = drive.phases[0].end-lo;
    extraction::Spectrum initial, step;
    initial.constant = s.direct*lo;
    step.constant = s.direct*swing;
    Sum start, change;
    start.add(initial.constant);
    change.add(step.constant);
    for (auto [tau,w,residual] : s.poles) {
        initial.add(1/tau,residual);
        step.add(1/tau,-w*swing);
        start.add(residual);
        change.add(-w*swing);
    }
    if (!initial.finish(start.value()) || !step.finish(change.value())) return false;
    return extraction::Periodic(initial,step,v.source.args,opt).measure(q,result);
}
} // namespace

// Equal time constants can cancel a differential probe's forced
// response exactly, leaving only the IC difference.
bool free_decay(Real tau, Real initial, const Query& q, Result& result) {
    result = {unit(q)};
    if (q.metric == Metric::Rise || q.metric == Metric::Fall) {
        const Real ratio = initial ? q.level/initial : 0;
        if ((q.metric == Metric::Rise) == (initial < 0) && ratio > 0 && ratio < 1) {
            const double t = double(-tau*std::log(ratio));
            if (q.count == 1 && q.from <= t && t <= q.to) {
                result.value = t;
                return true;
            }
        }
        result.status = "no_crossing_in_window";
    } else if (q.metric == Metric::Min || q.metric == Metric::Max) {
        const Real t = (q.metric == Metric::Max) == (initial > 0) ? q.from : q.to;
        result.value = double(initial*std::exp(-t/tau));
    } else return false;
    return std::isfinite(result.value);
}

bool Signal::measure(const Pulse& drive, const Device& v, const Options& opt,
                     const Query& q, Result& result, bool& spectrum) const {
    if (poles.empty()) return drive.measure(q,0,direct,result);
    if (poles.size() == 1 && poles[0].weight && (!q.current || !direct)) {
        const auto& p = poles[0];
        auto branch = drive.filter(drive.phases[0].u+p.initial/p.weight,p.tau);
        if (branch.measure(q,p.weight,direct-p.weight,result)) return true;
    }
    if (q.metric == Metric::Value || q.metric == Metric::Integral)
        return linear(*this,drive,q,result);
    if (poles.size() == 1 && !poles[0].weight && !direct)
        return free_decay(poles[0].tau,poles[0].initial,q,result);
    if (q.current) {
        Rail rail(drive,*this);
        if (rail.prepare(*this) && rail.measure(q,result)) return true;
    }
    spectrum = true;
    if (mixed(*this,drive,v,opt,q,result)) return true;
    bool edge = q.metric == Metric::Rise || q.metric == Metric::Fall;
    result = {unit(q),0,edge ? "uncertain_crossing" : "uncertain_extremum"};
    return true;
}
} // namespace mirch::pulse
