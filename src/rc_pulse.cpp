#include "analysis.hpp"
#include "pulse_load.hpp"
#include "settling.hpp"
#include <algorithm>
#include <cmath>

namespace mirch {
namespace {
using namespace pulse;

struct Branch {
    Real input = 0, shunt = 0, cap = 0, ic = 0;

    // KCL gives G*x + C*dx/dt = gin*u. A node has either one time
    // constant or an instantaneous divider. Multiple R and C are fine.
    // Return a scale for contact tests before same-pole terms cancel.
    Real add(Signal& s, Real factor, Real low, Real peak, bool given, bool current) const {
        const Real g = input+shunt;
        const Real gain = input/g;
        // For source current avoid subtracting two nearly equal voltages
        // across a stiff resistor. factor includes gin and source polarity.
        s.direct += factor * (current ? -shunt/g : gain);
        if (cap)
            s.add(cap/g, factor*gain, given ? factor*(ic-gain*low) : 0);
        Real rail = std::max(gain*peak, cap && given ? std::abs(ic) : Real(0));
        return std::abs(factor)*(rail + (current ? peak : 0));
    }
};

int grounded(const Device& d) {
    return std::min(d.pin[0],d.pin[1]) < 0 ? std::max(d.pin[0],d.pin[1]) : -1;
}
} // namespace

bool rc_pulse(const Circuit& c, Results& results, Stats& stats) {
    if (c.opt.analysis != Analysis::Tran || !c.cascades.empty()) return false;
    const Device* v = nullptr;
    for (const auto& d : c.devices) {
        if (d.kind == Kind::V) {
            if (v || d.source.wave != Wave::Pulse) return false;
            v = &d;
        } else if ((d.kind != Kind::R && d.kind != Kind::C) || !(d.value > 0)) {
            return false;
        }
    }
    if (!v || grounded(*v) < 0) return false;
    const int in = grounded(*v), sign = v->pin[0] == in ? 1 : -1;
    const auto& args = v->source.args;
    if (args.size() != 7) return false;
    const Real lo = sign*args[0], hi = sign*args[1], delay = args[2];
    const Real rise = args[3], fall = args[4], width = args[5], period = args[6];
    Real rest = period-rise-width-fall;
    const Real eps = std::numeric_limits<double>::epsilon();
    if (std::abs(rest) <= 2*eps*period) rest = 0;
    if (!(rise > 0 && fall > 0 && width >= 0 && rest >= 0 && period > 0)) return false;
    // Work in cycle-local time. If rounding absolute breakpoints could
    // collapse phases or exceed the requested voltage tolerance, defer.
    const Real resolution = eps*(c.opt.stop + period + delay);
    const Real tolerance = c.opt.atol + c.opt.rtol*std::max(std::abs(lo),std::abs(hi));
    if (resolution*std::abs(hi-lo) > tolerance*std::min(rise,fall)) return false;
    for (Real h : {rise,fall,width,rest})
        if (h && h <= 4*resolution) return false;

    Pulse drive{{{{lo,hi,rise,1},{hi,hi,width,1},{hi,lo,fall,1},{lo,lo,rest,1}}},
                delay,period,lo,lo,lo,1};
    vector<Branch> loads(c.nodes);
    Signal supply;
    for (const auto& d : c.devices) {
        if (d.kind == Kind::V) continue;
        int a = d.pin[0], b = d.pin[1];
        if (d.kind == Kind::C) {
            int p = grounded(d);
            if (p < 0 || p == in) return false;
            auto& x = loads[p];
            const Real initial = p == a ? d.ic : -d.ic;
            if (c.opt.given && x.cap && initial != x.ic) return false;
            x.cap += d.value;
            x.ic = initial;
        } else {
            if (a == b) continue;
            if (b == in || b < 0) std::swap(a,b);
            Real g = 1.L/d.value;
            if (!std::isfinite(g)) return false;
            if ((a == in && b < 0) || (a < 0 && b == in)) supply.direct -= sign*g;
            else if (a == in) loads[b].input += g;
            else if (a < 0) loads[b].shunt += g;
            else return false;
        }
    }
    const Real peak = std::max(std::abs(lo),std::abs(hi));
    Real supply_scale = std::abs(supply.direct)*peak;
    const bool current = std::any_of(c.queries.begin(), c.queries.end(),
                                     [](const Query& q) { return q.current; });
    for (int j=0; j<c.nodes; ++j) {
        const auto& x = loads[j];
        if (j == in) continue;
        if (!(x.input+x.shunt > 0)) return false;
        if (current && x.input)
            supply_scale += x.add(supply,sign*x.input,lo,peak,c.opt.given,true);
    }
    supply.collect();
    bool spectrum = false;
    Results output(c.queries.size());
    for (size_t j=0; j<c.queries.size(); ++j) {
        const auto& q = c.queries[j];
        Signal voltage;
        Real scale = 0;
        if (q.current) {
            if (q.index != v->branch || q.negative != -1) return false;
            scale = supply_scale;
        } else {
            auto add = [&](int p, int factor) {
                if (p == in) {
                    voltage.direct += factor;
                    scale += peak;
                } else if (p >= 0)
                    scale += loads[p].add(voltage,factor,lo,peak,c.opt.given,false);
            };
            add(q.index,1);
            add(q.negative,-1);
            voltage.collect();
        }
        const Signal& signal = q.current ? supply : voltage;
        auto measure = [&](const Query& probe, Result& r) {
            return signal.measure(drive,*v,c.opt,probe,r,spectrum);
        };
        if (q.metric == Metric::Settled) {
            if (!settle_suffix(q,output[j],scale,period,measure)) return false;
        } else if (!measure(q,output[j])) return false;
    }
    stats.method = spectrum ? "pulse-rc-spectrum" : "pulse-rc";
    results = std::move(output);
    return true;
}
} // namespace mirch
