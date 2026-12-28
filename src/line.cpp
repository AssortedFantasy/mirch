#include "magnetics.hpp"
#include "analysis.hpp"
#include "linear.hpp"
#include "stamp.hpp"
#include "bias.hpp"
#include "dc_sweep.hpp"

#include <algorithm>
#include <cmath>
#include <map>

namespace mirch {
Circuit dc_network(const Circuit& c) {
    // At DC both port voltages agree and the two port currents sum to
    // zero. A unity-gain E row imposes the voltage constraint while its
    // branch unknown holds the near current. An internal G stamp reading
    // that *branch* column injects the same current into the far port.
    if (!c.cascades.empty())
        throw Error("E_LINE", "Distributed cascades require AC analysis.");
    Circuit dc = c;
    for (size_t k=0; k<c.devices.size(); ++k) {
        if (c.devices[k].kind != Kind::T) continue;
        auto& e = dc.devices[k];
        e.kind = Kind::E;
        e.value = 1;
        e.branch = dc.size();
        dc.names.push_back("i(" + e.name + ")");
        Device g;
        g.kind = Kind::G;
        g.value = -1;
        g.pin = {e.pin[2],e.pin[3],e.branch,-1};
        g.name = e.name;
        g.origin = e.origin;
        dc.devices.push_back(std::move(g));
    }
    return dc;
}

namespace {

// For each end let v be its differential voltage and i the current into
// the line. Store a = v - Zi (twice the incoming wave). This is a Norton
// injection a/Z in parallel with Z. After one flight the other end sees
// v + Zi = 2v - a. No assumption about either port's reference potential.
struct Port {
    int p, n;
    double z, delay, bias;
    double voltage(const Vec& x) const { return get(x,p) - get(x,n); }
};

struct Bias {
    Vec x;
    vector<Port> ports;
};

Bias bias(const Circuit& c, Stats& stats, Vec* near = nullptr) {
    Circuit dc = dc_network(c);
    if (dc.size() == c.size()) throw Error("E_LINE", "Expected a transmission line.");
    Bias result;
    result.x = op(dc, stats);
    if (near) near->assign(result.x.begin() + c.size(),result.x.end());
    int aux = c.size();
    for (const auto& d : c.devices) {
        if (d.kind != Kind::T) continue;
        double zi = d.value * result.x[aux++];
        for (int j : {0,2}) {
            Port p{d.pin[j], d.pin[j+1], d.value, d.td, 0};
            p.bias = p.voltage(result.x) + (j ? zi : -zi);
            result.ports.push_back(p);
        }
    }
    result.x.resize(c.size());
    return result;
}

[[noreturn]] void resolution() {
    throw Error("E_TIME_RESOLUTION", "Transmission line corners cannot be separated in time. "
                "Widen the edges, increase TD or shorten the run.");
}

// Two distinct launch times can round to one arrival after adding TD.
// Permit only roundoff-sized differences. A real collapsed transition is
// a time-resolution failure, including when the user's tolerance is loose.
bool same_voltage(double a, double b) {
    double scale = std::max({1.,std::abs(a),std::abs(b)});
    return std::abs(a-b) <= 128*std::numeric_limits<double>::epsilon()*scale;
}

// For storage or nonlinear terminations use the method of steps. Each
// accepted point extends both incoming PWL histories. A rejected trial
// never touches them. The earliest known last knot is t + min(TD), so
// no step can outrun the certified history even when maxstep is infinite.
void delayed(Circuit& network, const Bias& dc, const Sample& sample, Stats& stats,
             const Sample& jump, const UnresolvedSample& unresolved) {
    const size_t start = network.devices.size();
    for (const auto& p : dc.ports) {
        Device d;
        d.kind = Kind::I;
        d.name = "line input";
        d.pin = {p.n,p.p,-1,-1};
        d.source.wave = Wave::PWL;
        d.source.args = {0,p.bias/p.z};
        network.devices.push_back(std::move(d));
    }
    Vec voltage(dc.ports.size());
    double launch = 0;
    transient(network, [&](double t, const Vec& x) {
        launch = t;
        if (t == 0) {
            // The Norton network can have several nonlinear operating points.
            // Starting it on a different branch would create a fictitious edge.
            for (int i=0; i<network.size(); ++i) {
                double atol = network.opt.atol * (i < network.nodes ? 1 : 1e-3);
                if (std::abs(x[i]-dc.x[i]) > atol + network.opt.rtol*std::abs(dc.x[i]))
                    throw Error("E_LINE", "Inconsistent delayed network DC bias at " + network.names[i]);
            }
        }
        if (t < network.opt.stop) {
            for (size_t j=0; j<dc.ports.size(); ++j) {
                const auto& p = dc.ports[j];
                auto& history = network.devices[start+(j^1)].source.args;
                if (history[history.size()-2] >= network.opt.stop) continue;
                double arrival = t+p.delay;
                if (!(arrival > t && std::isfinite(arrival))) resolution();
                double input = network.devices[start+j].source.at(t,0);
                voltage[j] = p.voltage(x);
                double out = 2*(voltage[j]/p.z) - input;
                if (!std::isfinite(out)) throw Error("E_LINE", "Nonfinite delayed line current.");
                if (arrival == history[history.size()-2]) {
                    if (!same_voltage(history.back()*p.z,out*p.z)) resolution();
                    continue;
                }
                // Extend a constant segment, preserving the last known
                // arrival for the causality constraint.
                if (history.size() >= 4 && out == history.back() && out == history[history.size()-3]) {
                    history[history.size()-2] = arrival;
                    continue;
                }
                if (history.size() >= 2048) {
                    size_t half = (history.size()/4)*2;
                    if (history[half] <= t)
                        history.erase(history.begin(), history.begin()+half);
                }
                history.push_back(arrival);
                history.push_back(out);
            }
        }
        sample(t,x);
    }, stats, [&](double t, const Vec& x) {
        // The outgoing PWL history has only one value per launch time.
        // A local current jump is fine if the port voltage stays continuous.
        for (size_t j=0; j<dc.ports.size(); ++j) {
            const auto& p = dc.ports[j];
            if (t+p.delay < network.opt.stop && !same_voltage(voltage[j],p.voltage(x)))
                throw Error("E_LINE", "Cannot propagate an instantaneous port voltage jump.");
        }
        if (jump) jump(t,x);
    }, [&](double end, const Vec& changes, const Vec& mean) {
        for (const auto& p : dc.ports)
            if (launch+p.delay < network.opt.stop && p.voltage(changes) != 0)
                throw Error("E_LINE", "Cannot propagate an unresolved port voltage change.");
        if (unresolved) unresolved(end,changes,mean);
    });
    stats.method = "line-sdirk2";
}

struct Segment {
    double start = 0, value = 0, slope = 0;
    double at(double t) const { return std::fma(slope,t-start,value); }
};
struct Arrival {
    size_t port;
    Segment signal;
};
struct Driver {
    const Device* d;
    double next = 0, slope = 0;
};

// Between corners a resistive multiport has a constant matrix. Solve for
// absolute voltages and their right derivatives, then schedule only changes
// of outgoing slope. Absolute values at the corners prevent a tiny residual
// slope from integrating across a long quiescent interval.
void events(const Circuit& network, const Bias& dc, const Sample& sample, Stats& stats) {
    const auto& opt = network.opt;
    vector<Driver> drivers;
    for (const auto& d : network.devices)
        if (d.kind == Kind::V || d.kind == Kind::I) drivers.push_back({&d});
    System system;
    stamp(network, Vec(network.size()), 0, system);
    Linear linear;
    System verify;
    Vec currents;
    std::map<double,vector<Arrival>> calendar;
    vector<Segment> incoming;
    for (const auto& p : dc.ports) incoming.push_back({0,p.bias,0});
    Vec outgoing(dc.ports.size()), last_arrival(outgoing.size());
    Vec x(network.size()), rate(network.size()), previous(network.size()), between(network.size());
    stats.method = "line-pwl";
    double t = 0, last = 0;
    auto emit = [&](double time, const Vec& y) {
        if (time && ++stats.steps > opt.maxsteps)
            throw Error("E_STEPS", "Transmission line step limit reached. Check TD, maxstep and duration.");
        sample(time,y);
    };
    for (;;) {
        std::fill(x.begin(), x.end(), 0);
        std::fill(rate.begin(), rate.end(), 0);
        auto inject = [&](int index, double value, double slope) {
            if (index < 0) return;
            x[index] += value;
            rate[index] += slope;
        };
        double next = opt.stop;
        for (auto& driver : drivers) {
            const auto& d = *driver.d;
            double v = d.source.at(t,d.value);
            if (driver.next == t && t < opt.stop) {
                driver.next = d.source.next(t);
                driver.slope = driver.next == infinity ? 0 :
                    (d.source.at(driver.next,d.value)-v)/(driver.next-t);
            }
            next = std::min(next, driver.next);
            if (d.kind == Kind::V) inject(d.branch,v,driver.slope);
            else {
                inject(d.pin[0],-v,-driver.slope);
                inject(d.pin[1],v,driver.slope);
            }
        }
        if (!calendar.empty() && calendar.begin()->first == t) {
            for (const auto& a : calendar.begin()->second) incoming[a.port] = a.signal;
            calendar.erase(calendar.begin());
        }
        for (size_t j=0; j<dc.ports.size(); ++j) {
            const auto& p = dc.ports[j];
            double v = incoming[j].at(t)/p.z, slope = incoming[j].slope/p.z;
            inject(p.p,v,slope);
            inject(p.n,-v,-slope);
        }
        linear.solve(system.df,x,stats);
        // A small matrix residual can hide a lost voltage difference
        // across a near-short. Check KCL with actual terminal currents.
        stamp(network,x,t,verify,&currents);
        for (size_t j=0; j<dc.ports.size(); ++j) {
            const auto& p = dc.ports[j];
            double amps = incoming[j].at(t)/p.z;
            if (p.p >= 0) { verify.f[p.p] -= amps; currents[p.p] += std::abs(amps); }
            if (p.n >= 0) { verify.f[p.n] += amps; currents[p.n] += std::abs(amps); }
        }
        for (int i=0; i<network.nodes; ++i)
            if (!std::isfinite(currents[i]) || !(std::abs(verify.f[i]) <=
                0.5*(1e-3*opt.atol + opt.rtol*currents[i])))
                throw Error("E_RESIDUAL", "Line network current balance failed at " + network.names[i] +
                            ". Check extreme admittance ratios and small voltage drops.");
        if (opt.maxstep < t-last) {
            for (double s=last; t-s > opt.maxstep;) {
                double end = s + opt.maxstep;
                if (end >= t) break;
                if (end <= s) resolution();
                for (int i=0; i<network.size(); ++i)
                    between[i] = std::lerp(previous[i],x[i],(end-last)/(t-last));
                emit(end,between);
                s = end;
            }
        }
        emit(t,x);
        if (t == opt.stop) return;
        linear.solve(system.df,rate,stats);
        for (size_t j=0; j<dc.ports.size(); ++j) {
            const auto& p = dc.ports[j];
            double slope = 2*p.voltage(rate)-incoming[j].slope;
            if (slope == outgoing[j]) continue;
            outgoing[j] = slope;
            double when = t+p.delay;
            if (when > opt.stop) continue;
            if (!(when > t)) resolution();
            double value = 2*p.voltage(x)-incoming[j].at(t);
            if (!std::isfinite(slope) || !std::isfinite(value))
                throw Error("E_LINE", "Nonfinite outgoing wave. Check parameters and gains.");
            auto& due = calendar[when];
            if (last_arrival[j] == when) {
                auto item = std::find_if(due.begin(),due.end(),
                    [j](const Arrival& a) { return a.port == (j^1); });
                if (item == due.end()) resolution();
                // An input corner and its delayed copy may differ by
                // one ulp before the next flight and coincide after it.
                // Bound the associated voltage uncertainty both by the
                // slope over that ulp and by 1% of the absolute budget.
                double ulp = std::nextafter(when,infinity)-when;
                double shift = std::abs(item->signal.slope)*ulp;
                if (!same_voltage(item->signal.value,value) &&
                    std::abs(item->signal.value-value) > std::min(0.01*opt.atol,2*shift))
                    resolution();
                item->signal = {when,value,slope};
            } else {
                due.push_back({j^1,{when,value,slope}});
                last_arrival[j] = when;
            }
        }
        if (!calendar.empty()) next = std::min(next,calendar.begin()->first);
        if (!(next > t)) resolution();
        previous.swap(x);
        last = t;
        t = next;
    }
}
} // namespace

Vec line_op(const Circuit& c, Stats& stats, Vec& near) {
    return bias(c,stats,&near).x;
}

Vec line_op(const Circuit& c, Stats& stats) {
    return bias(c,stats).x;
}

void line(const Circuit& c, const Sample& sample, Stats& stats, bool generic,
          const Sample& jump, const UnresolvedSample& unresolved) {
    if (c.opt.given || c.opt.analysis != Analysis::Tran)
        throw Error("E_LINE", "Use .tran init=op for transmission line transients.");
    auto dc = bias(c,stats);
    Circuit network = c;
    filter_devices(network, [](const Device& d) { return d.kind == Kind::T; });
    for (const auto& d : network.devices) {
        if (d.source.wave != Wave::DC && d.source.wave != Wave::PWL && d.source.wave != Wave::Pulse)
            throw Error("E_LINE", d.name + " requires a DC, PWL or PULSE drive.");
        if (d.kind != Kind::R && d.kind != Kind::V && d.kind != Kind::I &&
            d.kind != Kind::G && d.kind != Kind::E) generic = true;
    }
    for (const auto& p : dc.ports) {
        Device r;
        r.name = "line shunt";
        r.kind = Kind::R;
        r.pin = {p.p,p.n,-1,-1};
        r.value = p.z;
        network.devices.push_back(std::move(r));
    }
    if (generic) delayed(network,dc,sample,stats,jump,unresolved);
    else events(network,dc,sample,stats);
}
} // namespace mirch
