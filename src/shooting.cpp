#include "shooting.hpp"

#include "dc.hpp"
#include "device_plan.hpp"
#include "linear.hpp"
#include "storage.hpp"
#include "transient_feedback.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <numbers>

namespace mirch {
namespace {

void require(bool ok, const string& why) {
    if (!ok) throw Error("E_PSS",why);
}

bool turns(double n) {
    return n >= .5 && n < 1e9 && std::abs(n-std::round(n)) <= 16*std::numeric_limits<double>::epsilon()*n;
}

void validate(const Circuit& c, const Shooting& p) {
    require(c.opt.analysis == Analysis::Tran && !c.prebias && !c.opt.projected() && c.cascades.empty(),
            "Use a transient experiment with SDIRK2, without prebias or cascades.");
    require(c.size() > 0 && c.size() <= 128, "Dense shooting requires 1 to 128 unknowns.");
    require(p.warmup >= 0 && p.warmup <= c.opt.stop, "Warmup must fit inside the transient window.");
    if (p.phase >= 0)
        require(p.period == 0 && p.warmup > 0 && p.phase < c.nodes,
                "An oscillator needs a phase node and positive warmup.");
    else
        require(p.period > 0 && std::isfinite(1/p.period) && (!p.warmup || turns(p.warmup/p.period)),
                "Use a positive period and a whole number of warmup cycles.");
    if (p.source>=0) {
        require(p.phase<0 && p.probe>=0 && p.probe<c.nodes && p.source<int(c.devices.size()),
                "Periodic response needs a driven orbit and voltage probe.");
        const auto& d = c.devices[p.source];
        if (p.noise)
            require(d.kind==Kind::R && d.value>0 && !d.model.noiseless && !c.has_parallel,
                    "Request one positive thermal resistor with explicit independent instances.");
        else require(d.kind==Kind::V || d.kind==Kind::I,
                     "Specify an independent voltage or current source for periodic AC.");
        require(p.frequency>0 && p.frequency*p.period<=64 && p.sidebands>=0 && p.sidebands<=32,
                "Use a positive frequency up to 64 times the drive and 0 to 32 sidebands.");
    }
    bool driven = false;
    for (const auto& d : c.devices) {
        require(d.kind != Kind::Switch && d.kind != Kind::T && !moving_storage(d),
                d.name + " requires event, delay or moving-storage derivatives.");
        if (d.physics && d.physics->behavior)
            require(!d.physics->reads_time && !d.physics->guarded,
                    d.name + " needs an autonomous smooth law for periodic tangents.");
        const auto& a = d.source.args;
        if (d.source.wave == Wave::DC) continue;
        if (d.source.wave == Wave::PWL) {
            require(a[a.size()-2] <= p.warmup, "Warm up through the last knot of " + d.name + ".");
            continue;
        }
        require(p.phase < 0, "An autonomous oscillation cannot depend on " + d.name + ".");
        driven = true;
        if (d.source.wave == Wave::Pulse) {
            require(turns(p.period/a[6]) && (a[2]+a[3]+a[4]+a[5]) <= a[6]*(1+1e-15),
                    "PULSE " + d.name + " must fit and repeat over the specified period.");
        } else {
            require(d.source.wave == Wave::Sin && turns(a[2]*p.period) &&
                    (a.size()<4 || a[3]==0) && (a.size()<5 || a[4]==0),
                    "Use an undamped periodic SIN without delay for " + d.name + ".");
        }
    }
    require(driven || p.phase >= 0, "Driven shooting needs a periodic PULSE or SIN. For a free oscillator use --rise.");
}

// Start with the requested transient, including startup ICs and kicks.
// Two rising crossings after the final PWL knot seed an unknown period.
Vec seed(Circuit& c, const Shooting& p, Orbit& o) {
    o.period = p.period;
    if (!p.warmup) return c.opt.given ? initial(c,o.stats) : transient_bias(c,o.stats);
    c.opt.stop = p.warmup;
    double after = 0;
    for (const auto& d : c.devices) if (d.source.wave == Wave::PWL) {
        const auto& a = d.source.args;
        after = std::max(after,a[a.size()-2]);
    }
    double prev = 0, last = -1;
    Vec start, crossing;
    transient(c,[&](double t,const Vec& x) {
        int i = p.phase;
        if (i>=0 && prev>=after && !start.empty() && start[i]<p.level && x[i]>=p.level) {
            const double u = (p.level-start[i])/(x[i]-start[i]);
            const double here = std::lerp(prev,t,u);
            if (last >= 0) o.period = here-last;
            last = here;
            crossing.resize(c.size());
            for (int j=0; j<c.size(); ++j) crossing[j] = std::lerp(start[j],x[j],u);
            crossing[i] = p.level;
        }
        prev = t;
        start = x;
    },o.stats);
    for (auto& d : c.devices) if (d.source.wave == Wave::PWL) {
        d.value = d.source.args.back();
        d.source = {};
    }
    require(o.period>0, "Need two rising crossings after startup. Increase --warmup or check the phase level.");
    return p.phase >= 0 ? crossing : start;
}

// Replay the accepted SDIRK2 grid in tangent space. D is dQ/dx times
// each state perturbation. Eliminating the first stage's current gives
// (G2 + a C2) dx2 = a ((1-r) D0 + r D1), a = 1/(gamma h).
// The free-running period column differentiates log(T) at fixed phase.
using Columns = vector<Vec>;

struct Tangent {
    DevicePlan plan;
    System sys;
    Linear factor;
    Stats& stats;
    const int n;
    Columns state, q, q1;

    Tangent(const Circuit& c, const Vec& start, int columns, Stats& stats)
        : plan(c), stats(stats), n(c.size()), state(columns,Vec(n)),
          q(state), q1(state) {
        plan.evaluate(start,0,sys);
        for (int i=0; i<n; ++i) state[i][i] = 1;
        for (auto [i,j,v] : sys.dq) q[j][i] += v;
    }

    template<class Excite>
    void stage(double t, const Vec& x, double a, bool second, Excite excite) {
        plan.evaluate(x,t,sys);
        bool fresh = true;
        for (int j=0; j<int(state.size()); ++j) {
            auto& y = state[j];
            bool active = j>=n;
            for (int i=0; i<n; ++i) {
                auto u = q[j][i];
                y[i] = a * (second ? u+sdirk::ratio*(q1[j][i]-u) : u);
                active |= y[i]!=0;
            }
            if (j>=n) excite(j,t,sys,y);
            auto& dest = second ? q[j] : q1[j];
            std::fill(dest.begin(),dest.end(),0);
            if (!active) continue;
            if (fresh) factor.solve(sys,a,y,stats);
            else factor.resolve(y,stats);
            fresh = false;
            for (auto [i,k,v] : sys.dq) dest[i] += v*y[k];
        }
    }

    template<class Excite, class Observe>
    void replay(const Orbit& o, Excite excite, Observe observe) {
        double t = 0;
        for (const auto& step : o.steps) {
            const double h = step.time-t;
            const double a = 1/(sdirk::gamma*h);
            double mid = t+sdirk::gamma*h;
            stage(mid,step.first,a,false,excite);
            observe(mid,(1-sdirk::gamma)*h/o.period,state);
            stage(step.time,step.end,a,true,excite);
            observe(step.time,sdirk::gamma*h/o.period,state);
            t = step.time;
        }
    }
};

Vec trajectory(const Circuit& c, Orbit& o) {
    o.steps.clear();
    o.min = o.max = o.start;
    o.mean.assign(c.size(),0);
    // Sum unrounded SDIRK increments. For a slow mode the final cycle
    // drift can be smaller than the rounding error in one endpoint.
    vector<long double> drift(c.size());
    double t = 0;
    auto sample = [&](double end, const Vec& x) {
        if (!end) return;
        auto& step = o.steps.back();
        step.end = x;
        for (int i=0; i<c.size(); ++i) {
            o.min[i] = std::min(o.min[i],x[i]);
            o.max[i] = std::max(o.max[i],x[i]);
            o.mean[i] += ((end-t)/o.period)*std::lerp(step.first[i],x[i],sdirk::gamma);
        }
        t = end;
    };
    // A PULSE slope change can jump an algebraic source current without
    // changing a single capacitor voltage or inductor current. Keep the
    // arriving endpoint for closure and depart from the updated current.
    Vec departure;
    auto jump = [&](double, const Vec& x) {
        const auto& before = o.steps.empty() ? o.start : o.steps.back().end;
        for (int i=0; i<c.nodes; ++i)
            require(x[i] == before[i], "Cannot differentiate a jumping node at an inductive cutset.");
        for (const auto& d : c.devices)
            if (d.branch>=0 && d.kind!=Kind::V)
                require(x[d.branch] == before[d.branch], "Only an ideal voltage-source current can jump.");
        departure = x;
        for (int i=0; i<c.size(); ++i) {
            drift[i] += (long double)x[i]-before[i];
            o.min[i] = std::min(o.min[i],x[i]);
            o.max[i] = std::max(o.max[i],x[i]);
        }
    };
    auto observe = [&](double end, const Vec& last, const Vec& first) {
        require(o.steps.size()*c.size() < 8000000, "Orbit tape too large. Check period and tolerances.");
        const auto& x = !departure.empty() ? departure : o.steps.empty() ? o.start : o.steps.back().end;
        Vec stage(first);
        for (int i=0; i<c.size(); ++i) {
            stage[i] += x[i];
            drift[i] += last[i];
        }
        departure.clear();
        o.steps.push_back({end,std::move(stage),{}});
    };
    shooting_stages(c,o.start,sample,jump,observe,o.stats);
    return Vec(drift.begin(),drift.end());
}

// A sufficient check on the computed monodromy, not an eigenvalue
// estimate. An unresolved bound includes slow decay and neutral modes.
int contracting_power(Columns matrix) {
    int n = matrix.size();
    for (int power=1; power<=65536; power*=2) {
        double norm = 0;
        for (const auto& column : matrix) {
            double sum = 0;
            for (double x : column) sum += std::abs(x);
            if (!std::isfinite(sum)) return 0;
            norm = std::max(norm,sum);
        }
        if (norm<.99) return power;
        Columns square(n,Vec(n));
        for (int j=0; j<n; ++j)
            for (int k=0; k<n; ++k) if (matrix[j][k]!=0)
                for (int i=0; i<n; ++i) square[j][i] += matrix[j][k]*matrix[k][i];
        matrix.swap(square);
    }
    return 0;
}

Vec correction(const Circuit& c, const Shooting& p, Orbit& o, Vec dx) {
    const int n = c.size(), m = n + (p.phase>=0);
    Tangent flow(c,o.start,m,o.stats);
    flow.replay(o,[](int,double,const System& s,Vec& y) {
        for (size_t i=0; i<y.size(); ++i) y[i] -= s.f[i];
    },[](double,double,const Columns&){});

    // Border I - dPhi with the log-period derivative and phase constraint.
    Entries matrix;
    dx.resize(m);
    Vec scale(n);
    o.residual = 0;
    for (int i=0; i<n; ++i) {
        double gap = o.steps.back().end[i]-o.start[i];
        scale[i] = sdirk::tolerance(c,i,std::max(std::abs(o.max[i]),std::abs(o.min[i])));
        o.residual = std::max(o.residual,std::max(std::abs(dx[i]),std::abs(gap))/scale[i]);
        for (int j=0; j<m; ++j) {
            double a = (i==j) - flow.state[j][i];
            if (a != 0) matrix.push_back({i,j,a});
        }
    }
    if (p.phase>=0) {
        matrix.push_back({n,p.phase,1});
        dx[n] = p.level-o.start[p.phase];
    }
    Linear().solve(matrix,dx,o.stats);
    o.correction = p.phase<0 ? 0 : std::abs(dx[n])/c.opt.rtol;
    for (int i=0; i<n; ++i) o.correction = std::max(o.correction,std::abs(dx[i])/scale[i]);
    if (p.phase<0 && o.residual<=1 && o.correction<=1)
        o.contracting_power = contracting_power(std::move(flow.state));
    return dx;
}

// For u(t) = exp(j 2pi f t) use a quasiperiodic boundary condition.
// Every sideband shares z, so one real block factor solves (zI-M)x=b
// for all inputs. Project the forced and homogeneous columns together
// to avoid one additional trajectory per sideband.
using Complex = std::complex<double>;
Complex phase(double turns) {
    return std::polar(1.,2*std::numbers::pi*turns);
}

void response(const Circuit& c, const Shooting& p, Orbit& o) {
    if (p.noise) require(o.contracting_power>0,
                         "Cannot establish local contraction for periodic noise.");
    const auto& d = c.devices[p.source];
    const int n = c.size(), count = 2*p.sidebands+1;
    const int inputs = p.noise ? count : 1, outputs = p.noise ? 1 : count;
    Tangent flow(c,o.start,n+2*inputs,o.stats);
    vector<vector<Complex>> integral(outputs,vector<Complex>(n+2*inputs));
    flow.replay(o,[&](int j,double t,const System&,Vec& y) {
        int k = p.noise ? (j-n)/2-p.sidebands : 0;
        auto u = phase(p.frequency*t+k*(t/o.period));
        const double v = (j-n)%2 ? u.imag() : u.real();
        if (d.kind==Kind::V) y[d.branch] += v;
        else {
            if (d.pin[0]>=0) y[d.pin[0]] -= v;
            if (d.pin[1]>=0) y[d.pin[1]] += v;
        }
    },[&](double t,double w,const Columns& state) {
        for (int m=0; m<outputs; ++m) {
            int k = p.noise ? 0 : m-p.sidebands;
            auto u = w*phase(-p.frequency*t-k*(t/o.period));
            for (int j=0; j<n+2*inputs; ++j) integral[m][j] += u*state[j][p.probe];
        }
    });
    auto z = phase(p.frequency*o.period);
    Entries matrix;
    for (int i=0; i<n; ++i) {
        for (int j=0; j<n; ++j) {
            double a = (i==j ? z.real() : 0.)-flow.state[j][i];
            if (!a) continue;
            matrix.push_back({i,j,a});
            matrix.push_back({n+i,n+j,a});
        }
        matrix.push_back({i,n+i,-z.imag()});
        matrix.push_back({n+i,i,z.imag()});
    }
    Linear factor;
    Vec x(2*n);
    for (int b=0; b<inputs; ++b) {
        int j = n+2*b;
        std::copy(flow.state[j].begin(),flow.state[j].end(),x.begin());
        std::copy(flow.state[j+1].begin(),flow.state[j+1].end(),x.begin()+n);
        if (!b) factor.solve(matrix,x,o.stats);
        else factor.resolve(x,o.stats);
        for (const auto& a : integral) {
            Complex gain = a[j]+Complex(0,1)*a[j+1];
            for (int i=0; i<n; ++i) gain += a[i]*Complex(x[i],x[n+i]);
            require(std::isfinite(std::abs(gain)), "Unresolved periodic transfer.");
            o.gains.push_back(gain);
            if (p.noise) o.output_psd += 4*1.380649e-23*(273.15+c.opt.temp_c)/d.value*std::norm(gain);
        }
    }
    require(std::isfinite(o.output_psd), "Periodic noise exceeds representable range.");
}

void check_phase(const Circuit& c, const Shooting& p, const Orbit& o) {
    int i = p.phase;
    if (i < 0) return;
    double threshold = 10*sdirk::tolerance(c,i,std::abs(p.level));
    require(o.min[i]<p.level-threshold && o.max[i]>p.level+threshold &&
            o.steps.front().end[i]>p.level, "Oscillator lost its rising phase or collapsed to equilibrium.");
    int falls = 0;
    double prev = p.level;
    for (const auto& step : o.steps) {
        if (prev>p.level && step.end[i]<=p.level) ++falls;
        prev = step.end[i];
    }
    require(falls == 1, "Ambiguous phase. Choose a level crossed once per cycle in each direction.");
}
} // namespace

Orbit shoot(Circuit c, const Shooting& p) {
    validate(c,p);
    Orbit o;
    o.start = seed(c,p,o);
    const double maxstep = c.opt.maxstep;
    for (int iteration=1; iteration<=12; ++iteration) {
        o.iterations = iteration;
        c.opt.stop = o.period;
        c.opt.maxstep = std::min(maxstep,o.period/128);
        if (p.source>=0)
            c.opt.maxstep = std::min(c.opt.maxstep,o.period/(256*(1+p.sidebands+p.frequency*o.period)));
        auto dx = correction(c,p,o,trajectory(c,o));
        if (o.residual<=1 && o.correction<=1) {
            check_phase(c,p,o);
            if (p.source>=0) response(c,p,o);
            return o;
        }
        for (int i=0; i<c.size(); ++i) o.start[i] += dx[i];
        if (p.phase>=0) {
            o.start[p.phase] = p.level;
            o.period *= std::exp(std::clamp(dx.back(),-.25,.25));
        }
    }
    throw Error("E_PSS", "Shooting failed to close after 12 periods. Scaled residual " +
                std::to_string(o.residual) + ", correction " + std::to_string(o.correction) +
                ". Check for subharmonics, increase --warmup or refine maxstep.");
}
} // namespace mirch
