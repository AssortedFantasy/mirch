#include "shooting.hpp"

#include "corner.hpp"
#include "dc.hpp"
#include "device_plan.hpp"
#include "linear.hpp"
#include "storage.hpp"
#include "sine.hpp"
#include "shooting_krylov.hpp"
#include "shooting_noise.hpp"
#include "switches.hpp"
#include "transient_feedback.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <numbers>
#include <optional>
#include <sstream>

namespace mirch {
namespace {

void require(bool ok, const string& why) {
    if (!ok) throw Error("E_PSS",why);
}

struct PhaseLoss : Error {
    explicit PhaseLoss(const string& why) : Error("E_PSS",why) {}
};

bool turns(double n) {
    return n >= .5 && n < 1e9 && std::abs(n-std::round(n)) <= 16*std::numeric_limits<double>::epsilon()*n;
}

void check_period(const string& drive, double cycles, double period) {
    if (turns(cycles)) return;
    std::ostringstream message;
    message.precision(std::numeric_limits<double>::max_digits10);
    message << "--period spans " << cycles << " cycles of " << drive
            << ". Use a whole number of cycles (1 to 999999999) of every drive.";
    if (std::isfinite(period))
        message << " For one cycle of " << drive << " use --period " << period
                << " in .cir (append s in .mi).";
    throw Error("E_PSS",message.str());
}

// If the pulse before the first actual rise would still be active at
// warmup, its missing tail makes the first orbit nonperiodic. Allow
// input rounding relative to a single period, even for long warmups.
bool missing_tail(const Vec& a, long double until_rise) {
    const long double duration = (long double)a[3]+a[5]+a[4];
    return until_rise+duration > a[6]*(1+1e-15L);
}

// Warmup spans whole drive cycles. On the local orbit clock keep the
// first pulse whose falling edge ends strictly after zero. Its rise can
// start in the previous cycle. Source::at, next and right_slope then all
// see the same tail, without moving or splitting any of its ramps.
double orbit_delay(const Vec& a) {
    const long double delay = std::fmod((long double)a[2],(long double)a[6]);
    return missing_tail(a,delay) ? delay-a[6] : delay;
}

constexpr int direct_limit = 128;
constexpr size_t tape_limit = commutation_limit;

void validate(const Circuit& c, const Shooting& p) {
    require(c.opt.analysis == Analysis::Tran && !c.opt.projected() && c.cascades.empty(),
            "Use a transient experiment with SDIRK2, without cascades.");
    require(c.size()>0 && size_t(c.size())<=tape_limit/128,
            "A shooting orbit must fit the storage budget of eight million unknown-step pairs.");
    require(p.warmup >= 0 && p.warmup <= c.opt.stop, "Warmup must fit inside the transient window.");
    if (c.prebias)
        require(p.warmup > c.prebias.current_ramp,
                c.prebias.release_at_zero ? ".ic needs positive --warmup." :
                "Set --warmup past the prebias current ramp.");
    if (p.phase >= 0)
        require(p.period == 0 && p.warmup > 0 && p.phase < c.nodes,
                "An oscillator needs a phase node and positive warmup.");
    else
        require(p.period > 0 && std::isfinite(1/p.period), "Use a positive finite period.");
    require(p.probe<c.nodes, "Invalid voltage probe.");
    if (p.sample_at) {
        require(p.phase<0 && p.noise && *p.sample_at>=0 && *p.sample_at<=p.period,
                "Use --sample-at between zero and the period with driven --pnoise.");
        require(p.frequency*p.period<.5,
                "Sampled noise needs a positive frequency below half the clock frequency.");
    }
    if (p.source>=0 || p.noise) {
        if (p.phase>=0) {
            require(p.noise, "Periodic AC requires a driven orbit.");
            require(c.size()<=direct_limit, "Oscillator phase noise requires at most 128 unknowns.");
        } else {
            require(p.probe>=0 && p.probe<c.nodes, "Periodic response needs a voltage probe.");
        }
        require(p.source<int(c.devices.size()), "Invalid periodic source.");
        if (p.noise) require(!c.has_parallel, "Periodic noise requires explicit independent instances.");
        else require(c.devices[p.source].kind==Kind::V || c.devices[p.source].kind==Kind::I,
                     "Specify an independent voltage or current source for periodic AC.");
        require(p.frequency>0 && p.frequency*p.period<=64,
                "Use a positive frequency up to 64 times the drive.");
        int limit = p.noise && p.phase<0 && !p.frozen_compact ? 4096 : 32;
        require(p.sidebands>=0 && p.sidebands<=limit,
                "Use 0 to " + std::to_string(limit) + " sidebands for this analysis.");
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
            require(!d.source.clipped_pulse, "The one-shot PULSE on " + d.name +
                    " has not returned low. Shorten its width or extend .tran and --warmup through its fall.");
            require(a[a.size()-2] <= p.warmup, "Warm up through the last knot of " + d.name + ".");
            continue;
        }
        require(p.phase < 0, "An autonomous oscillation cannot depend on the repeating drive " +
                d.name + ". For startup use PWL or a one-shot PULSE without a period, ending before --warmup.");
        driven = true;
        if (d.source.wave == Wave::Pulse) {
            require(!p.warmup || turns(p.warmup/p.period),
                    "Use a whole number of warmup cycles for PULSE " + d.name + ".");
            check_period("PULSE " + d.name,p.period/a[6],a[6]);
            require(!missing_tail(a,(long double)a[2]-p.warmup),
                    "Increase --warmup by whole periods to include the first PULSE of " + d.name + ".");
        } else {
            require(d.source.wave == Wave::Sin && !sine::damping(a),
                    "Use an undamped periodic SIN for " + d.name + ".");
            check_period("SIN " + d.name,a[2]*p.period,1/a[2]);
            require(sine::delay(a) <= p.warmup, "Warm up through the SIN delay of " + d.name + ".");
        }
    }
    require(driven || p.phase >= 0, "Driven shooting needs a periodic PULSE or SIN. For a free oscillator use --rise.");
}

// Start with the requested transient, including startup ICs and kicks.
// Use only crossings after both the clamp release and the final PWL knot.
Vec seed(Circuit& c, const Shooting& p, Orbit& o) {
    o.period = p.period;
    if (!p.warmup) return c.opt.given ? initial(c,o.stats) : transient_bias(c,o.stats);
    c.opt.stop = p.warmup;
    double after = c.prebias.current_ramp;
    for (const auto& d : c.devices) if (d.source.wave == Wave::PWL) {
        const auto& a = d.source.args;
        after = std::max(after,a[a.size()-2]);
    }
    double prev = 0, last = -1;
    Vec start, crossing;
    shooting_warmup(c,[&](double t,const Vec& x) {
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
    o.warmup_method = o.stats.method;
    c.prebias = {}; // The orbit and its derivatives start on the released circuit.
    // Continue each drive on the local orbit clock. Reducing turns and
    // degrees separately preserves a small offset beside a large phase.
    for (auto& d : c.devices) {
        if (d.source.wave == Wave::PWL) {
            d.value = d.source.args.back();
            d.source = {};
        } else if (d.source.wave == Wave::Pulse) {
            d.source.args[2] = orbit_delay(d.source.args);
        } else if (d.source.wave == Wave::Sin) {
            auto& a = d.source.args;
            const long double age = (long double)p.warmup - sine::delay(a);
            a.resize(6);
            a[3] = 0;
            a[5] = std::remainder(a[5],360.) + 360*std::remainder(age*a[2],1.L);
        }
    }
    require(o.period>0, c.nodeset.empty() ?
            "Need two rising crossings after startup. Check the level, increase --warmup or "
            "excite the oscillator with a PWL or a one-shot PULSE without a period." :
            "Need two rising crossings after startup. A .nodeset only guides DC. "
            "Try a PWL startup kick or increase --warmup.");
    if (p.phase>=0) o.seed_age = (p.warmup-last)/o.period;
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
    const int n, basis;
    Columns state, q, q1;

    // Dense shooting starts with an identity basis. A matrix-free action
    // needs only its supplied direction(s), even for nonlinear storage.
    Tangent(const Circuit& c, const Vec& start, int columns, Stats& stats,
            const Vec* directions = nullptr)
        : plan(c), stats(stats), n(c.size()), basis(directions ? 0 : n),
          state(columns,Vec(n)), q(state), q1(state) {
        plan.evaluate(start,0,sys);
        if (directions) {
            for (int k=0; k<columns; ++k)
                for (auto [i,j,v] : sys.dq) q[k][i] += v*(*directions)[k*n+j];
        } else {
            for (auto [i,j,v] : sys.dq) q[j][i] += v;
        }
    }

    template<class Excite>
    void stage(double t, const Vec& x, double a, bool second, Excite excite) {
        plan.evaluate(x,t,sys);
        bool fresh = true;
        for (int j=0; j<int(state.size()); ++j) {
            auto& y = state[j];
            bool active = j>=basis;
            for (int i=0; i<n; ++i) {
                auto u = q[j][i];
                y[i] = a * (second ? u+sdirk::ratio*(q1[j][i]-u) : u);
                active |= y[i]!=0;
            }
            if (j>=basis) excite(j,t,sys,y);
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
    void replay(const Orbit& o, Excite excite, Observe observe, double strobe=0) {
        double t = 0;
        for (const auto& step : o.steps) {
            // Local cells only occur in a driven state transition.
            // Time enters these networks through independent sources,
            // so their Jacobians depend only on the recorded states.
            if (!step.local.empty()) {
                for (const auto& cell : step.local) {
                    if (cell.first.empty()) {
                        stage(step.time,cell.end,1/cell.h,false,excite);
                        q.swap(q1);
                    } else {
                        double a=1/(sdirk::gamma*cell.h);
                        stage(step.time,cell.first,a,false,excite);
                        stage(step.time,cell.end,a,true,excite);
                    }
                }
                t=step.time;
                continue;
            }
            const double h = step.time-t;
            const double a = 1/(sdirk::gamma*h);
            double mid = t+sdirk::gamma*h;
            stage(mid,step.first,a,false,excite);
            if (!strobe) observe(mid,(1-sdirk::gamma)*h/o.period,state);
            stage(step.time,step.end,a,true,excite);
            if (!strobe) observe(step.time,sdirk::gamma*h/o.period,state);
            else if (step.time==strobe) observe(step.time,1.,state);
            t = step.time;
        }
    }
};

Vec trajectory(const Circuit& c, Orbit& o, bool check_departure, size_t previous_steps, double strobe) {
    // A driven Newton step larger than a whole state scale can put a
    // private contact far off its constraints. Count a stalled restart
    // only after spending the previous whole period's work to cover
    // less than one average interval even at the full step budget.
    const double budget_interval = o.period / c.opt.maxsteps;
    const auto rejected = o.stats.rejected;
    // Changing the final interval can move an algebraic current more
    // than the Newton step. Near closure propose the grid the tangent
    // differentiated. For a free oscillator those times scale with T.
    Vec grid;
    if ((previous_steps || check_departure) && !o.steps.empty() &&
        o.correction*std::sqrt(c.opt.rtol)<=1) {
        grid.reserve(o.steps.size());
        const double period = o.steps.back().time;
        for (const auto& step : o.steps) {
            double time = step.time;
            if (check_departure && period!=o.period) {
                // A rescaled interval even one ulp beyond maxstep
                // would schedule an extra sliver on its next replay.
                double limit = (grid.empty() ? 0 : grid.back())+c.opt.maxstep;
                time = std::min(time/period*o.period,limit);
                if (step.time==period && time<o.period) break;
            }
            grid.push_back(time);
        }
    }
    o.steps.clear();
    o.min = o.max = o.start;
    o.mean.assign(c.size(),0);
    // Sum unrounded SDIRK increments. For a slow mode the final cycle
    // drift can be smaller than the rounding error in one endpoint.
    vector<long double> drift(c.size());
    double t = 0;
    o.local_steps=0;
    auto sample = [&](double end, const Vec& x) {
        if (!end) return;
        auto& step = o.steps.back();
        step.end = x;
        for (int i=0; i<c.size(); ++i) {
            o.min[i] = std::min(o.min[i],x[i]);
            o.max[i] = std::max(o.max[i],x[i]);
            if (step.local.empty()) o.mean[i] += ((end-t)/o.period)*std::lerp(step.first[i],x[i],sdirk::gamma);
        }
        t = end;
    };
    // A slope change can jump an algebraic current or voltage while
    // preserving every storage coordinate. Keep the arriving endpoint
    // for closure and start the next step with the departing values.
    Vec departure;
    vector<bool> projected;
    auto jump = [&](double, const Vec& x) {
        const auto& before = o.steps.empty() ? o.start : o.steps.back().end;
        if (projected.empty()) {
            projected.resize(c.size());
            SlopeCorners limits(c,SlopeCorners::Use::Shooting);
            if (limits.replayable())
                for (auto [row,i] : limits.projected_outputs()) projected[i] = true;
            for (const auto& d : c.devices) if (d.kind == Kind::V) projected[d.branch] = true;
        }
        for (int i=0; i<c.size(); ++i) if (x[i] != before[i] && !projected[i])
            throw Error("E_PSS","Cannot differentiate a jump at " + c.names[i] + ".");
        departure = x;
        for (int i=0; i<c.size(); ++i) {
            drift[i] += (long double)x[i]-before[i];
            o.min[i] = std::min(o.min[i],x[i]);
            o.max[i] = std::max(o.max[i],x[i]);
        }
    };
    auto observe = [&](double end, const Vec& last, const Vec& first) {
        if (previous_steps && o.correction*c.opt.rtol>1 && end<budget_interval &&
            o.steps.size()+1>=previous_steps && o.stats.rejected-rejected>=static_cast<long long>(previous_steps)) {
            std::ostringstream message;
            message << "Driven shooting trial " << o.iterations << " stalled at " << end
                    << " s of " << o.period << " s after " << o.steps.size()+1 << " accepted and "
                    << o.stats.rejected-rejected << " rejected intervals. The Newton step was " << o.correction*c.opt.rtol
                    << " state scales. Inspect a longer transient for a slow envelope or subharmonics.";
            throw Error("E_PSS",message.str());
        }
        // A failed restart can accept a few tiny steps and then stall.
        // The endpoint can advance one tick on the next cycle even
        // when its first SDIRK stage rounds back to the start. Try a
        // storage projection before replaying such a short stage.
        if (check_departure && o.steps.empty() && o.period+sdirk::gamma*end==o.period) {
            ++o.stats.rejected;
            throw Error("E_TIME_RESOLUTION","Oscillator restart cannot resolve its first stage at the cycle period.");
        }
        require((o.steps.size()+o.local_steps+1)*c.size() <= tape_limit, "Orbit tape too large. Check period and tolerances.");
        const auto& x = !departure.empty() ? departure : o.steps.empty() ? o.start : o.steps.back().end;
        Vec stage(first);
        for (int i=0; i<c.size(); ++i) {
            stage[i] += x[i];
            drift[i] += last[i];
        }
        departure.clear();
        o.steps.push_back({end,std::move(stage),{},{}});
    };
    TickObserver local;
    if (o.allow_ticks) local=[&](double end,CommutationTape&& tape) {
        o.local_steps+=tape.size();
        require((o.steps.size()+o.local_steps+1)*c.size() <= tape_limit, "Orbit tape too large. Check period and tolerances.");
        const auto& x = !departure.empty() ? departure : o.steps.empty() ? o.start : o.steps.back().end;
        for (int i=0;i<c.size();++i) {
            drift[i]+=(long double)tape.back().end[i]-x[i];
            for (const auto& cell:tape) {
                double mean=cell.first.empty() ? cell.end[i] : std::lerp(cell.first[i],cell.end[i],sdirk::gamma);
                o.mean[i]+=(cell.h/o.period)*mean;
            }
        }
        departure.clear();
        o.steps.push_back({end,{},{},std::move(tape)});
    };
    shooting_stages(c,o.start,sample,jump,observe,o.stats,grid,local,strobe);
    require(!strobe || std::any_of(o.steps.begin(),o.steps.end(),
                [&](const auto& step) { return step.time==strobe; }),
            "Missing sample time on shooting grid.");
    return Vec(drift.begin(),drift.end());
}

// A sufficient check on the computed monodromy, not an eigenvalue
// estimate. Slow decay and transient amplification can need many cycles.
// Keep squaring up to the largest power the result can represent. Carry
// componentwise roundoff estimates through the repeated squarings.
int contracting_power(Columns matrix, size_t steps) {
    const int n = matrix.size();
    const double pad = 4*(n+2)*std::numeric_limits<double>::epsilon();
    // Reserve a dot product's worth of relative roundoff per tangent
    // stage. This is a floor, not a bound on stage conditioning.
    Columns error(n,Vec(n));
    for (int j=0; j<n; ++j)
        for (int i=0; i<n; ++i) error[j][i] = 2*steps*pad*std::abs(matrix[j][i]);
    for (int exponent=0; ; ++exponent) {
        double norm = 0;
        for (int j=0; j<n; ++j) {
            double sum = 0;
            for (int i=0; i<n; ++i) sum += std::abs(matrix[j][i])+error[j][i];
            if (!std::isfinite(sum)) return 0;
            norm = std::max(norm,sum);
        }
        if (norm*(1+pad)<.99) return 1<<exponent;
        if (exponent==std::numeric_limits<int>::digits-1) return 0;
        Columns square(n,Vec(n)), radius(n,Vec(n));
        for (int j=0; j<n; ++j) {
            for (int k=0; k<n; ++k) {
                const double a = std::abs(matrix[j][k]), e = error[j][k];
                if (a==0 && e==0) continue;
                // Propagate |M| E + E |M| + E^2 and allow for rounding
                // the n-term dot product as pad |M| |M|.
                for (int i=0; i<n; ++i) {
                    square[j][i] += matrix[j][k]*matrix[k][i];
                    radius[j][i] += (a+e)*error[k][i] + (e+pad*a)*std::abs(matrix[k][i]);
                }
            }
            for (double& r : radius[j]) r *= 1+pad;
        }
        matrix.swap(square);
        error.swap(radius);
    }
}

// Noise requires a contraction check on *every* initial perturbation.
// Stream canonical columns in blocks. A column absent from dQ at the
// start is exactly zero, since only charge survives into the next stage.
// For a failed power a single counterexample column ends that trial.
int streamed_contraction(const Circuit& c, Orbit& o) {
    SlopeCorners limits(c,SlopeCorners::Use::Shooting);
    System sys;
    DevicePlan(c).evaluate(o.start,0,sys);
    const int n = c.size();
    vector<bool> present(n);
    for (auto [i,j,value] : sys.dq) if (value) present[j] = true;
    vector<int> active;
    for (int j=0; j<n; ++j) if (present[j]) active.push_back(j);
    constexpr int block = 16;
    for (int power=1; power<=8; power*=2) {
        bool contracts = true;
        for (int first=0; first<int(active.size()) && contracts; first+=block) {
            int columns = std::min(block,int(active.size())-first);
            Vec directions(columns*n);
            for (int k=0; k<columns; ++k) directions[k*n+active[first+k]] = 1;
            for (int j=0; j<power; ++j) {
                Tangent flow(c,o.start,columns,o.stats,&directions);
                flow.replay(o,[](int,double,const System&,Vec&){},
                              [](double,double,const Columns&){});
                limits.project_tangents(flow.sys,flow.state,o.stats);
                for (int k=0; k<columns; ++k)
                    std::copy(flow.state[k].begin(),flow.state[k].end(),directions.begin()+k*n);
            }
            for (int k=0; k<columns; ++k) {
                double sum = 0;
                for (int i=0; i<n; ++i) sum += std::abs(directions[k*n+i]);
                if (!(sum<.99)) contracts = false;
            }
        }
        if (contracts) return power;
    }
    return 0;
}

Vec correction(const Circuit& c, const Shooting& p, Orbit& o, Vec dx) {
    SlopeCorners limits(c,SlopeCorners::Use::Shooting);
    const int n = c.size(), m = n + (p.phase>=0);
    dx.resize(m);
    Vec scale(m);
    o.residual = 0;
    bool motion = false;
    for (int i=0; i<n; ++i) {
        double gap = o.steps.back().end[i]-o.start[i];
        scale[i] = sdirk::tolerance(c,i,std::max(std::abs(o.max[i]),std::abs(o.min[i])));
        o.residual = std::max(o.residual,std::max(std::abs(dx[i]),std::abs(gap))/scale[i]);
        motion |= o.max[i]-o.min[i] > scale[i];
    }
    if (p.phase>=0) {
        // A DC solution closes for any period, leaving the period column
        // singular. Before tangent replay reject a roundoff-scale phase
        // only when every state (including unrounded drift) is unresolved.
        // A growing trial need not satisfy the final two-sided swing test.
        if (!motion && o.residual<=1) {
            double roundoff = 64*std::numeric_limits<double>::epsilon() *
                              (std::abs(p.level)+c.opt.atol/c.opt.rtol);
            if (!(o.max[p.phase]-o.min[p.phase] > roundoff))
                throw PhaseLoss("Oscillator phase at " + c.names[p.phase] + " collapsed to roundoff on trial " +
                    std::to_string(o.iterations) + ". Check the phase level or try a PWL startup kick.");
        }
        // The storage projection may move an algebraic phase voltage.
        // Test this constraint at the requested level, even if the cycle
        // peak gives the same node a much looser closure tolerance.
        dx[n] = p.level-o.start[p.phase];
        double tol = sdirk::tolerance(c,p.phase,std::abs(p.level));
        o.residual = std::max(o.residual,std::abs(dx[n])/tol);
        scale[n] = c.opt.rtol;
    }
    auto scaled = [&](const Vec& step) {
        double norm = 0;
        for (int i=0; i<m; ++i) norm = std::max(norm,std::abs(step[i])/scale[i]);
        return norm;
    };
    // A positive shift in the state block gives a linearly implicit
    // Euler step of size 1/shift along the drift Phi(x,T)-x. Leave
    // the phase constraint and period column intact. Always test closure
    // against the unshifted Newton step, even during continuation.
    auto advance = [&](auto solve) {
        // At unit radial gain, I-dPhi has a null direction. Depending
        // on rounding, its inverse can give a huge step or no step at
        // all. Both may seed continuation while a resolved drift remains.
        // Never certify an orbit with a failed unshifted solve.
        auto attempt = [&](double shift) -> Vec {
            try {
                return solve(shift);
            } catch (const Error& e) {
                if (p.phase<0 || o.residual<=1) throw;
                if (o.matrix_free ? !dynamic_cast<const shooting_detail::KrylovStall*>(&e)
                                  : e.code!="E_SINGULAR") throw;
                return {};
            }
        };
        Vec step = attempt(0.);
        o.correction = step.empty() ? infinity : scaled(step);
        if (p.phase<0 || o.correction<=1) return step;
        // Enter continuation when a correction exceeds the entire
        // scale of a state. Keep subsequent steps within a third of
        // that scale until the full Newton step fits again.
        constexpr double bound = 1./3;
        if (o.correction*c.opt.rtol <= (o.continuations ? bound : 1.)) return step;
        for (double shift=.125; shift<=16; shift*=1.5) {
            step = attempt(shift);
            if (step.empty()) continue;
            if (scaled(step)*c.opt.rtol <= bound && std::abs(step[n])<=.25) {
                ++o.continuations;
                return step;
            }
        }
        string gap;
        if (o.seed_age>1)
            gap = " Warmup continued for " + std::to_string(o.seed_age) +
                  " estimated periods after the last rising crossing.";
        throw PhaseLoss("Cannot bound the oscillator correction on trial " + std::to_string(o.iterations) +
                        ". Scaled Newton correction " + std::to_string(o.correction) + "." + gap +
                        " Check for irregular crossings or increase --warmup.");
    };
    // Border I - dPhi with the log-period derivative and phase constraint.
    auto skip = [](double,double,const Columns&){};
    if (o.matrix_free) {
        // Normalize the phase equation as a voltage and the log-period
        // unknown as a relative time. GMRES applies the latter to both.
        double phase_scale = p.phase>=0 ? scale[n]/scale[p.phase] : 0;
        if (p.phase>=0) dx[n] *= phase_scale;
        auto apply = [&](const Vec& x, double shift) {
            Tangent flow(c,o.start,1,o.stats,&x);
            flow.replay(o,[&](int,double,const System& s,Vec& y) {
                if (p.phase>=0)
                    for (int i=0; i<n; ++i) y[i] -= s.f[i]*x[n];
            },skip);
            limits.project_tangents(flow.sys,flow.state,o.stats);
            Vec y(x);
            for (int i=0; i<n; ++i) y[i] -= flow.state[0][i];
            if (shift) for (int i=0; i<n; ++i) y[i] += shift*x[i];
            if (p.phase>=0) y[n] = phase_scale*x[p.phase];
            return y;
        };
        return advance([&](double shift) {
            auto product = [&](const Vec& x) { return apply(x,shift); };
            return shooting_detail::gmres(dx,scale,product,o.krylov_products,o.krylov_residual);
        });
    } else {
        Tangent flow(c,o.start,m,o.stats);
        flow.replay(o,[](int,double,const System& s,Vec& y) {
            for (size_t i=0; i<y.size(); ++i) y[i] -= s.f[i];
        },skip);
        limits.project_tangents(flow.sys,flow.state,o.stats);
        Entries matrix;
        for (int i=0; i<n; ++i)
            for (int j=0; j<m; ++j) {
                double a = (i==j) - flow.state[j][i];
                if (a != 0) matrix.push_back({i,j,a});
            }
        if (p.phase>=0) matrix.push_back({n,p.phase,1});
        if (p.phase<0 && o.residual<=1)
            o.contracting_power = contracting_power(std::move(flow.state),o.steps.size()+o.local_steps);
        const auto size = matrix.size();
        return advance([&](double shift) {
            matrix.resize(size);
            if (shift) for (int i=0; i<n; ++i) matrix.push_back({i,i,shift});
            Vec step(dx);
            Linear().solve(matrix,step,o.stats);
            return step;
        });
    }
}

// For u(t) = exp(j 2pi f t) use a quasiperiodic boundary condition.
// Every sideband shares z, so one real block factor solves (zI-M)x=b
// for all inputs. Project the forced and homogeneous columns together
// to avoid one additional trajectory per sideband.
using Complex = std::complex<double>;
Complex phase(double turns) {
    return std::polar(1.,2*std::numbers::pi*turns);
}

void inject(const Device& d, double value, Vec& rhs) {
    if (d.kind==Kind::V) rhs[d.branch] += value;
    else {
        if (d.pin[0]>=0) rhs[d.pin[0]] -= value;
        if (d.pin[1]>=0) rhs[d.pin[1]] += value;
    }
}

// Large PAC uses two real directions. Obtain b with zero initial
// perturbation, solve (zI-M)x=b and project one final forced replay.
void krylov_response(const Circuit& c, const Shooting& p, Orbit& o) {
    int n = c.size();
    const auto& device = c.devices[p.source];
    const Complex z = phase(p.frequency*o.period);
    auto replay = [&](const Vec& x,bool forced,bool project) {
        Tangent flow(c,o.start,2,o.stats,&x);
        flow.replay(o,[&](int j,double t,const System&,Vec& rhs) {
            if (!forced) return;
            auto u = phase(p.frequency*t);
            inject(device,j ? u.imag() : u.real(),rhs);
        },[&](double t,double weight,const Columns& state) {
            if (!project) return;
            Complex u(state[0][p.probe],state[1][p.probe]);
            for (int k=-p.sidebands; k<=p.sidebands; ++k)
                o.gains[k+p.sidebands] += weight*u*phase(-p.frequency*t-k*(t/o.period));
        });
        Vec end = std::move(flow.state[0]);
        end.insert(end.end(),flow.state[1].begin(),flow.state[1].end());
        return end;
    };
    auto apply = [&](const Vec& x) {
        Vec y = replay(x,false,false);
        for (int i=0; i<n; ++i) {
            auto value = z*Complex(x[i],x[n+i]);
            y[i] = value.real()-y[i];
            y[n+i] = value.imag()-y[n+i];
        }
        return y;
    };
    Vec rhs = replay(Vec(2*n),true,false);
    Vec scale(2*n,1);
    for (int i=c.nodes; i<n; ++i) scale[i] = scale[i+n] = 1e-3;
    Vec x = shooting_detail::gmres(std::move(rhs),scale,apply,o.krylov_products,o.krylov_residual);
    o.gains.resize(2*p.sidebands+1);
    replay(x,true,true);
    for (auto h : o.gains) require(std::isfinite(std::abs(h)), "Unresolved periodic transfer.");
}

// Sample the phase of a rising voltage crossing once per cycle. For
// monodromy M, the full response to a signed-band perturbation b is
// (zI-M)^-1 b. Its neutral pole at z=1 must not shift by the orbit error.
// Separate v w^T/(z-1) and solve the transverse transpose with v^T u=0.
// The crossing reads 2π dx[phase]/v[phase] radians of phase advance.
Vec crossing_terminal(const Shooting& p, Orbit& o, const Columns& m, const Vec& v, const Vec& w) {
    const int n = v.size(), stride = n+1;
    require(v[p.phase]>0, "Oscillator rising edge has unresolved slope.");
    o.edge_slope = v[p.phase]/o.period;
    require(std::isfinite(o.edge_slope), "Oscillator crossing slope is out of range.");
    double angle = 2*std::numbers::pi*p.frequency*o.period;
    double half = std::sin(angle/2);
    Complex pole(-2*half*half,std::sin(angle));
    Entries block;
    auto real = [&](int i,int j,double a) {
        if (!a) return;
        block.push_back({i,j,a});
        block.push_back({i+stride,j+stride,a});
    };
    for (int j=0; j<n; ++j) {
        for (int i=0; i<n; ++i)
            real(j,i,(j==i ? std::cos(angle) : 0.)-m[j][i]);
        block.push_back({j,j+stride,-pole.imag()});
        block.push_back({j+stride,j,pole.imag()});
        real(j,n,w[j]);
        real(n,j,v[j]);
    }
    Vec tangent(2*stride);
    tangent[p.phase] = 1/v[p.phase];
    Linear().solve(block,tangent,o.stats);
    Vec terminal(2*n);
    for (int j=0; j<n; ++j) {
        auto gain = 2*std::numbers::pi*(Complex(tangent[j],tangent[j+stride])+w[j]/pole);
        terminal[j] = gain.real();
        terminal[j+n] = gain.imag();
    }
    return terminal;
}

// A free oscillator has a neutral shift in time. A voltage response
// obtained by fixing that phase would discard the very noise we seek.
// M is the one-cycle tangent. The log-period column v advances the orbit
// by a cycle per unit of log period. Solve the bordered transpose for
// the cycle shift w satisfying M^T w = w and w^T v = 1.
void phase_response(const Circuit& c, const Shooting& p, Orbit& o) {
    const int n = c.size();
    require(p.frequency*o.period>0 && p.frequency*o.period<.5,
            "Use a positive oscillator offset below half its fundamental frequency.");
    Tangent flow(c,o.start,n+1,o.stats);
    flow.replay(o,[](int,double,const System& s,Vec& y) {
        for (size_t i=0; i<y.size(); ++i) y[i] -= s.f[i];
    },[](double,double,const Columns&){});
    auto& m = flow.state;
    Vec v = std::move(m.back());
    m.pop_back();
    Entries border;
    for (int j=0; j<n; ++j) {
        for (int i=0; i<n; ++i) {
            double value = (j==i)-m[j][i];
            if (value) border.push_back({j,i,value});
        }
        if (v[j]) border.push_back({n,j,v[j]});
    }
    border.push_back({p.phase,n,1});
    Vec w(n+1);
    w[n] = 1;
    Linear().solve(border,w,o.stats);
    w.resize(n);
    // The continuous neutral mode need not be exactly neutral on the
    // accepted time grid. Check right and left residuals separately
    // before removing only that mode and checking all transverse modes.
    double left=0, right=0, norm_w=0, norm_v=0;
    for (int j=0; j<n; ++j) {
        double l=-w[j], r=-v[j];
        for (int i=0; i<n; ++i) {
            l += m[j][i]*w[i];
            r += m[i][j]*v[i];
        }
        // Relative to the orbit excursion, with a floor for quiet rows.
        double scale=std::max(o.max[j]-o.min[j],(j<c.nodes ? 1. : .001)*c.opt.atol/c.opt.rtol);
        left = std::hypot(left,l*scale);
        right = std::hypot(right,r/scale);
        norm_w = std::hypot(norm_w,w[j]*scale);
        norm_v = std::hypot(norm_v,v[j]/scale);
    }
    o.neutral_left = left/norm_w;
    o.neutral_right = right/norm_v;
    require(o.neutral_left<1e-3 && o.neutral_right<1e-3,
            "Oscillator phase mode unresolved. Tighten tran.rtol, tran.atol and tran.maxstep.");
    Vec terminal;
    if (p.crossing_noise) terminal = crossing_terminal(p,o,m,v,w);
    for (int j=0; j<n; ++j)
        for (int i=0; i<n; ++i)
            m[j][i] -= v[i]*w[j];
    o.contracting_power = contracting_power(std::move(m),o.steps.size());
    require(o.contracting_power>0,
            "Could not establish contraction transverse to oscillator phase.");
    if (!p.crossing_noise) {
        terminal = std::move(w);
        terminal.resize(2*n);
    }
    fold_periodic_noise(c,p,o,std::move(terminal));
}

void response(const Circuit& c, const Shooting& p, Orbit& o) {
    if (o.matrix_free) {
        if (!p.noise) return krylov_response(c,p,o);
        o.contracting_power = streamed_contraction(c,o);
        require(o.contracting_power>0,
                "Could not establish periodic noise contraction through eight orbit traversals.");
        return fold_periodic_noise(c,p,o,{});
    }
    if (p.noise) require(o.contracting_power>0,
                         "Cannot establish local contraction for periodic noise.");
    const int n = c.size(), count = 2*p.sidebands+1;
    const int inputs = p.noise ? 0 : 1, outputs = p.noise ? 1 : count;
    Tangent flow(c,o.start,n+2*inputs,o.stats);
    vector<vector<Complex>> integral(outputs,vector<Complex>(n+2*inputs));
    flow.replay(o,[&](int j,double t,const System&,Vec& y) {
        auto u = phase(p.frequency*t);
        inject(c.devices[p.source],(j-n)%2 ? u.imag() : u.real(),y);
    },[&](double t,double w,const Columns& state) {
        for (int m=0; m<outputs; ++m) {
            int k = p.noise ? 0 : m-p.sidebands;
            auto u = w*phase(-p.frequency*t-k*(t/o.period));
            for (int j=0; j<n+2*inputs; ++j) integral[m][j] += u*state[j][p.probe];
        }
    },p.strobe());
    auto z = phase(p.frequency*o.period);
    Entries matrix;
    for (int i=0; i<n; ++i) {
        for (int j=0; j<n; ++j) {
            // PNoise needs the bilinear transpose of zI-M, without conjugation.
            double a = (i==j ? z.real() : 0.)-(p.noise ? flow.state[i][j] : flow.state[j][i]);
            if (!a) continue;
            matrix.push_back({i,j,a});
            matrix.push_back({n+i,n+j,a});
        }
        matrix.push_back({i,n+i,-z.imag()});
        matrix.push_back({n+i,i,z.imag()});
    }
    Linear factor;
    Vec x(2*n);
    if (p.noise) {
        for (int i=0; i<n; ++i) {
            x[i] = integral[0][i].real();
            x[n+i] = integral[0][i].imag();
        }
        factor.solve(matrix,x,o.stats);
        fold_periodic_noise(c,p,o,std::move(x));
        return;
    }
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
        }
    }
    require(std::isfinite(o.output_psd), "Periodic noise exceeds representable range.");
}

bool integration_failure(const Error& e) {
    return e.code=="E_NEWTON" || e.code=="E_NONFINITE" || e.code=="E_STEP" ||
           e.code=="E_TIME_RESOLUTION" || e.code=="E_BACKWARD" || e.code=="E_SINGULAR";
}

// A saturated feedback law can extrapolate a Newton correction to the
// opposite rail while the overlap capacitor still holds the old Vgs.
// Seed once from the middle of the last pulse ramp. At its midpoint,
// DC bias can place the controller inside its active range. Integrate
// the rest of the original ramp to phase zero to get consistent charge.
bool pulse_restart(Circuit c, Orbit& o) {
    if (c.opt.given || !o.stats.clamp_currents.empty() || o.pulse_restart) return false;
    Device* drive = nullptr;
    for (auto& d : c.devices) if (d.source.wave != Wave::DC) {
        if (drive || d.kind != Kind::V || d.source.wave != Wave::Pulse) return false;
        drive = &d;
    }
    if (!drive) return false;
    auto& a = drive->source.args;
    double ramp = .5*a[4];
    if (a[2]!=0 || !(ramp>0) || !turns(o.period/a[6])) return false;
    c.opt.stop = ramp + std::max(0.,a[6]-(a[3]+a[4]+a[5]));
    c.queries.clear();
    drive->source.wave = Wave::PWL;
    a = {0,std::midpoint(a[0],a[1]),ramp,a[0]};
    // Only this copy uses a local clock. Keep the original phase, pulse
    // and device laws for every trial, tangent and periodic response.
    transient(c,[&](double,const Vec& x) { o.start=x; },o.stats);
    o.pulse_restart = c.opt.stop;
    return true;
}

// A fast ringing voltage can be extremely sensitive to a slow envelope
// at phase zero, yet clamped for much of the cycle. If an oversized
// correction leaves the device domain, try the end of the widest
// accepted interval as a quieter shooting section. Only shift SIN
// sources. PULSE would need one-sided constraints at the new section.
struct SineRestart {
    Vec state;
    double offset = 0;
    std::optional<Circuit> original;

    void save(const Circuit& c, const Orbit& o) {
        if (o.sine_restart) return;
        for (const auto& d : c.devices)
            if (d.source.wave!=Wave::DC && d.source.wave!=Wave::Sin) return;
        double t=0, widest=0;
        for (const auto& step : o.steps) {
            if (step.time==o.period) break;
            if (step.time-t>widest) {
                widest=step.time-t;
                offset=step.time;
                state=step.end;
            }
            t=step.time;
        }
    }

    void shift(Circuit& c, Orbit& o) {
        original.emplace(c);
        for (auto& d : c.devices) if (d.source.wave==Wave::Sin) {
            auto& a=d.source.args;
            a.resize(6);
            a[5]=std::remainder(a[5],360.) + 360*std::remainder((long double)offset*a[2],1.L);
        }
        o.start=std::move(state);
        o.sine_restart=offset;
    }

    // Interpolate only a seed. Certify a fresh cycle at the requested
    // phase with the original source parameters and both closure tests.
    void restore(Circuit& c, Orbit& o) {
        const double target=o.period-offset;
        auto right=std::lower_bound(o.steps.begin(),o.steps.end(),target,
            [](const OrbitPoint& step,double t){return step.time<t;});
        bool first=right==o.steps.begin();
        const Vec& x=first ? o.start : (right-1)->end;
        double t=first ? 0 : (right-1)->time;
        double u=(target-t)/(right->time-t);
        for (int i=0; i<c.size(); ++i) o.start[i]=std::lerp(x[i],right->end[i],u);
        c=std::move(*original);
        original.reset();
        o.steps.clear();
    }
};

Vec trial(const Circuit& c, const Shooting& p, Orbit& o) {
    // A Newton update can move the state off its algebraic constraints.
    // A few tiny accepted steps need not resolve that mismatch. Save the
    // last trial's first sample before trajectory replaces the tape.
    const size_t driven_steps = p.phase<0 ? o.steps.size() : 0;
    const double previous_first = o.steps.empty() ? 0 : o.steps.front().time;
    try {
        return trajectory(c,o,p.phase>=0,driven_steps,p.strobe());
    } catch (const Error& e) {
        if ((p.phase<0 && o.iterations==1) || !integration_failure(e)) throw;
        if (!o.steps.empty() && o.steps.back().time>=previous_first) throw;
        // A crossing interpolated during warmup can also miss KCL.
        // Hold charge and flux while solving instantaneous KCL. Project
        // only failed starts since right-limit currents at a PULSE corner
        // need not equal the arriving currents used for closure.
        try {
            o.start = project_event(c,o.start,0,o.stats);
        } catch (const Error& projection) {
            if (p.phase<0 && o.steps.empty()) throw;
            // Preserve the failure after partial progress. On an oscillator
            // it can still trigger a longer warmup.
            throw Error(e.code,string(e.what()) + " Restart projection failed. " + projection.what(),e.dc);
        }
        ++o.projections;
    }
    return trajectory(c,o,false,driven_steps,p.strobe());
}

void check_phase(const Circuit& c, const Shooting& p, const Orbit& o) {
    int i = p.phase;
    if (i < 0) return;
    double threshold = 10*sdirk::tolerance(c,i,std::abs(p.level));
    if (!(o.min[i]<p.level-threshold && o.max[i]>p.level+threshold &&
          o.steps.front().end[i]>std::max(p.level,o.start[i])))
        throw PhaseLoss("Oscillator lost its rising phase or collapsed to equilibrium.");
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
    o.matrix_free = c.size()>direct_limit;
    o.allow_ticks = p.phase<0 && p.source<0 && !p.noise;
    std::optional<Circuit> startup;
    if (p.phase>=0 && p.warmup<c.opt.stop) startup.emplace(c);
    o.start = seed(c,p,o);
    o.warmup = p.warmup;
    const double retry_time = startup ? std::min(startup->opt.stop,p.warmup+32*o.period) : p.warmup;
    double maxstep = c.opt.maxstep;
    vector<PeriodicNoise> previous;
    // The next trajectory overwrites the stage tape, even on failure.
    // Keep the observed drift separate from the undamped Newton step.
    struct ProbeUpdate { size_t steps; double drift, correction; };
    std::optional<ProbeUpdate> probe;
    SineRestart sine;
    Vec shorter, previous_start;
    for (int iteration=1; iteration<=12; ++iteration) {
        o.iterations = iteration;
        c.opt.stop = o.period;
        c.opt.maxstep = std::min(maxstep,o.period/128);
        if (p.source>=0 || p.noise) {
            // Every valid oscillator offset is below half the carrier.
            // Resolve that entire range on one grid so changing the
            // observation frequency cannot perturb a shooting trial.
            double cycles = p.phase>=0 ? .5 : p.frequency*o.period;
            // Retain the low-band grid. For wide folding resolve the
            // fastest signed input with at least 64 steps per cycle.
            double points = std::max(256*(1+std::min(32,p.sidebands)+cycles),
                                     64*(p.sidebands+cycles));
            c.opt.maxstep = std::min(c.opt.maxstep,o.period/points);
        }
        Vec dx;
        bool can_retry = startup && retry_time>p.warmup && iteration<12 && !o.noise_refinements;
        const auto prior_steps = o.stats.steps;
        const int prior_shifts = o.continuations;
        try {
            const double last_residual = o.residual, last_correction = o.correction;
            Vec drift;
            try {
                drift = trial(c,p,o);
            } catch (const Error& e) {
                // An oversized shooting update can take an exponential
                // junction outside its domain before even the first
                // stage. Try a quieter section for SIN or take a
                // shorter step from the last finite seed.
                if (shorter.empty() || !o.steps.empty()) throw;
                if (e.code=="E_DEVICE") {
                    if (!sine.state.empty()) sine.shift(c,o);
                    else o.start.swap(shorter);
                    ++o.continuations;
                } else if (e.code!="E_SWITCH" || !pulse_restart(c,o)) throw;
                previous_start.clear();
                drift = trial(c,p,o);
            }
            shorter.clear();
            sine.state.clear();
            const double change = p.probe<0 ? 0 : drift[p.probe];
            dx = correction(c,p,o,std::move(drift));
            if (sine.original && std::max(o.residual,o.correction)<=std::max(1.,1/std::sqrt(c.opt.rtol))) {
                sine.restore(c,o);
                probe.reset();
                previous_start.clear();
                continue;
            }
            if (p.phase<0 && p.probe>=0) probe = {o.steps.size(),change,dx[p.probe]};
            if (o.residual<=1 && o.correction<=1) check_phase(c,p,o);
            // If a full driven update made both closure measures
            // worse, try its midpoint once. Keep every trial in the
            // ordinary Newton and step budgets.
            else if (!previous_start.empty() && last_residual>1 &&
                     o.residual>last_residual && o.correction>last_correction) {
                for (int i=0; i<c.size(); ++i)
                    o.start[i]=std::midpoint(previous_start[i],o.start[i]);
                previous_start.clear();
                ++o.continuations;
                continue;
            }
            // A growing orbit can worsen both tests briefly. Give
            // continuation three steps (each bounded by a third of
            // a state scale) before acting on renewed deterioration.
            else if (can_retry && iteration>1 && (!o.continuations || prior_shifts>=3) &&
                     o.residual>last_residual && o.correction>last_correction &&
                     o.correction*c.opt.rtol>1./3)
                throw PhaseLoss("Oscillator Newton correction and drift both increased.");
        } catch (const Error& e) {
            if (e.code=="E_STEPS" || (probe && e.code=="E_PSS")) {
                std::ostringstream message;
                if (e.code=="E_STEPS")
                    message << "Shooting trial " << iteration << " began after " << prior_steps
                            << " accepted startup and trial steps. ";
                message << e.what();
                if (probe)
                    message << " In trial " << iteration-1 << " (" << probe->steps << " steps over "
                            << o.period << " s), v(" << c.names[p.probe] << ") changed by " << probe->drift
                            << " V. Full Newton correction " << probe->correction << " V.";
                throw Error(e.code,message.str(),e.dc);
            }
            // Two crossings during growth can seed Newton in the basin
            // of the DC equilibrium or far from a physical period. Retry
            // once from the original startup, within both user budgets.
            if (!can_retry || !(dynamic_cast<const PhaseLoss*>(&e) ||
                                (iteration>1 && integration_failure(e)))) throw;
            o.steps.clear();
            o.continuations = prior_shifts; // Discard the unapplied update.
            c = std::move(*startup);
            startup.reset();
            Shooting retry = p;
            retry.warmup = o.warmup = retry_time;
            o.start = seed(c,retry,o);
            continue;
        }
        if (o.residual<=1 && o.correction<=1) {
            previous_start.clear();
            // A settled BDF seed can meet tolerance but retain the
            // offset between two discrete maps. Polish once on the
            // orbit grid when the correction exceeds 1% of tolerance
            // and another period fits at the observed cost.
            if (iteration==1 && p.phase<0 && o.warmup_method=="bdf" && o.correction>.01 &&
                o.stats.steps + o.steps.size() <= static_cast<size_t>(c.opt.maxsteps)) {
                for (int i=0; i<c.size(); ++i) o.start[i] += dx[i];
                continue;
            }
            if (p.noise && p.phase>=0) phase_response(c,p,o);
            else if (p.source>=0 || p.noise) response(c,p,o);
            if (p.noise && noise_refinement(o,previous)) {
                ++o.noise_refinements;
                // Refine even a mostly adaptive grid. Reclose the orbit
                // from the previous periodic state, without a new warmup.
                maxstep = .5*std::min(c.opt.maxstep,o.period/o.steps.size());
                o.steps.clear(); // The new noise grid must be independent.
                previous.clear();
                previous.swap(o.contributors);
                o.gains.clear();
                o.output_psd = 0;
                continue;
            }
            // validate() guarantees whole undamped cycles after the delay.
            // A grounded ideal drive fixes the voltage even between samples.
            // Apply this only to the report, after closure and response.
            for (const auto& d : c.devices) {
                if (d.kind != Kind::V || d.source.wave != Wave::Sin ||
                    (d.pin[0] < 0) == (d.pin[1] < 0)) continue;
                const auto& a = d.source.args;
                int i = std::max(d.pin[0],d.pin[1]);
                o.mean[i] = d.pin[0] < 0 ? -a[0] : a[0];
                o.min[i] = o.mean[i] - std::abs(a[1]);
                o.max[i] = o.mean[i] + std::abs(a[1]);
            }
            return o;
        }
        if (p.phase<0) previous_start=o.start;
        if (p.phase<0 && o.correction*c.opt.rtol>1) {
            sine.save(c,o);
            shorter = o.start;
            const double damp = 1/(3*o.correction*c.opt.rtol);
            for (int i=0; i<c.size(); ++i) shorter[i] += damp*dx[i];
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
