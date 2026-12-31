#include "commutation.hpp"
#include "winding_kcl.hpp"
#include "transient_feedback.hpp"
#include "sine.hpp"
#include "differential_charge.hpp"
#include "driven_overdrive.hpp"
#include "device_plan.hpp"
#include "junction_diode.hpp"
#include "nodal_linear.hpp"
#include "storage.hpp"
#include "vswitch.hpp"
#include <algorithm>
#include <cmath>

namespace mirch {

// A winding feeding a bare diode can drive its current into reverse
// saturation during one tick. Vd = n*Vt*log(1 + Id/Is) has no useful
// polynomial interpolant there. The differential states can still be
// resolved. Integrate in local time and require the *entire endpoint*
// (including the departing algebraic voltage) to agree under refinement.
bool commutation_tick(const Circuit& c, const Vec& start, double t, double end,
                      Stats& stats, Vec& finish, Vec& unresolved,
                      const Vec* start_tail, Vec* end_tail, CommutationTape* tape) {
    if (std::nextafter(t,end)!=end) return false;
    bool winding=false, diode=false, channel=false, storage=false;
    bool sine=false;
    Vec drive(c.size());
    for (const auto& d:c.devices) {
        if (continuous_switch(d)) continue;
        if ((d.kind==Kind::NMOS || d.kind==Kind::PMOS) && d.model.level==1 &&
            !d.physics && !d.model.cgs && !d.model.cgd) {
            channel=true;
            continue;
        }
        if (d.kind==Kind::D || (junction_diode(d) && !layout_diode(d) && !junction_breakdown(d))) {
            storage |= junction_diode(d) && junction_storage(d);
            diode=true;
            continue;
        }
        if (d.kind==Kind::K || d.kind==Kind::R) continue;
        if (d.kind==Kind::V || d.kind==Kind::I) {
            // Caller stays strictly inside a source segment. Reconstruct
            // the affine source in local coordinates, without rounding a
            // substep time back to either endpoint.
            if (d.source.wave==Wave::DC) continue;
            if (d.source.wave==Wave::Sin) {
                // Bound the local chord error by h^2 max |V''| / 8.
                // Use only voltage drives whose curvature is negligible
                // even on the absolute KVL budget.
                const auto& a=d.source.args;
                long double phase=(end-t)*std::hypot(sine::tau*a[2],sine::damping(a));
                if (d.kind!=Kind::V || !(std::abs(a[1])*phase*phase/8 < .01*c.opt.atol)) return false;
                sine=true;
            } else if (d.source.wave!=Wave::Pulse && d.source.wave!=Wave::PWL) return false;
            double diff=d.source.at(t,d.value)-d.source.at(end,d.value);
            if (d.kind==Kind::V) drive[d.branch]-=diff;
            else {
                if (d.pin[0]>=0) drive[d.pin[0]]+=diff;
                if (d.pin[1]>=0) drive[d.pin[1]]-=diff;
            }
            continue;
        }
        if ((d.kind==Kind::L || d.kind==Kind::C) && !driven_storage(d)) {
            winding |= d.kind==Kind::L;
            continue;
        }
        // No hidden history or discrete events.
        return false;
    }
    if (!winding || !(diode || channel)) return false;
    if ((tape && !sine) || (sine && (channel || storage))) return false;

    DrivenOverdrive gate_bias(c);
    if (storage && !gate_bias.constrained_winding()) return false;
    const bool bare=gate_bias.bare_rectifier();
    auto cuts=bare ? winding_branch_kcl(c) : WindingKCL{};
    struct Contact { int voltage, current; DiodeData<double> law; };
    vector<Contact> reverse;
    if (bare) for (const auto& d:c.devices) if (junction_diode(d))
        reverse.push_back({d.physics_start,d.branch,junction_forward(d,c.opt.temp_c+273.15)});
    DevicePlan plan(c);
    DifferentialCharge diff;
    System source;
    Vec delta(storage ? c.size() : 0);
    plan.split_storage();
    System s;
    NodalLinear linear;
    linear.prepare(c,true);
    linear.prepare_floating(c);
    auto tolerance=[&](int i,double x) {
        return (i<c.nodes ? 1. : 1e-3)*c.opt.atol+c.opt.rtol*std::abs(x);
    };
    Vec previous, dx(c.size()), base, x(c.size()), rhs(c.size()), norm(c.size()), low(c.size());
    vector<int> contacts;
    if (!channel) for (const auto& d:c.devices)
        if (junction_diode(d)) contacts.push_back(d.physics_start);
    // A resolved series diode has a private, algebraic junction
    // voltage. It can transfer several volts to the other winding
    // inside the tick. Bisect locally on junction motion. Both
    // refinements still integrate the complete circuit from start.
    const bool adapt=!contacts.empty();
    if (sine && !adapt) return false;
    constexpr int subdivisions=65536, max_grid=131072;

    Vec dx1, first;
    // A contact crossing into reverse saturation may require
    // smaller local intervals even with no stored charge.
    const int grid_limit=adapt ? max_grid : bare ? 8192 : 512;
    bool graded=bare;
    for (int n=1;;n*=2) {
        if (n>grid_limit) {
            if ((!adapt && !channel) || graded) break;
            // Retry with endpoint grading. Compare like grids only.
            graded=true;
            previous.clear();
            n=64;
        }
        if (tape) tape->clear();
        base=start;
        Vec lo=start, hi=start;
        Vec carry=start_tail ? *start_tail : Vec(c.size());
        // Tighten the motion scale too, so bisected intervals can
        // refine even when shorter than a cell of both base grids.
        const double voltage_step=.004/std::sqrt(n);
        double u=0, h=1./n;
        bool failed=false;
        int attempts=0;
        for (int k=1;k<=n;) {
            if (++attempts>2*max_grid) return false;
            // A winding may reach zero current just before the end
            // of this tick. While the last backward-Euler step still
            // straddles that event, the algebraic voltage is an average
            // of both sides. Grade the grid toward its endpoint:
            // u_k = 1 - (1 - k/n)^2 gives a final step of 1/n² tick.
            double remaining=1-(u+h);
            double alpha=1/(h*(end-t));
            if (graded) {
                remaining*=remaining;
                alpha/=2*(1-u)-h;
            }
            // A first-order endpoint test alone can take over a million
            // subdivisions near the logarithmic knee. Use SDIRK2 on
            // the smooth approach. Finish an unresolved steep descent
            // with a monotone backward Euler step on the finest cells.
            const bool sd=sine && h*n>1./subdivisions;
            if (sd) alpha/=sdirk::gamma;
            if (!std::isfinite(alpha)) return false;
            // Solve in increments. L*di + M*dj is well
            // conditioned even when subtracting two absolute fluxes
            // would return zero. Include the tail of x in static KCL.
            std::fill(dx.begin(),dx.end(),0);
            if (storage) plan.evaluate(base,end,source);
            bool retry=false;
            const double duration=1/(alpha*(sd ? sdirk::gamma : 1));
            auto stage=[&](double remaining, bool second) {
                double prior=infinity;
                for (int it=0;;++it) {
                    ++stats.newton;
                    for (int i=0;i<c.size();++i) {
                        double add=dx[i]+carry[i];
                        x[i]=base[i]+add;
                        double high=x[i]-base[i];
                        low[i]=(base[i]-(x[i]-high))+(add-high);
                    }
                    plan.evaluate(x,end,s);
                    for (int i=0;i<c.size();++i) rhs[i]=s.f[i]+drive[i]*remaining;
                    // In reverse bias the small remaining distance
                    // to -Is sets the diode voltage. Subtract the two
                    // large currents before adding the exponential.
                    for (auto [j,i,law] : reverse) if (x[j]<-law.scale)
                        rhs[j]=std::fma(law.is,std::exp(x[j]/law.scale),-(law.is+x[i]));
                    std::fill(norm.begin(),norm.end(),0);
                    for (auto [i,j,g]:s.df) {
                        rhs[i]+=g*low[j];
                        norm[i]+=std::abs(g*x[j]);
                    }
                    DrivenOverdrive::Tick tick{s.f,drive,remaining};
                    bool constrained=gate_bias.correct(x,rhs,nullptr,t,(end-t)*(1-remaining),
                                                       nullptr,&tick,&low);
                    // A junction stores nonlinear charge behind its
                    // contact. Use BDF's checked tangent integral when
                    // subtracting endpoint charges loses the increment.
                    if (storage) {
                        for (int i=0;i<c.size();++i) delta[i]=s.q[i]-source.q[i];
                        plan.add_storage(dx,delta);
                        diff.apply(c,plan,source,s,base,x,dx,delta,false,alpha);
                        for (int i=0;i<c.size();++i) rhs[i]+=alpha*delta[i];
                    } else for (auto [i,j,v]:s.dq)
                        rhs[i]+=alpha*v*(dx[j]-(second ? sdirk::ratio*dx1[j] : 0));
                    bool balanced=true;
                    for (int i=0;i<c.size();++i) {
                        double budget=.01*((i<c.nodes ? 1e-3 : 1.)*c.opt.atol+c.opt.rtol*std::abs(s.f[i]))
                                      +64*std::numeric_limits<double>::epsilon()*norm[i];
                        // In a floating dead-time interval the channel can
                        // carry less than a tick's change in winding current.
                        // Require the same tighter KCL as the entering step.
                        if (channel && i<c.nodes)
                            budget=std::min(budget,1e-5*c.opt.atol*std::sqrt(std::numeric_limits<double>::epsilon())
                                           +64*std::numeric_limits<double>::epsilon()*norm[i]);
                        if (!std::isfinite(rhs[i]) || !std::isfinite(budget)) return false;
                        balanced &= std::abs(rhs[i])<=budget;
                        rhs[i]=-rhs[i];
                    }
                    if (adapt && balanced && prior<.1) break;
                    cuts.balance(x,low,rhs);
                    try {
                        if (gate_bias.constrained_winding() && constrained) {
                            System reduced=s;
                            gate_bias.eliminate(reduced,rhs);
                            linear.solve(c,reduced,alpha,rhs,stats,x,end);
                        } else linear.solve(c,s,alpha,rhs,stats,x,end);
                    } catch (const Error& e) {
                        if (e.code!="E_BACKWARD" || !adapt) throw;
                        if (h*n<=1./subdivisions) failed=true;
                        retry=true;
                        break;
                    }
                    double update=0;
                    for (int i=0;i<c.size();++i)
                        update=std::max(update,std::abs(rhs[i])/tolerance(i,x[i]));
                    if (balanced && update<.1 && it && gate_bias.resolved(rhs)) break;
                    prior=update;
                    if (it>=(channel ? 96 : 48)) {
                        if (!adapt) return false;
                        if (sd) retry=true; else failed=true;
                        break;
                    }
                    // Avoid an exponential overflow on a trial that
                    // swings from reverse bias into forward conduction.
                    // The full undamped correction sets convergence.
                    for (const auto& d : reverse) {
                        int i=d.voltage;
                        rhs[i]=std::min(rhs[i],std::max(.1,-x[i]));
                    }
                    for (int i : contacts) {
                        rhs[i]=std::min(rhs[i],std::max(.1,-x[i]));
                    }
                    double gain=1;
                    if (gate_bias.clamped_winding())
                        for (const auto& d:c.devices) if (d.kind==Kind::D) {
                            auto drop=[&](const Vec& y){return get(y,d.pin[0])-get(y,d.pin[1]);};
                            if (drop(rhs)>0) gain=std::min(gain,std::max(.1,-drop(x))/drop(rhs));
                        }
                    for (int i=0;i<c.size();++i) dx[i]+=gain*rhs[i];
                }
                return true;
            };
            if (sd) {
                if (!stage(remaining+(1-sdirk::gamma)*duration/(end-t),false)) return false;
                dx1=dx;
                first=x;
                for (int i : contacts) retry |= std::abs(dx1[i])>voltage_step;
            }
            if (!failed && !retry && !stage(remaining,sd)) return false;
            if (failed) break;
            if (retry) { h*=.5; continue; }
            if (adapt && h*n>1./subdivisions) {
                bool refine=false;
                for (int i : contacts) refine |= std::abs(dx[i])>voltage_step;
                if (refine) { h*=.5; continue; }
            }
            if (tape) {
                if ((tape->size()+1)*c.size()>commutation_limit) return false;
                tape->push_back({duration,sd ? first : Vec{},x});
            }
            // Dyadic fractions hit the grid exactly. After crossing
            // the narrow knee, grow back toward the base grid.
            u+=h;
            if (u==double(k)/n) ++k;
            h=std::min(2*h,double(k)/n-u);
            for (int i=0;i<c.size();++i) {
                if (sd) {
                    lo[i]=std::min(lo[i],first[i]);
                    hi[i]=std::max(hi[i],first[i]);
                }
                lo[i]=std::min(lo[i],x[i]);
                hi[i]=std::max(hi[i],x[i]);
            }
            carry=low;
            base=x;
        }
        if (failed) continue;
        if (n>=4 && !previous.empty()) {
            double error=0;
            for (int i=0;i<c.size();++i) {
                // Do not hide a resolved interior excursion from extrema
                // and crossing queries when only endpoints can be sampled.
                double interior=std::max(std::min(start[i],x[i])-lo[i],hi[i]-std::max(start[i],x[i]));
                error=std::max(error,std::max(interior,std::abs(x[i]-previous[i]))/tolerance(i,x[i]));
            }
            if (error<.25) {
                unresolved.assign(c.size(),0);
                for (int i=0;i<c.size();++i)
                    if (std::abs(x[i]-start[i])>tolerance(i,x[i])) unresolved[i]=x[i]-start[i];
                finish=x;
                if (end_tail) *end_tail=low;

                const char* note=sine ? " Refined diode commutation inside one time tick with SDIRK2 and backward Euler."
                                : channel ? " Refined MOS commutation inside one time tick with backward Euler."
                                         : " Refined diode commutation inside one time tick with backward Euler.";
                if (stats.dispatch.find(note)==string::npos) stats.dispatch+=note;
                return true;
            }
        }
        previous=x;
    }
    return false;
}

}
