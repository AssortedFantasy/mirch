#include "commutation.hpp"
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
                      const Vec* start_tail, Vec* end_tail) {
    if (std::nextafter(t,end)!=end) return false;
    bool winding=false, diode=false, channel=false;
    Vec drive(c.size());
    for (const auto& d:c.devices) {
        if (continuous_switch(d)) continue;
        if ((d.kind==Kind::NMOS || d.kind==Kind::PMOS) && d.model.level==1 &&
            !d.physics && !d.model.cgs && !d.model.cgd) {
            channel=true;
            continue;
        }
        if (d.kind==Kind::D || (junction_diode(d) && !junction_storage(d) && !junction_breakdown(d))) {
            diode=true;
            continue;
        }
        if (d.kind==Kind::K || d.kind==Kind::R) continue;
        if (d.kind==Kind::V || d.kind==Kind::I) {
            // Caller stays strictly inside a source segment. Reconstruct
            // the affine source in local coordinates, without rounding a
            // substep time back to either endpoint.
            if (d.source.wave==Wave::DC) continue;
            if (d.source.wave!=Wave::Pulse && d.source.wave!=Wave::PWL) return false;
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
        // In particular no hidden history, discrete events or nonlinear Q.
        return false;
    }
    if (!winding || !(diode || channel)) return false;

    DevicePlan plan(c);
    DrivenOverdrive gate_bias(c);
    plan.split_storage();
    System s;
    NodalLinear linear;
    linear.prepare(c,true);
    linear.prepare_floating(c);
    auto tolerance=[&](int i,double x) {
        return (i<c.nodes ? 1. : 1e-3)*c.opt.atol+c.opt.rtol*std::abs(x);
    };
    Vec previous, dx(c.size()), base, x(c.size()), rhs(c.size()), norm(c.size()), low(c.size());
    bool graded=false;
    for (int n=1;;n*=2) {
        if (n>512) {
            if (!channel || graded) break;
            // Retry a failed endpoint comparison on nested grids
            // of 64 to 512 substeps. Compare like grids only.
            graded=true;
            previous.clear();
            n=64;
        }
        base=start;
        Vec lo=start, hi=start;
        Vec carry=start_tail ? *start_tail : Vec(c.size());
        for (int k=1;k<=n;++k) {
            // A winding may reach zero current just before the end
            // of this tick. While the last backward-Euler step still
            // straddles that event, the algebraic voltage is an average
            // of both sides. Grade the MOS grid toward its endpoint:
            // u_k = 1 - (1 - k/n)^2 gives a final step of 1/n² tick.
            double remaining=double(n-k)/n;
            double alpha=n/(end-t);
            if (graded) {
                remaining*=remaining;
                alpha*=double(n)/(2*(n-k)+1);
            }
            if (!std::isfinite(alpha)) return false;
            // Solve backward Euler in increments. L*di + M*dj is well
            // conditioned even when subtracting two absolute fluxes
            // would return zero. Include the tail of x in static KCL.
            std::fill(dx.begin(),dx.end(),0);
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
                std::fill(norm.begin(),norm.end(),0);
                for (auto [i,j,g]:s.df) {
                    rhs[i]+=g*low[j];
                    norm[i]+=std::abs(g*x[j]);
                }
                DrivenOverdrive::Tick tick{s.f,drive,remaining};
                gate_bias.correct(x,rhs,nullptr,t,(end-t)*(1-remaining),nullptr,&tick);
                for (auto [i,j,v]:s.dq) rhs[i]+=alpha*v*dx[j];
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
                linear.solve(c,s,alpha,rhs,stats,x,end);
                double update=0;
                for (int i=0;i<c.size();++i)
                    update=std::max(update,std::abs(rhs[i])/tolerance(i,x[i]));
                if (balanced && update<.1 && it) break;
                if (it>=(channel ? 96 : 48)) return false;
                for (int i=0;i<c.size();++i) dx[i]+=rhs[i];
            }
            for (int i=0;i<c.size();++i) {
                lo[i]=std::min(lo[i],x[i]);
                hi[i]=std::max(hi[i],x[i]);
            }
            carry=low;
            base=x;
        }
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
                const char* note=channel ? " Refined MOS commutation inside one time tick with backward Euler."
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
