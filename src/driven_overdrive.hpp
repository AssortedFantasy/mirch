#pragma once
#include "circuit.hpp"
#include "level1_bias.hpp"
#include "system.hpp"
#include "junction_diode.hpp"

namespace mirch {

// PWL or PULSE value at t + dt, measured relative to target. Stay on
// the affine segment starting at t, including for a sub-tick dt.
detail::DoubleDouble affine_overdrive(const Device&, double t, double target, double dt);

// A floating driver fixes Vgs exactly. Close to threshold, rounding
// Vg and Vs separately before subtracting Vto destroys the derivative
// of the saturation current. A winding turns this into L*dI/dt volts.
class DrivenOverdrive {
    struct Control {
        const Device *mos, *gate;
        double sign;
    };
    vector<Control> controls;
    bool constrained=false, unshunted=false, bare=false;
    struct ClampedWinding {
        const Device *mos, *gate, *coil;
    };
    vector<ClampedWinding> clamped;
    struct Correction {
        const Device* mos;
        double gain, offset;
        bool knee;
    };
    vector<Correction> fixes;
public:
    explicit DrivenOverdrive(const Circuit& c) {
        auto candidate=[](const Device& d) {
            return (d.kind==Kind::NMOS || d.kind==Kind::PMOS) && d.model.level==1 &&
                   !d.physics && !d.model.uses_osdi() && !d.model.cgs && !d.model.cgd && !d.model.gamma;
        };
        if (std::none_of(c.devices.begin(),c.devices.end(),candidate) ||
            std::none_of(c.devices.begin(),c.devices.end(),
                         [](const Device& d){ return d.kind==Kind::L; })) return;
        vector<bool> winding(c.nodes);
        vector<int> paths(c.nodes);
        vector<vector<const Device*>> ramps(c.nodes);
        for (const auto& d : c.devices) {
            if (d.kind!=Kind::K) {
                bool mos=d.kind==Kind::NMOS || d.kind==Kind::PMOS;
                for (int i : {d.pin[0],d.pin[mos ? 2 : 1]}) if (i>=0) ++paths[i];
            }
            if (d.kind==Kind::L)
                for (int i : {d.pin[0],d.pin[1]}) if (i>=0) winding[i]=true;
            if (d.kind==Kind::V && (d.source.wave==Wave::Pulse || d.source.wave==Wave::PWL))
                for (int i : {d.pin[0],d.pin[1]}) if (i>=0) ramps[i].push_back(&d);
        }
        for (const auto& d : c.devices) if (d.kind==Kind::C)
            for (int i : {d.pin[0],d.pin[1]}) if (i>=0) winding[i]=false;
        bool drain_drive=false;
        // Both a source follower and a common-source switch can feed
        // an unshunted winding. The gate source fixes Vgs in either
        // case. The gate itself must be unloaded for the path count.
        for (const auto& d : c.devices) {
            if (!candidate(d)) continue;
            auto [a,g,b,bulk]=d.pin;
            if (g==b) continue;
            bool follower=b>=0 && winding[b];
            bool drain=a>=0 && winding[a] && paths[a]==2;
            if (!follower && !drain) continue;
            for (auto v : ramps[g>=0 ? g : b]) {
                if (v->pin[0]==g && v->pin[1]==b) controls.push_back({&d,v,1});
                else if (v->pin[1]==g && v->pin[0]==b) controls.push_back({&d,v,-1});
                else continue;
                drain_drive |= drain && b<0 && paths[g]==1;
                unshunted |= g>=0 && paths[g]==1 && (drain || (follower && paths[b]==3));
            }
        }
        // Even with channel-length modulation, the output conductance
        // vanishes quadratically at cutoff. Restart there if the only
        // return for the winding is this channel and its gate driver.
        // Keep a shunted modulated bridge on its usual controller.
        constrained=(unshunted || std::any_of(controls.begin(),controls.end(),[](const Control& x) {
            return !x.mos->model.lambda;
        })) && std::any_of(c.devices.begin(),c.devices.end(),
            [](const Device& d){ return junction_diode(d) && junction_storage(d); });
        // Without junction storage a reverse-biased contact can still
        // clamp a coupled winding current at -Is. The opposite winding
        // sees the same prescribed-current knee as a charged bridge.
        bare=drain_drive && !constrained &&
             std::any_of(c.devices.begin(),c.devices.end(),[](const Device& d){ return d.kind==Kind::K; }) &&
             std::any_of(c.devices.begin(),c.devices.end(),junction_diode);
        constrained |= bare;
        // In a floating gate loop with a bare catch diode, reverse
        // saturation leaves the channel as the only winding drive.
        // Keep the ordinary path for a shunt or a second winding.
        for (auto [d,v,sign] : controls) {
            int g=d->pin[1], b=d->pin[2];
            if (d->model.lambda || g<0 || b<0 || d->pin[0]==b) continue;
            const Device* coil=nullptr;
            bool diode=false, eligible=true;
            for (const auto& part : c.devices) {
                if (&part==d || &part==v) continue;
                if (part.kind==Kind::K || part.physics) { eligible=false; break; }
                if (std::find(part.pin.begin(),part.pin.end(),g)!=part.pin.end()) { eligible=false; break; }
                if (std::find(part.pin.begin(),part.pin.end(),b)==part.pin.end()) continue;
                if (part.kind==Kind::L && !coil && part.source.wave==Wave::DC) coil=&part;
                else if (part.kind==Kind::D) diode=true;
                else { eligible=false; break; }
            }
            if (eligible && coil && diode) clamped.push_back({d,v,coil});
        }
        constrained |= !clamped.empty();
    }
    bool bare_rectifier() const { return bare; }
    bool constrained_winding() const { return constrained; }
    bool unshunted_winding() const { return constrained && unshunted; }
    bool clamped_winding() const { return !clamped.empty(); }

    // A terminal residual well below the current tolerance can
    // become a large L*residual/h voltage on the following tick.
    // Project the winding current through its algebraic KCL row.
    // The caller re-evaluates every residual before accepting.
    bool project(const Vec& base, Vec& x, Vec& dx, const Vec& flow, double t) const {
        bool changed=false;
        for (auto [d,v,l] : clamped) {
            auto bias=level1_bias(*d,x);
            if (bias.vds<=bias.over || bias.over<=0) continue;
            // Only on the rising overdrive ramp near the supply rail.
            // The turn-off arc has an active diode, and projecting
            // its current separately from the voltage is ill conditioned.
            double polarity=(d->kind==Kind::NMOS ? 1 : -1)*(v->pin[0]==d->pin[1] ? 1 : -1);
            if (polarity*v->source.right_slope(t)<=0 ||
                bias.vds>std::abs(get(x,l->pin[0])-get(x,l->pin[1]))) continue;
            int b=d->pin[2], i=l->branch;
            double correction=(l->pin[0]==b ? -1 : 1)*flow[b];
            dx[i]+=correction;
            x[i]=base[i]+dx[i];
            changed=true;
        }
        return changed;
    }

    // SDIRK differentiates a prescribed quadratic current with a
    // first-order error at each stage. Lift its known quadratic part
    // P = beta * Vgs'(t)^2 * dt^2 / 2 out of the flux and supply dP/dt
    // exactly. The two voltage corrections have zero weighted mean.
    // All other current, including the diode, still enters the solve.
    void lift(const Vec& x, Vec& rhs, double t, double h, double weight) const {
        for (auto [d,v,l] : clamped) {
            auto bias=level1_bias(*d,x);
            if (bias.vds<=bias.over || bias.over<=0) continue;
            double slope=v->source.right_slope(t);
            double sign=(l->pin[0]==d->pin[2] ? 1 : -1)*(d->kind==Kind::NMOS ? 1 : -1);
            rhs[l->branch]+=sign*weight*h*.5*l->value*d->model.kp*(d->w/d->l)*slope*slope;
        }
    }

    // Restart the history at the change in slope of the winding
    // voltage. Trap also carries the arriving voltage into the next step.
    double boundary(double t, double end) const {
        for (auto [d,v,s] : controls) {
            double slope=v->source.right_slope(t);
            if (!slope) continue;
            double when=t-double(affine_overdrive(*v,t,d->model.vto*s,0))/slope;
            if (when>t) end=std::min(when,end);
        }
        return end;
    }

    // A small allowed Newton voltage error can still put the entering
    // winding current above the square-law ceiling. A following step
    // would turn the excess into a spurious L*delta(I)/h spike.
    bool resolved(const Vec& dx) const {
        for (auto [d,g,offset,knee] : fixes)
            if (knee && std::abs(get(dx,d->pin[0])-get(dx,d->pin[2]))>1e-10) return false;
        return true;
    }

    // With a prescribed Vgs its correction has already been included
    // in I(Vgs,Vds). Cancel the two gm entries before factorization.
    // Otherwise subtracting two large, nearly equal node corrections
    // can lose the winding drive entirely. Keep the gate's own KVL.
    void eliminate(System& sys, Vec& rhs) const {
        sys.layout.reset();
        sys.csc.reset();
        for (auto [d,g,offset,knee] : fixes) {
            auto cancel=[&](int row,double sign) {
                if (row<0) return;
                if (d->pin[1]>=0) sys.df.push_back({row,d->pin[1],-sign*g});
                if (d->pin[2]>=0) sys.df.push_back({row,d->pin[2],sign*g});
                rhs[row]+=sign*offset;
            };
            cancel(d->pin[0],1);
            cancel(d->pin[2],-1);
        }
    }
    struct Tick {
        const Vec &residual, &drive;
        double remaining;
    };
    bool correct(const Vec& x, Vec& flow, Vec* currents, double t, double dt,
                 const Vec* tail=nullptr, const Tick* tick=nullptr, const Vec* low=nullptr) {
        fixes.clear();
        constexpr double eps=std::numeric_limits<double>::epsilon();
        bool near=false;
        for (auto [d,v,s] : controls) {
            auto bias=level1_bias(*d,x,nullptr,tail);
            double scale=std::abs(get(x,d->pin[1]))+std::abs(get(x,d->pin[2]))+std::abs(d->model.vto);
            // On the saturation side and the adjacent half of the
            // triode region the two squares below do not nearly cancel.
            // Incremental KVL can put the rounded overdrive just
            // below zero on the first conducting tick. Keep using
            // the prescribed value on both sides of cutoff.
            double threshold=std::cbrt(eps)*scale;
            bool near_saturation=constrained && bias.vds>=.5*bias.over && bias.over>=-threshold;
            if (bias.vds<0 || (!near_saturation && std::abs(bias.over)>threshold)) continue;
            auto exact=(d->kind==Kind::NMOS ? s : -s)*affine_overdrive(*v,t,s*d->model.vto,dt);
            double over=double(exact);
            // Incremental KVL can accumulate more than one subtraction's
            // rounding error over successive ramps. While both biases
            // are on the well-conditioned side of the knee, eliminate
            // the prescribed Vgs throughout Newton. Switching back to
            // rounded terminals here injects L*delta(I)/h into the next
            // tick. The driver still has to pass its own KVL check.
            bool prescribed=near_saturation && over>=-threshold && bias.vds>=.5*over;
            if (!prescribed && std::abs(over-bias.over)>64*eps*scale) continue;
            near=true;
            bool knee=near_saturation && bias.vds<over && over-bias.vds<1e-4*scale;
            auto old=level1_channel(*d,bias);
            bias.over=over;
            double now=level1_channel(*d,bias).current;
            double delta=now-old.current;
            // i = beta/2 * (u^2 - max(u-Vds,0)^2). Retain both
            // words through the subtraction of the original stamp.
            if (near_saturation && over>0) {
                double beta=d->model.kp*(d->w/d->l);
                auto excess=exact-bias.vds;
                if (excess.hi<0) excess={};
                auto current=(exact*exact-excess*excess)*((d->kind==Kind::NMOS ? .5 : -.5)*beta);
                if (d->model.lambda)
                    current=current*(detail::DoubleDouble(1)+detail::DoubleDouble(bias.vds)*d->model.lambda);
                delta=double(current-old.current);
            }
            // Remove the gate contribution to G*tail. BDF may also
            // have replaced the channel current with a refined stamp.
            if (constrained) {
                auto leading=level1_bias(*d,x);
                auto raw=level1_channel(*d,leading);
                if (leading.vds<0) raw.gm=-raw.gm;
                double offset=0;
                if (low) offset=raw.gm*(get(*low,d->pin[1])-get(*low,d->pin[2]))-
                    (tail ? old.current-raw.current : 0.);
                fixes.push_back({d,raw.gm,offset,knee});
            } else if (tick)
                delta+=s*old.gm*(tick->residual[v->branch]+tick->drive[v->branch]*tick->remaining);
            auto update=[&](int i,double change) {
                if (i<0) return;
                flow[i]+=change;
                if (currents) (*currents)[i]+=std::abs(now)-std::abs(old.current);
            };
            update(d->pin[0],delta);
            update(d->pin[2],-delta);
        }
        return near;
    }
};
}
