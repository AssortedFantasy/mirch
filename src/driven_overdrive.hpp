#pragma once
#include "circuit.hpp"
#include "level1_bias.hpp"

namespace mirch {

// PWL or PULSE value at t + dt, measured relative to target. Stay on
// the affine segment starting at t, including for a sub-tick dt.
double affine_overdrive(const Device&, double t, double target, double dt);

// A floating driver fixes Vgs exactly. Close to threshold, rounding
// Vg and Vs separately before subtracting Vto destroys the derivative
// of the saturation current. A winding turns this into L*dI/dt volts.
class DrivenOverdrive {
    struct Control {
        const Device *mos, *gate;
        double sign;
    };
    vector<Control> controls;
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
        vector<vector<const Device*>> ramps(c.nodes);
        for (const auto& d : c.devices) {
            if (d.kind==Kind::L)
                for (int i : {d.pin[0],d.pin[1]}) if (i>=0) winding[i]=true;
            if (d.kind==Kind::V && (d.source.wave==Wave::Pulse || d.source.wave==Wave::PWL))
                for (int i : {d.pin[0],d.pin[1]}) if (i>=0) ramps[i].push_back(&d);
        }
        for (const auto& d : c.devices) if (d.kind==Kind::C)
            for (int i : {d.pin[0],d.pin[1]}) if (i>=0) winding[i]=false;
        for (const auto& d : c.devices) {
            if (!candidate(d)) continue;
            int g=d.pin[1], b=d.pin[2];
            if (b<0 || !winding[b] || g==b) continue;
            for (auto v : ramps[b]) {
                if (v->pin[0]==g) controls.push_back({&d,v,1});
                if (v->pin[1]==g) controls.push_back({&d,v,-1});
            }
        }
    }

    // A trapezoidal step straddling turn-on would carry the wrong
    // arriving winding voltage into the following step.
    double boundary(double t, double end) const {
        for (auto [d,v,s] : controls) {
            double slope=v->source.right_slope(t);
            if (!slope) continue;
            double when=t-affine_overdrive(*v,t,d->model.vto*s,0)/slope;
            if (when>t) end=std::min(when,end);
        }
        return end;
    }

    struct Tick {
        const Vec &residual, &drive;
        double remaining;
    };
    bool correct(const Vec& x, Vec& flow, Vec* currents, double t, double dt,
                 const Vec* tail=nullptr, const Tick* tick=nullptr) const {
        constexpr double eps=std::numeric_limits<double>::epsilon();
        bool near=false;
        for (auto [d,v,s] : controls) {
            auto bias=level1_bias(*d,x,nullptr,tail);
            double scale=std::abs(get(x,d->pin[1]))+std::abs(get(x,d->pin[2]))+std::abs(d->model.vto);
            if (bias.vds<0 || std::abs(bias.over)>std::cbrt(eps)*scale) continue;
            double over=(d->kind==Kind::NMOS ? s : -s)*affine_overdrive(*v,t,s*d->model.vto,dt);
            // Substitute the prescribed difference only when it agrees
            // with the Newton iterate to terminal rounding error.
            if (std::abs(over-bias.over)>64*eps*scale) continue;
            near=true;
            auto old=level1_channel(*d,bias);
            bias.over=over;
            double now=level1_channel(*d,bias).current;
            double delta=now-old.current;
            // Sub-tick Newton uses absolute KVL and includes G*tail.
            // Eliminate the gate correction with its voltage-source
            // row so that the prescribed drop is counted only once.
            if (tick)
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
