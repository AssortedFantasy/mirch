#pragma once
#include "plant.hpp"

namespace buck::reference {

// Independent instantaneous KCL oracle. Use signed source-drain reversal,
// the two Shockley diodes and a bracketed Newton iteration throughout.
// gp and gn denote positive magnitudes of source-relative gate drives.
struct Channel { double current, slope; };
inline Channel channel(double gate, double drain) {
    double s = std::min(0.,drain);
    double v = std::abs(drain);
    double over = std::max(0.,gate-s-vto);
    double m = std::min(v,over);
    double slope = (drain<0 ? over : over-m)*beta;
    return {std::copysign(beta*m*(over-.5*m), drain), slope};
}

inline Drive node(double i, double gp, double gn) {
    double lo = -1.5, hi = rail;
    double y = (gp>vto && channel(gp,rail).current >= i)
              ? rail : (gn>vto+2 ? 0 : -.8);
    for (int j=0; j<58; ++j) {
        Channel p = channel(gp,rail-y), n = channel(gn,y);
        double dh = Is*std::exp((y-rail)/vt);
        double dl = Is*std::exp(-y/vt);
        double err = p.current-n.current+dl-dh-i;
        if (std::abs(err) < 1e-11) return {y, p.current-dh+Is};
        if (err > 0) lo = y; else hi = y;
        double trial = y + err/(p.slope+n.slope+(dh+dl)/vt);
        y = lo < trial && trial < hi ? trial : (lo+hi)*.5;
    }
    throw std::runtime_error("reference switching-node KCL did not converge");
}

// Ordinary fixed-step RK4 with knots at every gate corner and load edit.
// The oracle samples extrema on its own time grid.
inline Cycle period(State start, double g, double gain, int subdivisions, double kick,
                    double edit = T, double new_g = 0) {
    Cycle c(start);
    auto gates = [&](double t) {
        double high = std::min(t, T*start.d+slew-t)/slew;
        double low = std::min(t-(T*start.d+slew+dead), T-dead-t)/slew;
        return std::array{rail*std::clamp(high,0.,1.), rail*std::clamp(low,0.,1.)};
    };
    auto rhs = [&](double t, double i, double v) {
        check_current(i);
        auto [gp,gn] = gates(t);
        auto [u,ip] = node(i,gp,gn);
        double pin = rail*ip;
        return Slope{(u-v-i*Rw)/L,(i-g*v)/C,v,{pin,v*v*g,Rw*i*i,pin-u*i}};
    };
    auto range = [&](double a, double b, int n) {
        double h=(b-a)/n;
        for (int k=0; k<n; ++k) {
            auto& x=c.x;
            double t = a+k*h;
            auto p=rhs(t, x.i, x.v);
            auto q=rhs(t+.5*h, x.i+.5*h*p.di, x.v+.5*h*p.dv);
            auto r=rhs(t+.5*h, x.i+.5*h*q.di, x.v+.5*h*q.dv);
            auto s=rhs(t+h, x.i+h*r.di, x.v+h*r.dv);
            for (auto stage : {p,q,r,q,r,s}) {
                x.i += (h/6)*stage.di;
                x.v += (h/6)*stage.dv;
                c.mean += (h/6)*stage.v;
                c.e += stage.e*(h/6);
            }
            check_current(x.i);
            c.point(x.v);
        }
    };
    double a=0;
    auto advance = [&](double end, int count) {
        if (edit >= a && edit < end) {
            if (edit > a) range(a,edit,count);
            a=edit;
            g=new_g;
        }
        range(a,end,count);
        a=end;
    };
    int ramp=subdivisions, hold_steps=std::max(8,subdivisions/4);
    double down=T*start.d;
    advance(slew,ramp);
    advance(down,hold_steps);
    advance(down+slew,ramp);
    advance(down+slew+dead,4);
    advance(down+2*slew+dead,hold_steps);
    advance(T-slew-dead,hold_steps);
    advance(T-dead,hold_steps);
    advance(T,4);
    c.x.d = std::clamp(start.d+gain*(target-c.mean/T)+kick, .1,.8);
    c.mean /= T;
    return c;
}

} // namespace buck::reference
