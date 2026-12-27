#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace buck {

// The lab uses A, V, us, uH, uF, ohm and uJ internally.
constexpr double T = 2, slew = 0.002, dead = 0.020, rail = 12, target = 4.8;
constexpr double L = 10, C = 22, Rw = .020, R = 2.4;
constexpr double vto = 2, beta = 4, Is = 1e-12;
constexpr double vt = 300.15*1.380649e-23/1.602176634e-19;
constexpr double Cgate = .0001, Rgate = 1;
constexpr double gate_loss = 4*Rgate*Cgate*Cgate*rail*rail/slew;

struct State {
    double i = 1.711895419, v = 4.799107002, d = .4;
    double energy() const { return .5*(L*i*i+C*v*v); }
};

struct Energy {
    double input = 0, load = 0, winding = 0, switches = 0;
    Energy& operator+=(const Energy& other) {
        input += other.input;
        load += other.load;
        winding += other.winding;
        switches += other.switches;
        return *this;
    }
    Energy operator*(double w) const {
        return {input*w, load*w, winding*w, switches*w};
    }
};

struct Cycle {
    State x;
    double mean = 0, lo, hi;
    Energy e;
    explicit Cycle(State initial) : x(initial), lo(x.v), hi(x.v) {}
    void close(double gain, double kick) {
        mean /= T;
        x.d = std::clamp(x.d+gain*(target-mean)+kick, .1, .8);
    }
    void point(double v) {
        lo = std::min(lo, v);
        hi = std::max(hi, v);
    }
};

inline void check_current(double i) {
    if (!(i >= .1 && i <= 7))
        throw std::runtime_error("outside model range 0.1 <= i <= 7 A");
}

struct Drive { double sw, high; }; // switching node voltage, rail current
struct Slope {
    double di, dv, v;
    Energy e;
};

inline Slope balance(double i, double v, Drive p, double g) {
    check_current(i);
    return {(p.sw-v-Rw*i)/L, (i-g*v)/C, v,
            {rail*p.high, g*v*v, Rw*i*i, rail*p.high-p.sw*i}};
}

// Holds in continuous conduction. The off-state and reverse diode currents
// are below 1e-9 A in the intended 0.1-7 A range.
enum Phase { H, D, N };
inline Drive hold(Phase p, double i) {
    const double x = (rail-vto);
    double y = 2*i/beta;
    if (p == H) return {rail-y/(x+std::sqrt(x*x-y)), i};
    if (p == N) return {-y/(x+std::sqrt(x*x+y)), 0};
    return {-vt*std::log1p(i/Is), 0};
}

// Integrate over a high gate ramp at frozen tank current. Below threshold,
// the low diode carries the tank current. In saturation it carries i-P.
// Above gate overdrive s the PMOS alone conducts in triode. At the boundary
// the voltage is discontinuous in the zero channel-modulation limit.
inline Drive high_edge(double i) {
    const double s = std::sqrt(2*i/beta), a = rail-vto;
    const double vd = vt*std::log1p(i/Is);
    const double off = -vd*(vto+s) + 2*vt*s*(1-std::log(2.));
    const double triode = (a-s)*rail - .5*(a*a-s*s-a*std::sqrt(a*a-s*s)
                                                   + s*s*std::acosh(a/s));
    return {(off+triode)/rail, i*(a-2*s/3)/rail};
}

// For a low gate ramp let y = -Vsw, k = i - Is*expm1(y/vt). The inverse
// characteristic is u(y) = Vt + k/(beta*y) - y/2 in triode and
// Vt + sqrt(2k/beta) - y in saturation. Integrate that inverse instead of
// resolving diode turn-on in time.
inline Drive low_edge(double i) {
    double yd = vt*std::log1p(i/Is), ymin = -hold(N,i).sw;
    double s = std::sqrt(2*(i+Is)/beta), y = std::min(s, yd);
    // Root k(y) = beta*y*y/2 separates triode from saturation.
    for (int j=0; j<12; ++j) {
        double e = Is*std::exp(y/vt);
        double step = (.5*beta*y*y + e - (i+Is))/(beta*y + e/vt);
        y -= step;
        if (std::abs(step) < 1e-13) break;
    }
    // Is*Ei(z). Small arguments contribute negligibly. For z > 12
    // use the asymptotic expansion with the first five coefficients.
    auto correction = [](double z) {
        if (z < 12) return 0.;
        return Is*std::exp(z)/z*(1+(1+(2+(6+24/z)/z)/z)/z);
    };
    double triode = ((i+Is)*std::log(y/ymin) - correction(y/vt)
                      + correction(ymin/vt))/beta - .25*(y-ymin)*(y+ymin);
    double z = std::sqrt(-std::expm1((y-yd)/vt));
    double sat = s*(yd-y+2*vt*(std::log1p(z)-z)) - .5*(yd-y)*(yd+y);
    return {-(rail*ymin + vto*(yd-ymin) + triode + sat)/rail, 0};
}

inline void segment(Cycle& c, Phase p, double g, double h) {
    // One RK4 update of an entire hold. The stationary voltage in the
    // interior is found on its cubic Hermite interpolant.
    auto step = [&](double i, double v) { return balance(i,v,hold(p,i),g); };
    auto& x = c.x;
    double v0 = x.v;
    auto a = step(x.i, x.v);
    auto b = step(x.i+.5*h*a.di, x.v+.5*h*a.dv);
    auto d = step(x.i+.5*h*b.di, x.v+.5*h*b.dv);
    auto f = step(x.i+h*d.di, x.v+h*d.dv);
    x.i += (h/6)*(a.di+2*(b.di+d.di)+f.di);
    x.v += (h/6)*(a.dv+2*(b.dv+d.dv)+f.dv);
    c.mean += (h/6)*(a.v+2*(b.v+d.v)+f.v);
    c.e += a.e*(h/6);
    c.e += b.e*(h/3);
    c.e += d.e*(h/3);
    c.e += f.e*(h/6);
    check_current(x.i);
    c.point(x.v);
    double m0 = h*a.dv, m1 = h*(x.i-g*x.v)/C, dv = x.v-v0;
    double b2 = 3*dv-2*m0-m1, b3 = m0+m1-2*dv;
    double disc = b2*b2-3*m0*b3;
    if (disc >= 0) {
        double z = -b2 - std::copysign(std::sqrt(disc), b2);
        auto root = [&](double t) {
            if (t > 0 && t < 1) c.point(v0 + t*(m0+t*(b2+t*b3)));
        };
        if (z != 0) root(m0/z);
        if (b3 != 0) root(z/(3*b3));
    }
}

inline void edge(Cycle& c, double g, bool high) {
    auto& x = c.x;
    // Evaluate the ramp integrals once at the entering current. Correct
    // tank currents for the mean slope over these two nanoseconds.
    auto p = high ? high_edge(x.i) : low_edge(x.i);
    auto a = balance(x.i,x.v,p,g);
    auto b = balance(x.i+.5*slew*a.di, x.v+.5*slew*a.dv,p,g);
    x.i += slew*b.di;
    x.v += slew*b.dv;
    c.mean += slew*b.v;
    c.e += b.e*slew;
    check_current(x.i);
    c.point(x.v);
}

inline Cycle cycle(State x, double g, double gain, double kick) {
    Cycle c(x);
    edge(c,g,true);
    segment(c,H,g,T*x.d-slew);
    edge(c,g,true);
    segment(c,D,g,dead);
    edge(c,g,false);
    segment(c,N,g,T*(1-x.d)-3*slew-2*dead);
    edge(c,g,false);
    segment(c,D,g,dead);
    c.close(gain,kick);
    return c;
}

} // namespace buck
