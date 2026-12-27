#include "device_plan.hpp"
#include "bipolar.hpp"
#include "dc.hpp"

#include <cmath>

namespace mirch {
namespace {

// Use two independent junction coordinates throughout the intrinsic model.
// Differentiating both currents and stored charges this way keeps the
// transit-time cross derivative in DC linearization, AC and transients.
struct Jet {
    double v, be, bc;
    Jet(double v, double be = 0, double bc = 0) : v(v), be(be), bc(bc) {}
};

Jet operator+(Jet a, Jet b) { return {a.v+b.v, a.be+b.be, a.bc+b.bc}; }
Jet operator-(Jet a, Jet b) { return {a.v-b.v, a.be-b.be, a.bc-b.bc}; }
Jet operator*(Jet a, Jet b) {
    return {a.v*b.v, a.be*b.v+a.v*b.be, a.bc*b.v+a.v*b.bc};
}
Jet operator/(Jet a, Jet b) {
    double q = a.v/b.v;
    return {q, (a.be-q*b.be)/b.v, (a.bc-q*b.bc)/b.v};
}
Jet compose(Jet x, double value, double slope) { return {value, x.be*slope, x.bc*slope}; }

// The traditional cubic tail below -3 emission voltages matches both
// Shockley current and differential conductance at the join.
Jet junction(Jet voltage, double scale, double saturation) {
    if (!saturation) return 0;
    double z = voltage.v/scale;
    if (z < -3) {
        double a = -3/z;
        double tail = saturation * std::exp(-3.) * a*a*a;
        return compose(voltage, tail-saturation, -3*tail/voltage.v);
    }
    double i = z < 700 ? saturation*std::expm1(z)
                       : std::exp(std::log(saturation)+z)-saturation;
    return compose(voltage, i, (i+saturation)/scale);
}

// Integrate C(V) to the forward-bias knee, then integrate its tangent.
// Both the charge and its first derivative are continuous at the knee.
Jet depletion(Jet v, double cap, double potential, double grade, double knee) {
    if (!cap) return 0;
    if (!grade) return cap*v;
    double u = std::min(v.v/potential, knee);
    double a = std::log1p(-u);
    double q = -cap*potential*std::expm1((1-grade)*a)/(1-grade);
    double c = cap*std::exp(-grade*a);
    double excess = std::max(v.v-knee*potential, 0.);
    double dc = c*grade*excess/(potential*(1-knee));
    return compose(v, q+excess*(c+0.5*dc), c+dc);
}

[[noreturn]] void invalid(const Device& d, const char* reason) {
    throw Error("E_DEVICE", d.origin + " " + d.name + " " + reason +
                ". Check bipolar junction biases, area and model parameters.");
}

} // namespace

void stamp_bipolar(const Device& d, const Vec& x, DeviceOutput& s, Vec* currents, const DCNodes* wide) {
    auto [c,b,e,sub] = d.pin;
    const auto& m = *d.model.bipolar;
    double sign = d.kind == Kind::NPN ? 1 : -1;
    double area = d.value;
    auto drop = [&](int p, int n) { return wide ? wide->drop(p,n) : get(x,p)-get(x,n); };
    Jet be{sign*drop(b,e),1,0};
    Jet bc{sign*drop(b,c),0,1};
    Jet forward = junction(be,m.nf*m.vt,m.is);
    Jet reverse = junction(bc,m.nr*m.vt,m.is);
    Jet ibf = forward/m.bf + junction(be,m.ne*m.vt,m.ise);
    Jet ibr = reverse/m.br + junction(bc,m.nc*m.vt,m.isc);

    // Work per unit emitter area. Using the reciprocal base charge avoids
    // division by a large Early factor on a saturated trial iterate.
    Jet inverse_charge = 1;
    if (m.vaf) inverse_charge = inverse_charge-bc/m.vaf;
    if (m.var) inverse_charge = inverse_charge-be/m.var;
    if (!(inverse_charge.v > 0)) invalid(d, "nonpositive Early factor");
    if (m.ikf || m.ikr) {
        Jet injection = 1;
        if (m.ikf) injection = injection+4*(forward/m.ikf);
        if (m.ikr) injection = injection+4*(reverse/m.ikr);
        if (!(injection.v > 0)) invalid(d, "invalid high-injection charge");
        double power = m.nkf == .5 ? std::sqrt(injection.v) : std::pow(injection.v,m.nkf);
        Jet high = compose(injection,power,m.nkf*power/injection.v);
        inverse_charge = 2*inverse_charge/(1+high);
    }
    Jet transport = (forward-reverse)*inverse_charge;
    Jet qbe = depletion(be,m.cje,m.vje,m.mje,m.fc);
    Jet qbc = depletion(bc,m.cjc,m.vjc,m.mjc,m.fc) + m.tr*reverse;
    if (m.tf) {
        Jet storage = forward;
        if (be.v > 0) {
            storage = storage*inverse_charge;
            if (m.xtf) {
                Jet modulation = m.xtf;
                if (m.vtf) {
                    Jet z = bc/(1.44*m.vtf);
                    double factor = std::exp(z.v);
                    modulation = modulation*compose(z,factor,factor);
                }
                if (m.itf) {
                    Jet u = forward/(forward+m.itf);
                    modulation = modulation*u*u;
                }
                storage = storage*(1+modulation);
            }
        }
        qbe = qbe + m.tf*storage;
    }

    auto entry = [&](PartialWriter& a, int i, int j, double v) {
        if (!std::isfinite(v)) invalid(d, "nonfinite differential");
        if (j >= 0) a.push_back({i,j,v});
    };
    auto flow = [&](int i, double current, double charge) {
        s.f[i] += current;
        if (currents) (*currents)[i] += std::abs(current);
        s.q[i] += charge;
    };
    bool stored = m.cje || m.cjc || m.tf || m.tr;
    auto terminal = [&](int row, Jet i, Jet q) {
        if (row < 0) return;
        flow(row,sign*area*i.v,sign*area*q.v);
        auto partials = [&](PartialWriter& a, Jet y) {
            entry(a,row,c,-area*y.bc);
            entry(a,row,b,area*(y.be+y.bc));
            entry(a,row,e,-area*y.be);
        };
        partials(s.df,i);
        if (stored) partials(s.dq,q);
    };
    terminal(c,transport-ibr,0-qbc);
    terminal(b,ibf+ibr,qbe+qbc);
    terminal(e,0-transport-ibf,0-qbe);

    if (m.iss || m.cjs) {
        int other = m.subs > 0 ? c : b;
        double polarity = sign*m.subs;
        Jet v{polarity*drop(sub,other),1,0};
        Jet i = junction(v,m.ns*m.vt,m.iss);
        Jet q = depletion(v,m.cjs,m.vjs,m.mjs,0);
        auto substrate = [&](int row, double mult) {
            if (row < 0) return;
            flow(row,polarity*mult*i.v,polarity*mult*q.v);
            if (m.iss) {
                entry(s.df,row,sub,mult*i.be);
                entry(s.df,row,other,-mult*i.be);
            }
            if (m.cjs) {
                entry(s.dq,row,sub,mult*q.be);
                entry(s.dq,row,other,-mult*q.be);
            }
        };
        substrate(sub,area);
        substrate(other,-area);
    }
}

double bipolar_damping(const Device& d, const Vec& x, const Vec& dx) {
    auto [c,b,e,sub] = d.pin;
    const auto& m = *d.model.bipolar;
    double sign = d.kind == Kind::NPN ? 1 : -1;
    double gain = 1;
    auto limit = [&](int p, int n, double polarity, double emission) {
        double v = polarity*(get(x,p)-get(x,n));
        double dv = polarity*(get(dx,p)-get(dx,n));
        double scale = emission*m.vt;
        double allowed = std::max(3.5*scale, 20*scale-v);
        if (dv > allowed) gain = std::min(gain, allowed/dv);
    };
    limit(b,e,sign,m.ise ? std::min(m.nf,m.ne) : m.nf);
    limit(b,c,sign,m.isc ? std::min(m.nr,m.nc) : m.nr);
    if (m.iss) limit(sub,m.subs > 0 ? c : b,sign*m.subs,m.ns);
    return gain;
}

} // namespace mirch
