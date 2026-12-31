#include "device_plan.hpp"
#include "bipolar.hpp"
#include "dc.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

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
Jet compose(Jet x, double value, double slope, double = 0) {
    return {value, x.be*slope, x.bc*slope};
}

// Second-order jet in (Vbe, Vbc) coordinates for exact AC bias-shift adjoints.
struct Jet2 {
    double v, be, bc, bebe, bebc, bcbc;
    Jet2(double v, double be = 0, double bc = 0,
         double bebe = 0, double bebc = 0, double bcbc = 0)
        : v(v), be(be), bc(bc), bebe(bebe), bebc(bebc), bcbc(bcbc) {}
};

Jet2 operator+(Jet2 a, Jet2 b) {
    return {a.v+b.v, a.be+b.be, a.bc+b.bc, a.bebe+b.bebe, a.bebc+b.bebc, a.bcbc+b.bcbc};
}
Jet2 operator-(Jet2 a, Jet2 b) {
    return {a.v-b.v, a.be-b.be, a.bc-b.bc, a.bebe-b.bebe, a.bebc-b.bebc, a.bcbc-b.bcbc};
}
Jet2 operator*(Jet2 a, Jet2 b) {
    return {a.v*b.v,
            a.be*b.v + a.v*b.be,
            a.bc*b.v + a.v*b.bc,
            a.bebe*b.v + 2*a.be*b.be + a.v*b.bebe,
            a.bebc*b.v + a.be*b.bc + a.bc*b.be + a.v*b.bebc,
            a.bcbc*b.v + 2*a.bc*b.bc + a.v*b.bcbc};
}
Jet2 operator/(Jet2 a, Jet2 b) {
    double q = a.v/b.v;
    double qbe = (a.be - q*b.be)/b.v;
    double qbc = (a.bc - q*b.bc)/b.v;
    return {q, qbe, qbc,
            (a.bebe - 2*qbe*b.be - q*b.bebe)/b.v,
            (a.bebc - qbe*b.bc - qbc*b.be - q*b.bebc)/b.v,
            (a.bcbc - 2*qbc*b.bc - q*b.bcbc)/b.v};
}
Jet2 compose(Jet2 x, double value, double d1, double d2) {
    return {value,
            x.be*d1,
            x.bc*d1,
            x.bebe*d1 + x.be*x.be*d2,
            x.bebc*d1 + x.be*x.bc*d2,
            x.bcbc*d1 + x.bc*x.bc*d2};
}

// The traditional cubic tail below -3 emission voltages matches both
// Shockley current and differential conductance at the join.
template<class J>
J junction(J voltage, double scale, double saturation) {
    if (!saturation) return J(0);
    double z = voltage.v/scale;
    if (z < -3) {
        double a = -3/z;
        double tail = saturation * std::exp(-3.) * a*a*a;
        double d1 = -3*tail/voltage.v;
        double d2 = 12*tail/(voltage.v*voltage.v);
        return compose(voltage, tail-saturation, d1, d2);
    }
    double i = z < 700 ? saturation*std::expm1(z)
                       : std::exp(std::log(saturation)+z)-saturation;
    double d1 = (i+saturation)/scale;
    return compose(voltage, i, d1, d1/scale);
}

// Integrate C(V) to the forward-bias knee, then integrate its tangent.
// Both the charge and its first derivative are continuous at the knee.
template<class J>
J depletion(J v, double cap, double potential, double grade, double knee) {
    if (!cap) return J(0);
    if (!grade) return J(cap)*v;
    double u = std::min(v.v/potential, knee);
    double a = std::log1p(-u);
    double q = -cap*potential*std::expm1((1-grade)*a)/(1-grade);
    double c = cap*std::exp(-grade*a);
    double excess = std::max(v.v-knee*potential, 0.);
    double dc = c*grade*excess/(potential*(1-knee));
    double d2 = c*grade/(potential*(1-u));
    return compose(v, q+excess*(c+0.5*dc), c+dc, d2);
}

[[noreturn]] void invalid(const Device& d, const char* reason) {
    throw Error("E_DEVICE", d.origin + " " + d.name + " " + reason +
                ". Check bipolar junction biases, area and model parameters.");
}

template<class J>
J transit_charge(const Device& d, J bc, J forward, J storage) {
    const auto& m = *d.model.bipolar;
    if (!m.xtf) return J(m.tf)*storage;
    J z = m.vtf ? bc/J(1.44*m.vtf) : J(0);
    if (std::abs(z.v) < 700) {
        J modulation = m.xtf;
        if (m.vtf) {
            double factor = std::exp(z.v);
            modulation = modulation*compose(z,factor,factor,factor);
        }
        if (m.itf) {
            J u = forward/(forward+J(m.itf));
            modulation = modulation*u*u;
        }
        J q = J(m.tf)*(storage*(J(1)+modulation));
        if (std::isfinite(q.v) && std::isfinite(q.be) && std::isfinite(q.bc)) return q;
    }

    // At extreme Vbc/VTF exp(z) alone may overflow or underflow. Factor
    // it out of the product rule, restoring the scale of each coefficient
    // independently. Normalize the ITF ratio before squaring it too.
    J base = J(m.tf)*storage;
    if (z.v == -std::numeric_limits<double>::infinity()) return base;
    double shift = z.v + std::log(m.tf) + std::log(m.xtf);
    J q = storage*compose(z,1,1,1);
    if (m.itf) {
        if (!forward.v) return base;
        J den = forward+J(m.itf);
        shift += 2*(std::log(forward.v)-std::log(den.v));
        J u = (forward/J(forward.v))/(den/J(den.v));
        q = q*u*u;
    }
    auto restore = [&](double a) {
        if (!a) return 0.;
        double magnitude = std::log(std::abs(a))+shift;
        if (!(magnitude <= std::log(std::numeric_limits<double>::max())))
            invalid(d, "TF diffusion charge or derivative out of range (check XTF, VTF and Vbc)");
        return std::copysign(std::exp(magnitude),a);
    };
    q.v = restore(q.v);
    q.be = restore(q.be);
    q.bc = restore(q.bc);
    if constexpr (requires { q.bebe; }) {
        q.bebe = restore(q.bebe);
        q.bebc = restore(q.bebc);
        q.bcbc = restore(q.bcbc);
    }
    return base + q;
}

// On a refined DC pass, retain both reverse junction currents until
// after subtraction. At an open emitter the transport and base flows
// can cancel to much less than a single bit of either junction.
using Wide = DCNodes::Wide;
Wide reverse_expm1(Wide z) {
    // expm1 on [-3,0]. Reduce to |r| <= 3/32, then use
    // expm1(2r) = expm1(r) * (2 + expm1(r)) five times.
    // The degree 19 truncation error is at most (3/32)^20 / 20!.
    Wide r = z/32, y = r;
    for (int k=19; k>=2; --k) y = r*(Wide(1)+y/k);
    for (int k=0; k<5; ++k) y = y*(Wide(2)+y);
    return y;
}

Wide reverse_junction(Wide voltage, double scale, double saturation) {
    if (!saturation) return Wide(0);
    if (double(voltage)/scale < -3) {
        static const Wide knee = Wide(1)+reverse_expm1(Wide(-3));
        Wide a = Wide(-3)*scale/voltage;
        return Wide(saturation)*(a*a*a*knee-1);
    }
    return reverse_expm1(voltage/scale)*saturation;
}

template<class J>
struct IntrinsicBipolar {
    J ic, ib, ie;
    J qc, qb, qe;
};

template<class J>
IntrinsicBipolar<J> eval_intrinsic(const Device& d, const Vec& x, const DCNodes* wide) {
    auto [c,b,e,sub] = d.pin;
    const auto& m = *d.model.bipolar;
    double sign = d.kind == Kind::NPN ? 1 : -1;
    auto drop = [&](int p, int n) { return wide ? wide->drop(p,n) : get(x,p)-get(x,n); };
    J be{sign*drop(b,e),1,0};
    J bc{sign*drop(b,c),0,1};
    J forward = junction(be,m.nf*m.vt,m.is);
    J reverse = junction(bc,m.nr*m.vt,m.is);
    J ibf = forward/J(m.bf) + junction(be,m.ne*m.vt,m.ise);
    J ibr = reverse/J(m.br) + junction(bc,m.nc*m.vt,m.isc);

    // Work per unit emitter area. Using the reciprocal base charge avoids
    // division by a large Early factor on a saturated trial iterate.
    J inverse_charge = 1;
    if (m.vaf) inverse_charge = inverse_charge - bc/J(m.vaf);
    if (m.var) inverse_charge = inverse_charge - be/J(m.var);
    if (!(inverse_charge.v > 0)) invalid(d, "nonpositive Early factor");
    if (m.ikf || m.ikr) {
        J injection = 1;
        if (m.ikf) injection = injection + J(4)*(forward/J(m.ikf));
        if (m.ikr) injection = injection + J(4)*(reverse/J(m.ikr));
        if (!(injection.v > 0)) invalid(d, "invalid high-injection charge");
        double power = m.nkf == .5 ? std::sqrt(injection.v) : std::pow(injection.v,m.nkf);
        double d1 = m.nkf*power/injection.v;
        double d2 = d1*(m.nkf-1)/injection.v;
        J high = compose(injection,power,d1,d2);
        inverse_charge = J(2)*inverse_charge/(J(1)+high);
    }
    J transport = (forward-reverse)*inverse_charge;
    J qbe = depletion(be,m.cje,m.vje,m.mje,m.fc);
    J qbc = depletion(bc,m.cjc,m.vjc,m.mjc,m.fc) + J(m.tr)*reverse;
    // SPICE applies the base-charge correction and transit modulation
    // only for positive Vbe. At zero the Jacobian is the left derivative.
    if (m.tf)
        qbe = qbe + (be.v > 0 ? transit_charge(d,bc,forward,forward*inverse_charge)
                              : J(m.tf)*forward);
    J ic = transport-ibr, ib = ibf+ibr, ie = J(0)-transport-ibf;
    if (wide && be.v <= 0 && bc.v <= 0) {
        Wide vbe = wide->wide_drop(b,e)*sign, vbc = wide->wide_drop(b,c)*sign;
        Wide f = reverse_junction(vbe,m.nf*m.vt,m.is);
        Wide r = reverse_junction(vbc,m.nr*m.vt,m.is);
        Wide bf = f/m.bf + reverse_junction(vbe,m.ne*m.vt,m.ise);
        Wide br = r/m.br + reverse_junction(vbc,m.nc*m.vt,m.isc);
        Wide t = (f-r)*inverse_charge.v;
        ic.v = double(t-br);
        ib.v = double(bf+br);
        ie.v = double(-t-bf);
    }
    return {ic, ib, ie, J(0)-qbc, qbe+qbc, J(0)-qbe};
}

} // namespace

std::pair<double,double> bipolar_currents(const Device& d, const Vec& x, const DCNodes* wide) {
    auto result = eval_intrinsic<Jet>(d,x,wide);
    double area = d.kind == Kind::NPN ? d.value : -d.value;
    return {area * result.ic.v, area * result.ib.v};
}

void stamp_bipolar(const Device& d, const Vec& x, DeviceOutput& s, Vec* currents, const DCNodes* wide) {
    auto [c,b,e,sub] = d.pin;
    const auto& m = *d.model.bipolar;
    double sign = d.kind == Kind::NPN ? 1 : -1;
    double area = d.value;
    auto drop = [&](int p, int n) { return wide ? wide->drop(p,n) : get(x,p)-get(x,n); };
    auto res = eval_intrinsic<Jet>(d,x,wide);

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
        entry(s.df,row,c,-area*i.bc);
        entry(s.df,row,b,area*(i.be+i.bc));
        entry(s.df,row,e,-area*i.be);
    };
    terminal(c,res.ic,res.qc);
    terminal(b,res.ib,res.qb);
    terminal(e,res.ie,res.qe);

    // Keep the two junction charges in difference coordinates. Rounding
    // the three terminal rows separately can leave a tiny common-mode
    // capacitance of either sign and turn an infinite pole into a growing
    // finite one. The transit-time cross term is dQe/dVbc.
    if (stored) {
        auto junction_charge = [&](int row, int other, double slope) {
            double a = area*slope;
            if (row >= 0) {
                entry(s.dq,row,b,a);
                entry(s.dq,row,other,-a);
            }
            if (b >= 0) {
                entry(s.dq,b,b,-a);
                entry(s.dq,b,other,a);
            }
        };
        junction_charge(c,c,res.qc.bc);
        junction_charge(e,e,res.qe.be);
        junction_charge(e,c,res.qe.bc);
    }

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

void bipolar_ac_hessian(const Device& d, const Vec& x_dc, const Vec& lam_ac,
                        const Vec& x_ac, double omega, Vec& dc_rhs,
                        const DCNodes* wide, const Vec* lam_tail, const Vec* x_tail) {
    auto [c,b,e,sub] = d.pin;
    const auto& m = *d.model.bipolar;
    double sign = d.kind == Kind::NPN ? 1 : -1;
    double area = d.value;
    auto drop_dc = [&](int p, int n) { return wide ? wide->drop(p,n) : get(x_dc,p)-get(x_dc,n); };
    auto res = eval_intrinsic<Jet2>(d,x_dc,wide);
    auto diff = [](const Vec& v, const Vec* t, int p, int n, int part) {
        long double hi = (p < 0 ? 0.0L : v[2*p+part]) - (n < 0 ? 0.0L : v[2*n+part]);
        if (t && !t->empty())
            hi += (p < 0 ? 0.0L : (*t)[2*p+part]) - (n < 0 ? 0.0L : (*t)[2*n+part]);
        return static_cast<double>(hi);
    };
    double dbe_r = diff(x_ac,x_tail,b,e,0);
    double dbe_i = diff(x_ac,x_tail,b,e,1);
    double dbc_r = diff(x_ac,x_tail,b,c,0);
    double dbc_i = diff(x_ac,x_tail,b,c,1);
    bool stored = m.cje || m.cjc || m.tf || m.tr;

    auto accum = [&](const Jet2& y, double w, double dbe, double dbc) {
        if (!w) return;
        double g_be = sign * area * (y.bebe*dbe + y.bebc*dbc);
        double g_bc = sign * area * (y.bebc*dbe + y.bcbc*dbc);
        if (!std::isfinite(g_be) || !std::isfinite(g_bc))
            invalid(d, "nonfinite second differential");
        if (b >= 0) dc_rhs[b] -= w * (g_be + g_bc);
        if (e >= 0) dc_rhs[e] += w * g_be;
        if (c >= 0) dc_rhs[c] += w * g_bc;
    };
    // Current and charge conservation (ic + ib + ie = 0, qc + qb + qe = 0)
    // lets us reference lam_c and lam_b to lam_e with compensated differences.
    auto terminal_diff = [&](int row, const Jet2& i, const Jet2& q) {
        double lr = diff(lam_ac,lam_tail,row,e,0);
        double li = diff(lam_ac,lam_tail,row,e,1);
        accum(i, lr, dbe_r, dbc_r);
        accum(i, li, dbe_i, dbc_i);
        if (stored) {
            accum(q,  omega*li, dbe_r, dbc_r);
            accum(q, -omega*lr, dbe_i, dbc_i);
        }
    };
    terminal_diff(c,res.ic,res.qc);
    terminal_diff(b,res.ib,res.qb);

    if (m.iss || m.cjs) {
        int other = m.subs > 0 ? c : b;
        double polarity = sign*m.subs;
        Jet2 v{polarity*drop_dc(sub,other),1,0};
        Jet2 i = junction(v,m.ns*m.vt,m.iss);
        Jet2 q = depletion(v,m.cjs,m.vjs,m.mjs,0);
        double dl_r = diff(lam_ac,lam_tail,sub,other,0);
        double dl_i = diff(lam_ac,lam_tail,sub,other,1);
        double dx_r = diff(x_ac,x_tail,sub,other,0);
        double dx_i = diff(x_ac,x_tail,sub,other,1);
        double fg = dl_r*dx_r + dl_i*dx_i;
        double fc = omega*(dl_i*dx_r - dl_r*dx_i);
        double delta = polarity * area * ((m.iss ? i.bebe*fg : 0.) + (m.cjs ? q.bebe*fc : 0.));
        if (!std::isfinite(delta)) invalid(d, "nonfinite substrate second differential");
        if (sub >= 0) dc_rhs[sub] -= delta;
        if (other >= 0) dc_rhs[other] += delta;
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
