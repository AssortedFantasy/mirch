#include "junction_diode.hpp"
#include "vswitch.hpp"
#include "diode.hpp"
#include "physics_models.hpp"
#include "circuit.hpp"
#include "coil.hpp"

#include <algorithm>
#include <cmath>
#include <mutex>
#include <unordered_map>

namespace mirch {

void bind_physics_card(Device& d) {
    d.physics = std::make_shared<PhysicsDeviceData>(*d.model.physics_model);
    if (d.kind == Kind::D) {
        d.kind = Kind::Physics;
        return;
    }
    d.physics->params[17] = d.w;
    d.physics->params[18] = d.l;
    d.physics->params[19] = d.mult;
    d.physics->exposed_params = {{"w", 17}, {"l", 18}, {"vto", 1}, {"kp", 2}, {"cox", 3}};
}


namespace {

constexpr double kBoltzmannOverQ = 1.380649e-23 / 1.602176634e-19;

// Level-one JFET. Normalize both junctions to the n-channel convention.
// Both polarities use the signed threshold of the normalized channel.
PhysicsModel make_jfet() {
    PhysicsModel m;
    m.id = "jfet";
    m.ports = {{"d",false,false,0}, {"g",false,false,0}, {"s",false,false,0}};
    m.params = {
        {"sign", Stage::Instance, 1, false, false, false},
        {"vto", Stage::Model, -2},
        {"beta", Stage::Model, 1e-4, true},
        {"lambda", Stage::Model, 0, false, true},
        {"is", Stage::Model, 1e-14, true},
        {"n", Stage::Model, 1, true},
        {"tnom", Stage::Model, 27, false, false, false},
        {"tcv", Stage::Model, 0},
        {"bex", Stage::Model, 0},
        {"eg", Stage::Model, 1.11, false, true},
        {"xti", Stage::Model, 0},
        {"cgs", Stage::Model, 0, false, true},
        {"cgd", Stage::Model, 0, false, true},
        {"pb", Stage::Model, 1, true},
        {"fc", Stage::Model, .5, false, true},
        {"area", Stage::Instance, 1, true},
    };
    m.finalize();
    m.build = [](PhysicsBuilder& b) {
        Expr sign = b.param("sign"), area = b.param("area");
        Expr vds = sign * (b.var(0) - b.var(2));
        Expr vgs = sign * (b.var(1) - b.var(2));
        Expr vgd = sign * (b.var(1) - b.var(0));
        Expr nominal = b.param("tnom") + 273.15, temp = b.temp_k();
        Expr ratio = temp / nominal;
        Expr threshold = b.param("vto") - b.param("tcv") * (temp - nominal);
        Expr beta = area * b.param("beta") * ir_pow(ratio, b.param("bex"));
        Expr reverse = vds < 0.;
        Expr vd = ir_select(reverse, -vds, vds);
        Expr over = ir_max(ir_select(reverse, vgd, vgs) - threshold, 0.);
        Expr width = ir_min(vd, over);
        Expr amps = beta * width * (2.*over-width) * (1. + b.param("lambda")*vd);
        b.add_branch_F(0,2,sign * ir_select(reverse, -amps, amps));

        Expr thermal = b.param("n") * b.vt();
        Expr sat = area * b.param("is") * ir_exp((ratio-1.)*b.param("eg")/thermal)
                   * ir_pow(ratio, b.param("xti"));
        auto junction = [&](int terminal, Expr voltage, Expr cap) {
            // The SPICE reverse-bias cubic joins exp(z) at -3 with
            // matching slope. Guard the unused denominator at zero.
            Expr z = voltage/thermal;
            Expr tail = (3./std::exp(1.)) / ir_min(z,-3.);
            Expr flow = ir_select(z < -3., -sat*(1.+tail*tail*tail), sat*ir_expm1(z));
            b.add_branch_F(1,terminal,sign*flow);

            // Square-root depletion capacitance continued linearly past
            // FC*PB. Integrate C(V) so transient and AC share one Q.
            Expr pb = b.param("pb"), fc = b.param("fc");
            Expr v = ir_min(voltage,fc*pb);
            Expr q = 2.*v/(1.+ir_sqrt(1.-v/pb));
            Expr delta = voltage-v;
            q = q + delta/ir_sqrt(1.-fc) * (1.+.25*delta/(pb*(1.-fc)));
            b.add_branch_Q(1,terminal,sign*area*cap*q);
        };
        junction(0, vgd, b.param("cgd"));
        junction(2, vgs, b.param("cgs"));
    };
    m.damping = [](const std::vector<double>& p, std::vector<DampingHint>& hints) {
        for (int j : {0,2})
            hints.push_back({DampingHint::Kind::Junction, p[0]>0 ? 1 : j,
                             p[0]>0 ? j : 1, .1*p[5], .45*p[5]});
    };
    return m;
}

PhysicsModel make_ekv_mos() {
    PhysicsModel m;
    m.id = "ekv_mos";
    m.ports = {
        {"d", false, false, 0.0},
        {"g", false, false, 0.0},
        {"s", false, false, 0.0},
        {"b", false, false, 0.0}
    };
    m.params = {
        {"sign",   Stage::Instance,  1.0,    false, false, false}, // +1 NMOS, -1 PMOS
        {"vto",    Stage::Model,     0.4,    false, false, true},  // signed threshold at Tnom
        {"kp",     Stage::Model,     200e-6, true,  false, true},  // mu0 * Cox [A/V^2]
        {"cox",    Stage::Model,     1e-2,   false, true,  true},  // Cox [F/m^2]
        {"phi",    Stage::Model,     0.7,    true,  false, true},  // 2*phi_F [V]
        {"gamma",  Stage::Model,     0.4,    false, true,  true},  // body factor [V^0.5]
        {"lambda", Stage::Model,     0.05,   false, true,  true},  // CLM [1/V]
        {"theta",  Stage::Model,     0.1,    false, true,  true},  // vertical field mob deg [1/V]
        {"ucrit",  Stage::Model,     2e6,    false, true,  true},  // critical lateral field [V/m]
        {"cgso",   Stage::Model,     0.0,    false, true,  true},  // overlap cap per width [F/m]
        {"cgdo",   Stage::Model,     0.0,    false, true,  true},  // overlap cap per width [F/m]
        {"cgbo",   Stage::Model,     0.0,    false, true,  true},  // overlap cap per length [F/m]
        {"cgs",    Stage::Model,     0.0,    false, true,  true},  // lumped overlap [F]
        {"cgd",    Stage::Model,     0.0,    false, true,  true},  // lumped overlap [F]
        {"tnom",   Stage::Model,     27.0,   false, false, false}, // nominal temp [C]
        {"tcv",    Stage::Model,     1.5e-3, false, false, true},  // Vth tempco [V/K]
        {"bex",    Stage::Model,    -1.5,    false, false, true},  // mobility temp exponent
        {"w",      Stage::Instance,  1e-6,   true,  false, true},
        {"l",      Stage::Instance,  0.18e-6,true,  false, true},
        {"m",      Stage::Instance,  1.0,    true,  false, true}
    };
    m.finalize();

    m.build = [](PhysicsBuilder& b) {
        Expr vd_pin = b.var(0), vg_pin = b.var(1), vs_pin = b.var(2), vb_pin = b.var(3);
        Expr sign   = b.param("sign");
        Expr vto    = b.param("vto");
        Expr kp     = b.param("kp");
        Expr cox    = b.param("cox");
        Expr phi    = b.param("phi");
        Expr gamma  = b.param("gamma");
        Expr lambda = b.param("lambda");
        Expr theta  = b.param("theta");
        Expr ucrit  = b.param("ucrit");
        Expr cgso   = b.param("cgso");
        Expr cgdo   = b.param("cgdo");
        Expr cgbo   = b.param("cgbo");
        Expr cgs    = b.param("cgs");
        Expr cgd    = b.param("cgd");
        Expr tnom   = b.param("tnom");
        Expr tcv    = b.param("tcv");
        Expr bex    = b.param("bex");
        Expr w      = b.param("w");
        Expr l      = b.param("l");
        Expr mult   = b.param("m");

        // Stage 3: Temperature-adjusted threshold and mobility.
        Expr tk = b.temp_k();
        Expr tnom_k = tnom + 273.15;
        Expr ut = b.vt();
        Expr vto_t = sign * vto - tcv * (tk - tnom_k);
        Expr kp_t = kp * ir_pow(tk / tnom_k, bex);
        Expr beta = kp_t * (w / l) * mult;

        // Intrinsically symmetric bulk-referenced potentials (C-infinity across Vds=0 reversal).
        Expr vg = sign * (vg_pin - vb_pin);
        Expr vs = sign * (vs_pin - vb_pin);
        Expr vd = sign * (vd_pin - vb_pin);

        // Smooth pinch-off voltage Vp and slope factor n (body effect vanishes cleanly when gamma==0).
        Expr root_phi = ir_sqrt(phi);
        Expr sg = 2.0 * ut;
        Expr eps_g = 0.01 * phi;
        Expr vg_prime = vg - vto_t + phi + gamma * root_phi;
        Expr vg_eff = ir_softplus((vg_prime - eps_g) / sg) * sg + eps_g;
        Expr half_g = 0.5 * gamma;
        Expr rad = ir_sqrt(vg_eff + half_g * half_g);
        Expr vp_body = vg_eff - phi - gamma * (rad - half_g);
        Expr vp = ir_select(gamma > 0.0, vp_body, vg - vto_t);
        Expr vp_pos = ir_softplus(vp / sg) * sg;
        Expr n_slope = 1.0 + gamma / (2.0 * ir_sqrt(vp_pos + phi));

        // Smooth normalized forward/reverse inversion charges (weak -> strong inversion).
        Expr uf = (vp - vs) / ut;
        Expr ur = (vp - vd) / ut;
        Expr qf = ir_softplus(0.5 * uf);
        Expr qr = ir_softplus(0.5 * ur);

        // qf² - qr² must vanish exactly at reversal. Nearby the two
        // rounded charges can be equal even for distinct voltages. Use
        // sp(b+d)-sp(b) = log1p(sigmoid(b)*expm1(d)), with d from the
        // physical terminals. Bound the inactive exponential too.
        Expr vds = sign * (vd_pin - vs_pin);
        Expr du = vds / (2.0 * ut);
        Expr near_diff = ir_log1p(ir_sigmoid(0.5 * ur) * ir_expm1(ir_clamp(du, -1.0, 1.0)));
        Expr diff = ir_select(ir_abs(du) < 1.0, near_diff, qf - qr);
        Expr drive = diff * (qf + qr);

        // Symmetric mobility degradation, velocity saturation, and channel-length modulation.
        Expr delta = 0.01 * ut;
        Expr vds_eff = ir_sqrt(vds * vds + delta * delta) - delta;
        // The field across the inversion layer saturates at pinch-off.
        // Using all of Vds here creates a falling Id(Vds) in saturation
        // and spurious Newton roots even for a single loaded inverter.
        // Scale with the square root of the normalized current to
        // preserve monotonicity as the reverse component vanishes.
        // Smooth the origin symmetrically over one thermal voltage.
        Expr drop = 2.0 * ut * (ir_sqrt(ir_sqrt(drive * drive + 0.0625)) - 0.5);
        Expr critical = ir_select(ucrit > 0.0, ucrit * l, 1.0);
        Expr vel_term = ir_select(ucrit > 0.0, drop / critical, 0.0);
        Expr d_mob = 1.0 + theta * ut * (qf + qr) + vel_term;
        Expr m_clm = 1.0 + lambda * vds_eff;

        Expr ispec = 2.0 * n_slope * beta * ut * ut;
        Expr ids = (ispec * drive * m_clm) / d_mob;
        b.add_branch_F(0, 2, sign * ids);

        // Ward-Dutton 40/60 charge-conserving terminal charges: Qg + Qd + Qs + Qb == 0 identically.
        Expr cox_tot = cox * w * l * mult;
        Expr s = qf + qr;
        Expr s_safe = ir_max(s, 1e-120);
        Expr s2 = s_safe * s_safe;
        Expr q_scale = -cox_tot * (2.0 * n_slope * ut);
        Expr qf2 = qf * qf, qr2 = qr * qr;
        Expr qd_num = 3.0 * qr2 * qr + 6.0 * qr2 * qf + 4.0 * qr * qf2 + 2.0 * qf2 * qf;
        Expr qs_num = 3.0 * qf2 * qf + 6.0 * qf2 * qr + 4.0 * qf * qr2 + 2.0 * qr2 * qr;
        Expr active_q = s > 1e-120;
        Expr qd = ir_select(active_q, q_scale * ((2.0 / 15.0) * qd_num / s2), 0.0);
        Expr qs = ir_select(active_q, q_scale * ((2.0 / 15.0) * qs_num / s2), 0.0);
        Expr qi = qd + qs;
        Expr qb = -cox_tot * gamma * (rad - half_g - root_phi)
                  - ((n_slope - 1.0) / n_slope) * qi;
        Expr qg = -(qd + qs + qb);

        b.add_Q(0, sign * qd);
        b.add_Q(1, sign * qg);
        b.add_Q(2, sign * qs);
        b.add_Q(3, sign * qb);

        // Physical overlap capacitances (attached to physical terminals through reversal).
        b.add_branch_Q(1, 2, (cgso * w * mult + cgs * mult) * (vg_pin - vs_pin));
        b.add_branch_Q(1, 0, (cgdo * w * mult + cgd * mult) * (vg_pin - vd_pin));
        b.add_branch_Q(1, 3, (cgbo * l * mult) * (vg_pin - vb_pin));
    };

    return m;
}

PhysicsModel make_voltage_cap() {
    PhysicsModel m;
    m.id = "voltage_cap";
    m.ports = {{"p", false, false, 0.0}, {"n", false, false, 0.0}};
    m.params = {
        {"c0", Stage::Instance, 1e-12, true},
        {"vc1", Stage::Instance, 0.0},
        {"vc2", Stage::Instance, 0.0, false, true}
    };
    m.finalize();
    m.build = [](PhysicsBuilder& b) {
        // Differential C(V) = C0 (1 + vc1 V + vc2 V²). Integrate once
        // for the conserved charge. AC and Newton differentiate this law.
        Expr v = b.var(0) - b.var(1);
        Expr q = b.param("c0") * v * (1 + v * (0.5 * b.param("vc1") + v * b.param("vc2") / 3.0));
        b.add_branch_Q(0, 1, q);
    };
    return m;
}

PhysicsModel make_moving_cap() {
    PhysicsModel m;
    m.id = "moving_cap";
    m.ports = {
        {"p", false, false, 0.0},
        {"n", false, false, 0.0}
    };
    m.params = {
        {"c0", Stage::Instance, 1e-12, true,  false, true},
        {"c1", Stage::Instance, 2e-12, true,  false, true},
        {"t0", Stage::Instance, 0.0,   false, true,  false},
        {"t1", Stage::Instance, 1e-6,  true,  false, false}
    };
    m.finalize();

    m.build = [](PhysicsBuilder& b) {
        Expr vp = b.var(0), vn = b.var(1);
        Expr c0 = b.param("c0"), c1 = b.param("c1");
        Expr t0 = b.param("t0"), t1 = b.param("t1");
        // Compare physical times directly. Rounding the normalized time
        // can move its apparent endpoint by a representable time tick.
        Expr time = b.time();
        Expr u = (time - t0) / (t1 - t0);
        Expr ct = ir_select(time < t0, c0,
                            ir_select(time < t1, c0 + (c1 - c0) * u, c1));
        b.add_branch_Q(0, 1, ct * (vp - vn));
    };

    m.breakpoints = [](const std::vector<double>& p, std::vector<double>& out) {
        out.push_back(p[2]); // t0
        out.push_back(p[3]); // t1
    };

    return m;
}

PhysicsModel make_sat_inductor() {
    PhysicsModel m;
    m.id = "sat_inductor";
    m.ports = {
        {"p",      false, false, 0.0},
        {"n",      false, false, 0.0},
        {"branch", false, true,  0.0}
    };
    m.params = {
        {"l0",   Stage::Instance, 1e-6, true,  false, true},
        {"isat", Stage::Instance, 1e-2, true,  false, true},
        {"rser", Stage::Instance, 0.0,  false, true,  true},
        {"lsat", Stage::Instance, 0.0,  false, true,  true}
    };
    m.finalize();

    m.build = [](PhysicsBuilder& b) {
        Expr vp = b.var(0), vn = b.var(1), i = b.var(2);
        Expr l0 = b.param("l0"), isat = b.param("isat"), rser = b.param("rser");
        b.add_branch_F(0, 1, i);
        // v_p - v_n - R_ser*i - dPhi(i)/dt = 0  ==>  F = v_p - v_n - R_ser*i, Q = -Phi(i)
        b.add_F(2, (vp - vn) - rser * i);
        // L0 is the zero-current slope. The unsaturating part is a
        // physical inductance in series with the saturating core.
        Expr lsat = b.param("lsat");
        // At low bias isolate the small correction to L0*i. Otherwise
        // the AC derivative with respect to lsat loses 1-sech²(z).
        using namespace coil_series;
        Expr z = i / isat, small = ir_abs(z) < limit;
        Expr u = ir_select(small, z, 0.);
        Expr t = u*u;
        Expr loss = t*(c3 + t*(c5 + t*(c7 + t*c9)));
        Expr low = -l0*i + (l0-lsat)*(i*loss);
        Expr high = -lsat*i - ((l0-lsat)*isat)*ir_tanh(z);
        b.add_Q(2, ir_select(small,low,high));
    };

    return m;
}

std::vector<PhysicsPort> thermal_ports() {
    return {
        {"p",  false, false, 0.0},
        {"n",  false, false, 0.0},
        {"dt", true,  false, 0.0}, // body rise above ambient [K]
        {"sink", false, false, 0.0} // case rise, or zero for ambient
    };
}

// Heat flows from the body to its parent. The two electrical pins
// retain their ordinary signs and exchange no charge with that parent.
void self_heat(PhysicsBuilder& b, Expr current) {
    Expr dt = b.var(2), v = b.var(0)-b.var(1);
    b.add_branch_F(0, 1, current);
    b.add_branch_F(2, 3, (dt-b.var(3))/b.param("rth"));
    b.add_F(2, -v*current);
    b.add_Q(2, b.param("cth")*dt);
}

PhysicsModel make_thermal_resistor() {
    PhysicsModel m;
    m.id = "thermal_resistor";
    m.ports = thermal_ports();
    m.params = {
        {"r",    Stage::Instance, 1.0, true,  false, true},
        {"rth",  Stage::Instance, 1.0, true,  false, true},
        {"cth",  Stage::Instance, 0.0, false, true,  true},
        {"beta", Stage::Model,    0.0, false, true,  true},
        {"tnom", Stage::Model,   27.0, false, false, false}
    };
    m.finalize();
    m.build = [](PhysicsBuilder& b) {
        // NTC beta law for conductance. Retain the small temperature
        // difference explicitly when the nominal point is near ambient.
        Expr t = b.temp_k() + b.var(2), ref = b.param("tnom") + 273.15;
        Expr delta = (b.temp_k()-ref) + b.var(2);
        Expr gain = ir_exp((b.param("beta")/ref)*(delta/t));
        self_heat(b, (b.var(0)-b.var(1)) * (gain/b.param("r")));
    };
    m.damping = [](const std::vector<double>& p, std::vector<DampingHint>& hints) {
        if (p[3] > 0)
            hints.push_back({DampingHint::Kind::DeltaCap, 2, -1, 15.0, 0.0});
    };
    return m;
}

PhysicsModel make_thermal_diode() {
    PhysicsModel m;
    m.id = "thermal_diode";
    m.ports = thermal_ports();
    m.params = {
        {"is",   Stage::Model, 1e-14, true,  false, true},
        {"n",    Stage::Model, 1.0,   true,  false, true},
        {"eg",   Stage::Model, 1.11,  false, true,  true},
        {"xti",  Stage::Model, 3.0,   false, false, true},
        {"rth",  Stage::Model, 200.0, true,  false, true},
        {"cth",  Stage::Model, 0.0,   false, true,  true},
        {"cj0",  Stage::Model, 0.0,   false, true,  true},
        {"tnom", Stage::Model, 27.0,  false, false, false}
    };
    m.finalize();

    m.build = [](PhysicsBuilder& b) {
        Expr vp = b.var(0), vn = b.var(1), dt = b.var(2);
        Expr is   = b.param("is");
        Expr n    = b.param("n");
        Expr eg   = b.param("eg");
        Expr xti  = b.param("xti");
        Expr cj0  = b.param("cj0");
        Expr tnom = b.param("tnom");

        Expr v = vp - vn;
        Expr t_amb = b.temp_k();
        Expr t_nom = tnom + 273.15;
        Expr tj = t_amb + dt;
        Expr vt_j = tj * kBoltzmannOverQ;
        Expr vt_nom = t_nom * kBoltzmannOverQ;
        Expr ratio = tj / t_nom;
        Expr log_prefactor = ir_log(is) + (xti / n) * ir_log(ratio);
        Expr is_t = ir_exp(log_prefactor + (eg / n) * (1.0 / vt_nom - 1.0 / vt_j));
        Expr z = v / (n * vt_j);
        // At low T, Is(T) alone can underflow well before exp(z) overflows.
        // Combine the forward exponents before taking exp. Near zero bias
        // keep expm1 to avoid cancellation between nearly equal currents.
        Expr forward = ir_exp(log_prefactor + eg / (n * vt_nom) + (v - eg) / (n * vt_j));
        Expr i_d = ir_select(z < 1.0, is_t * ir_expm1(ir_min(z, 1.0)), forward - is_t);

        self_heat(b, i_d);
        b.add_branch_Q(0, 1, cj0 * v);
    };

    m.damping = [](const std::vector<double>& p, std::vector<DampingHint>& hints) {
        double n_id = p[1];
        hints.push_back({DampingHint::Kind::Junction, 0, 1, 0.1 * n_id, 0.55 * n_id});
        hints.push_back({DampingHint::Kind::DeltaCap, 2, -1, 15.0, 0.0});
    };

    return m;
}

PhysicsModel make_thermal_case() {
    PhysicsModel m;
    m.id = "thermal_case";
    m.ports = {{"dt", true}, {"sink"}};
    m.params = {
        {"rth", Stage::Instance, 1.0, true, false, true},
        {"cth", Stage::Instance, 0.0, false, true, true}
    };
    m.finalize();
    m.build = [](PhysicsBuilder& b) {
        b.add_branch_F(0, 1, (b.var(0) - b.var(1)) / b.param("rth"));
        b.add_Q(0, b.var(0) * b.param("cth"));
    };
    return m;
}

PhysicsModel make_level1_mos() {
    PhysicsModel m;
    m.id = "level1_mos";
    m.ports = {
        {"d", false, false, 0.0},
        {"g", false, false, 0.0},
        {"s", false, false, 0.0},
        {"b", false, false, 0.0}
    };
    m.params = {
        {"sign",   Stage::Instance, 1.0,  false, false, false},
        {"vto",    Stage::Model,    0.0,  false, false, true},
        {"kp",     Stage::Model,    2e-5, true,  false, true},
        {"lambda", Stage::Model,    0.0,  false, true,  true},
        {"gamma",  Stage::Model,    0.0,  false, true,  true},
        {"phi",    Stage::Model,    0.6,  true,  false, true},
        {"cgs",    Stage::Model,    0.0,  false, true,  true},
        {"cgd",    Stage::Model,    0.0,  false, true,  true},
        {"w",      Stage::Instance, 1e-6, true,  false, true},
        {"l",      Stage::Instance, 1e-6, true,  false, true}
    };
    m.finalize();

    m.build = [](PhysicsBuilder& b) {
        Expr vd_pin = b.var(0), vg_pin = b.var(1), vs_pin = b.var(2), vb_pin = b.var(3);
        Expr sign   = b.param("sign");
        Expr vto    = b.param("vto");
        Expr kp     = b.param("kp");
        Expr lambda = b.param("lambda");
        Expr gamma  = b.param("gamma");
        Expr phi    = b.param("phi");
        Expr cgs    = b.param("cgs");
        Expr cgd    = b.param("cgd");
        Expr w      = b.param("w");
        Expr l      = b.param("l");

        // Overlap capacitors stay on physical pins through reversal.
        b.add_branch_Q(1, 2, cgs * (vg_pin - vs_pin));
        b.add_branch_Q(1, 0, cgd * (vg_pin - vd_pin));

        Expr v = sign * (vd_pin - vs_pin);
        Expr rev = v < 0.0;
        Expr vd = ir_select(rev, -v, v);
        Expr vs = ir_select(rev, vd_pin, vs_pin);
        Expr vsb = sign * (vs - vb_pin);
        Expr root = ir_sqrt(phi);
        Expr pos_body = vsb / (root + ir_sqrt(ir_max(phi + vsb, 1e-30)));
        Expr neg_body = ir_select(vsb > -2.0 * phi, vsb / (2.0 * root), -root);
        Expr body_shift = gamma * ir_select(vsb >= 0.0, pos_body, neg_body);
        Expr over = sign * (vg_pin - vs - vto) - body_shift;
        Expr over_pos = ir_max(over, 0.0);
        Expr beta = kp * (w / l);
        Expr channel = ir_min(vd, over_pos);
        Expr unmod = beta * channel * (over_pos - 0.5 * channel);
        Expr i_mag = unmod * (1.0 + lambda * vd);
        Expr i_ds = ir_select(rev, -sign * i_mag, sign * i_mag);
        b.add_branch_F(0, 2, i_ds);
    };

    return m;
}

PhysicsModel make_shockley_diode() {
    PhysicsModel m;
    m.id = "shockley_diode";
    m.ports = {
        {"p", false, false, 0.0},
        {"n", false, false, 0.0}
    };
    m.params = {
        {"is",   Stage::Model, 1e-14, true,  false, true},
        {"n",    Stage::Model, 1.0,  true,  false, true},
        {"eg",   Stage::Model, 1.11, false, true,  true},
        {"xti",  Stage::Model, 3.0,  false, false, true},
        {"tnom", Stage::Model, 27.0, false, false, true}
    };
    m.finalize();

    m.build = [](PhysicsBuilder& b) {
        Expr v = b.var(0) - b.var(1);
        auto [is, scale] = diode_data(b.param("is"), b.param("n"), b.param("eg"),
                                      b.param("xti"), b.param("tnom"), b.temp_k());
        Expr z = v / scale;
        Expr i = ir_select(z < 700.0,
                           is * ir_expm1(ir_min(z, 700.0)),
                           ir_exp(ir_max(z, 0.0) + ir_log(is)) - is);
        b.add_branch_F(0, 1, i);
    };

    m.damping = [](const std::vector<double>& p, std::vector<DampingHint>& hints) {
        double n_id = p[1];
        hints.push_back({DampingHint::Kind::Junction, 0, 1, 0.1 * n_id, 0.6 * n_id});
    };

    return m;
}

} // namespace

// Temperature-dependent junction potentials and capacitances for the
// abrupt junction. Always start from the original model card. Rebuilding
// the compiled plan after a topology edit must not compound the correction.
void bind_jfet_temperature(Device& d, double t) {
    const auto& m = jfet_model();
    const auto& card = d.model.physics_model->params;
    auto nominal = [&](const char* name) { return card.at(m.find_param(name)); };
    auto& values = d.physics->params;
    auto require_positive = [&](double x, const char* name) {
        if (!(x > 0.) || !std::isfinite(x))
            throw Error("E_RANGE", d.origin + " " + d.name + " invalid JFET " + name +
                        " at the specified temperature");
        return x;
    };
    const double tn = nominal("tnom") + 273.15;
    const double ratio = t / tn, area = values.at(m.find_param("area"));
    require_positive(area * nominal("beta") * std::pow(ratio, nominal("bex")), "beta");
    const double thermal = nominal("n") * kBoltzmannOverQ * t;
    require_positive(area * nominal("is") * std::exp((ratio-1.)*nominal("eg")/thermal)
                     * std::pow(ratio, nominal("xti")), "is");

    constexpr double ref = 300.15;
    auto offset = [](double k) {
        double gap = 1.16 - 7.02e-4*k*k/(k+1108.);
        return gap - (k/ref)*1.1150877 - 3.*kBoltzmannOverQ*k*std::log(k/ref);
    };
    const double pn = nominal("pb");
    double pb = pn, scale = 1.;
    if (t != tn && (nominal("cgs") || nominal("cgd"))) {
        double p0 = require_positive((pn-offset(tn))*ref/tn, "reference potential");
        pb = require_positive(p0*t/ref + offset(t), "pb");
        auto factor = [&](double k, double p) {
            return require_positive(1. + .5*(4e-4*(k-ref) - (p-p0)/p0), "capacitance scale");
        };
        scale = factor(t,pb) / factor(tn,pn);
    }
    values.at(m.find_param("pb")) = pb;
    for (auto name : {"cgs", "cgd"}) {
        double cap = nominal(name)*scale;
        if (nominal(name)) require_positive(area * cap, name);
        values.at(m.find_param(name)) = cap;
    }
}

const PhysicsModel& jfet_model() {
    static const PhysicsModel model = make_jfet();
    return model;
}

const PhysicsModel& ekv_mos_model() {
    static const PhysicsModel model = make_ekv_mos();
    return model;
}

bool positive_capacitance(double vc1, double vc2) {
    // The quadratic minimum must stay above zero at every bias.
    return (vc1 == 0 && vc2 == 0) || (vc2 > 0 && std::abs(vc1) < 2*std::sqrt(vc2));
}

const PhysicsModel& voltage_cap_model() {
    static const PhysicsModel model = make_voltage_cap();
    return model;
}

const PhysicsModel& moving_cap_model() {
    static const PhysicsModel model = make_moving_cap();
    return model;
}

const PhysicsModel& sat_inductor_model() {
    static const PhysicsModel model = make_sat_inductor();
    return model;
}

const PhysicsModel& thermal_diode_model() {
    static const PhysicsModel model = make_thermal_diode();
    return model;
}

const PhysicsModel& thermal_resistor_model() {
    static const PhysicsModel model = make_thermal_resistor();
    return model;
}

const PhysicsModel& thermal_case_model() {
    static const PhysicsModel model = make_thermal_case();
    return model;
}

int thermal_sink_pin(const Device& d) {
    if (d.physics) {
        if (d.physics->model == &thermal_diode_model() ||
            d.physics->model == &thermal_resistor_model()) return 2;
        if (d.physics->model == &thermal_case_model()) return 0;
    }
    return -1;
}

bool is_thermal_node(const Circuit& c, int index) {
    if (index < 0 || index >= c.nodes || !c.names[index].starts_with("@")) return false;
    return std::any_of(c.devices.begin(), c.devices.end(), [index](const Device& d) {
        return d.physics_start == index && thermal_sink_pin(d) >= 0;
    });
}

const PhysicsModel& level1_mos_model() {
    static const PhysicsModel model = make_level1_mos();
    return model;
}

const PhysicsModel& shockley_diode_model() {
    static const PhysicsModel model = make_shockley_diode();
    return model;
}

const PhysicsModel* find_physics_model(const std::string& id) {
    if (id == "vswitch") return &vswitch_model();
    if (id == "jfet") return &jfet_model();
    if (id == "ekv_mos") return &ekv_mos_model();
    if (id == "voltage_cap") return &voltage_cap_model();
    if (id == "moving_cap") return &moving_cap_model();
    if (id == "sat_inductor") return &sat_inductor_model();
    if (id == "thermal_diode") return &thermal_diode_model();
    if (id == "thermal_resistor") return &thermal_resistor_model();
    if (id == "thermal_case") return &thermal_case_model();
    if (id == "level1_mos") return &level1_mos_model();
    if (id == "junction_diode") return &junction_diode_model();
    if (id == "layout_diode") return &layout_diode_model();
    if (id == "shockley_diode") return &shockley_diode_model();
    return nullptr;
}

const AdjointKernel& cached_adjoint_kernel(const PhysicsModel& model) {
    static std::mutex mtx;
    static std::unordered_map<std::string, std::unique_ptr<AdjointKernel>> cache;
    std::lock_guard<std::mutex> lock(mtx);
    auto it = cache.find(model.id);
    if (it != cache.end()) return *it->second;
    auto ak = std::make_unique<AdjointKernel>(compile_adjoint_kernel(model));
    const auto& ref = *ak;
    cache.emplace(model.id, std::move(ak));
    return ref;
}

const HessianKernel& cached_hessian_kernel(const PhysicsModel& model) {
    static std::mutex mtx;
    static std::unordered_map<std::string, std::unique_ptr<HessianKernel>> cache;
    std::lock_guard<std::mutex> lock(mtx);
    auto it = cache.find(model.id);
    if (it != cache.end()) return *it->second;
    auto hk = std::make_unique<HessianKernel>(compile_hessian_kernel(model));
    const auto& ref = *hk;
    cache.emplace(model.id, std::move(hk));
    return ref;
}

} // namespace mirch
