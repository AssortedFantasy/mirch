#include "junction_diode.hpp"
#include "noise_devices.hpp"
#include "compact_noise.hpp"
#include "bipolar_base.hpp"
#include "diode.hpp"
#include "level1_bias.hpp"
#include "physics_models.hpp"
#include "storage.hpp"
#include "vswitch.hpp"

#include <algorithm>
#include <cmath>

namespace mirch {
namespace {
constexpr long double q = 1.602176634e-19L;
constexpr long double k = 1.380649e-23L;

// Keep shot and flicker processes separate so a contributor table can
// distinguish a large 1 Hz excess from the white floor of the same device.
struct Generator {
    const Device& d;
    const NoiseCard& card;
    vector<CurrentNoise> sources;

    void add(int a, int b, const char* suffix, long double power, double exponent = 0,
             double direction = 1) {
        if (a == b) return;
        string name = d.name + suffix;
        sources.push_back({name, {{a,b}}, [power,exponent,name](double f) {
            auto p = exponent == 0 ? power : power / std::pow((long double)f, exponent);
            double density = double(p);
            if (!std::isfinite(density) || (!density && power != 0))
                throw Error("E_NOISE_RANGE", name + " PSD outside floating-point range");
            return density;
        },NoiseModulation{direction<0 ? -1. : 1.,exponent}});
    }

    // Independent copies see I/M each. Add their powers, not their amplitudes.
    void flicker(int a, int b, long double current, double copies=1, long double area=1) {
        if (card.kf)
            add(a,b,".1overf",card.kf * std::pow(std::abs(current)/copies,card.af)*copies/area,
                1,card.af ? double(current) : 1.);
    }

    void mos(const Vec& bias, const DCNodes* wide, double kelvin) {
        auto [vds, over, body, threshold] = level1_bias(d,bias,wide);
        auto [drain,gate,source,bulk] = d.pin;
        // In normalized n-channel coordinates the same positive gm applies
        // on reversal. The physical source and drain still carry the noise.
        double vd = std::abs(vds);
        double beta = d.model.kp * (d.w/d.l);
        double width = std::clamp(over,0.,vd);
        double gm = beta * width * (1 + d.model.lambda*vd);
        double conductance = (2./3)*gm;
        if (card.nlev == 3 && over > 0) {
            // Long-channel interpolation. As Vds -> 0 the conductance
            // becomes beta*over, even though gm itself vanishes.
            double alpha = 1 - width/over;
            conductance = (2./3)*beta*over*(1 + alpha + alpha*alpha)/(1 + alpha);
        }
        add(drain,source,".id",4*k*kelvin*conductance);
        if (!card.kf) return;
        long double scale = (long double)card.kf / (card.cox*(long double)d.l);
        if (card.nlev < 2) {
            double current = gm * (over - .5*width);
            scale /= card.nlev == 0 ? d.l : d.w;
            add(drain,source,".1overf",scale*std::pow(std::abs((long double)current),card.af),1,card.af ? vds : 1.);
        } else {
            add(drain,source,".1overf",scale*gm*gm/d.w,card.af,vds);
        }
    }

    void jfet(const Vec& bias, const DCNodes* wide, double kelvin) {
        auto [drain,gate,source,unused] = d.pin;
        auto param = [&](const char* name) {
            return d.physics->params.at(d.physics->model->find_param(name));
        };
        auto drop = [&](int p, int n) {
            return wide ? wide->drop(p,n) : get(bias,p)-get(bias,n);
        };
        double sign = param("sign");
        double vd = sign * drop(drain,source);
        double vgd = sign * drop(gate,drain);
        double nominal = param("tnom") + 273.15, ratio = kelvin/nominal;
        double vto = param("vto") - param("tcv")*(kelvin-nominal);
        double over = (vd < 0 ? vgd : sign*drop(gate,source)) - vto;
        double width = std::clamp(over,0.,std::abs(vd));
        double beta = param("area") * param("beta") * std::pow(ratio,param("bex"));
        // gm is the derivative of the channel alone. A gate diode's
        // differential conductance must not be folded into thermal noise.
        double gm = 2*beta*width*(1+param("lambda")*std::abs(vd));
        add(drain,source,".id",4*k*kelvin*(2.L/3)*gm);
        if (!card.kf) return;
        // As in the SPICE level-one model, flicker uses the actual drain
        // current, including the gate-drain junction and reverse cubic tail.
        double thermal = diode_scale(param("n"),kelvin);
        double sat = param("area")*param("is")*std::exp((ratio-1)*param("eg")/thermal)
                     *std::pow(ratio,param("xti"));
        double z = vgd/thermal;
        double igd = z < -3 ? -sat*(1+std::pow(3/std::exp(1.)/z,3)) : diode_current(sat,z);
        double channel = gm*(over-.5*width);
        flicker(drain,source,(vd < 0 ? -channel : channel)-igd);
    }
};
} // namespace

double spreading_conductance(const Device& d, const Vec& bias, const DCNodes* wide) {
    // Hold the intrinsic bias fixed. The derivative with respect to
    // the external base alone is the dissipative conductance.
    Vec x, gradient;
    int b = d.pin[1];
    for (int pin : d.pin)
        x.push_back(wide ? wide->drop(pin,b) : get(bias,pin)-get(bias,b));
    cached_adjoint_kernel(*d.physics->model).evaluate(x,0,d.physics->params,
        {1,0,0,0},{0,0,0,0},&gradient,nullptr,nullptr,nullptr);
    if (!(gradient[0] > 0 && std::isfinite(gradient[0])))
        throw Error("E_NOISE_MODEL", d.name+" invalid base conductance");
    return gradient[0];
}

vector<CurrentNoise> device_noise(const Device& d, const Vec& bias, const DCNodes* wide,
                                  double temp_c, [[maybe_unused]] double first_hz, string& law,
                                  JunctionShot shot) {
#if defined(MIRCH_BSIM4) || defined(MIRCH_OSDI)
    if (d.model.level == 54 || d.model.uses_osdi()) {
        law = compact_noise_law(d);
        return compact_noise(d,bias,wide,first_hz);
    }
#endif
    if (flux_coil(d)) {
        law = "lossless_flux_coil";
        return {};
    }
    if (voltage_cap(d)) {
        // Q(V) changes the small-signal admittance through dQ/dV at bias.
        // This model has no dissipative path and no independent fluctuations.
        law = "lossless_voltage_cap";
        return {};
    }
    if (d.physics && d.physics->behavior) {
        // A deterministic controlled source contributes its bias
        // derivative to the transfer, with no independent noise.
        law = "ideal_behavioral_source";
        return {};
    }
    Generator gen{d,d.model.basic().noise,{}};
    auto [a,b,e,sub] = d.pin;
    if (d.kind == Kind::R) {
        // Thermal noise is a separate white source in the passive path.
        law = "resistor";
        long double drop = wide ? wide->drop(a,b) : get(bias,a)-get(bias,b);
        long double area = static_cast<long double>(d.w)*d.l;
        gen.flicker(a,b,drop/d.value,d.model.basic().passive.mult,area);
    } else if (spreading_contact(d)) {
        law = "bjt_base_thermal";
        gen.add(a,b,".thermal",4*k*(temp_c+273.15)*spreading_conductance(d,bias,wide));
    } else if (continuous_switch(d)) {
        // The control port is lossless. Only the channel conductance
        // dissipates power, including between the two plateaus.
        double control = wide ? wide->drop(e,sub) : get(bias,e)-get(bias,sub);
        law = "vswitch_thermal";
        gen.add(a,b,".thermal",4*k*(temp_c+273.15)*vswitch_conductance(d,control));
    } else if (d.kind == Kind::D || junction_diode(d)) {
        bool extended = junction_diode(d);
        bool breakdown = extended && junction_breakdown(d);
        if (shot == JunctionShot::Auto)
            shot = d.model.diode().n == 1 && !breakdown && junction_simple_shot(d) ? JunctionShot::Bidirectional : JunctionShot::Net;
        if (shot == JunctionShot::Bidirectional && breakdown)
            throw Error("E_NOISE_MODEL", d.origin + " " + d.name +
                        " bidirectional shot noise requires a junction without BV. "
                        "Use --junction-shot net for the approximation without avalanche excess noise.");
        if (shot == JunctionShot::Bidirectional && d.model.diode().n != 1)
            throw Error("E_NOISE_MODEL", d.origin + " " + d.name +
                        " bidirectional shot noise requires n=1. A fitted ideality factor does "
                        "not determine the microscopic currents. Use --junction-shot net for "
                        "the SPICE net-current approximation.");
        if (shot == JunctionShot::Bidirectional && !junction_simple_shot(d))
            throw Error("E_NOISE_MODEL",d.name + " requires --junction-shot net for the fitted conduction law.");
        auto [is,scale] = extended ? junction_forward(d,temp_c+273.15) : diode_data(d.model,temp_c);
        if (extended) {
            a = d.physics_start;
            b = -1;
        }
        double v = wide ? wide->drop(a,b) : get(bias,a)-get(bias,b);
        // At a periodic stage the terminal current also carries dQ/dt.
        // Shot and excess noise follow only conduction at the internal bias.
        double current = extended ? junction_conduction(d,temp_c+273.15,v) : diode_current(is,v/scale);
        if (shot == JunctionShot::Bidirectional) {
            // Independent Poisson streams Is*exp(V/Vt) and Is flow in
            // opposite directions on the same branch. Their independent
            // powers sum to 2q*(I+2Is), with I+2Is >= Is even in reverse.
            law = "diode_bidirectional_shot";
            gen.add(a,b,".id",2*q*(current + 2.L*is));
        } else {
            law = "diode_net_current_shot_no_equilibrium_noise";
            gen.add(a,b,".id",2*q*std::abs(current));
        }
        gen.flicker(a,b,current,junction_multiplier(d));
        if (breakdown) law += "_no_avalanche_excess";
        if (extended) {
            double temp = temp_c + 273.15;
            double rs = junction_resistance(d,temp);
            if (rs > 0) {
                // Voltage source in the branch KVL row. A junction
                // current injection would incorrectly bypass its pole.
                gen.add(d.branch,-1,".rs",4*k*junction_temperature(d,temp)*rs);
                law += "_rs_thermal";
            }
        }
    } else if (d.kind == Kind::NPN || d.kind == Kind::PNP) {
        law = "bjt_ic_ib_shot";
        // RB, RE and RC already have explicit resistor stamps and sources.
        auto [ic,ib] = bipolar_currents(d,bias,wide);
        gen.add(a,e,".ic",2*q*std::abs(ic));
        gen.add(b,e,".ib",2*q*std::abs(ib));
        gen.flicker(b,e,ib);
    } else if ((d.kind == Kind::NMOS || d.kind == Kind::PMOS) && d.model.level == 1) {
        law = "mos1_channel_nlev" + std::to_string(gen.card.nlev);
        gen.mos(bias,wide,temp_c+273.15);
    } else if (d.physics && d.physics->model == &jfet_model()) {
        law = "jfet_channel_gm_no_gate_shot";
        gen.jfet(bias,wide,temp_c+273.15);
    } else {
        throw Error("E_NOISE_MODEL", d.origin + " " + d.name + " has no noise law");
    }
    if (gen.card.kf) law += "_with_flicker";
    return std::move(gen.sources);
}
} // namespace mirch
