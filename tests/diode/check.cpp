// Off-nominal Junction I and dI/dV through every stamping path.
#include "analysis.hpp"
#include "junction_diode.hpp"
#include "compiled_plan.hpp"
#include "device_plan.hpp"

#include <cassert>
#include <cmath>
#include <iostream>

using namespace mirch;

namespace {
void compare(const char* path, double temperature, double v, double actual, double expected) {
    if (std::isfinite(actual) && std::abs(actual - expected) <= 3e-12 * std::abs(expected)) return;
    std::cerr.precision(17);
    std::cerr << path << " at " << temperature << " C, " << v << " V got " << actual
              << ", expected " << expected << "\nReplay out/check-diode\n";
    std::abort();
}

void junctions() {
    // Different card values in each lane and an incomplete last vector.
    Circuit source;
    source.nodes = 17;
    Vec bias;
    for (int i=0; i<source.nodes; ++i) {
        source.names.push_back("p" + std::to_string(i));
        auto& d = source.devices.emplace_back();
        d.kind = Kind::D;
        d.pin = {i,-1,-1,-1};
        DiodeCard m;
        m.is = (i+1)*1e-15;
        m.n = 1.1 + .025*i;
        m.tnom = i-3;
        m.eg = .8 + i*.02;
        m.xti = (i-6)*.4;
        d.model.set_diode(m);
        bias.push_back(i==0 ? -2.0 : i==1 ? 1e-19 : (i-5)*.055);
    }
    CompiledPlan cached(source, {.compile_builtin_nonlinear=true});
    for (double temp : {-40, 27, 125, -40}) {
        Circuit c = source;
        c.opt.temp_c = temp;
        DevicePlan packed(c);
        System scalar, plan, direct, updated, opaque;
        stamp(c, bias, 0, scalar);
        packed.evaluate(bias, 0, plan);
        packed.evaluate(bias, 0, plan);
        packed.evaluate_direct(bias, 0, 0, direct);
        CompiledPlan fallback(c, {.compile_builtin_nonlinear=false});
        cached.update_temperature(temp);
        try {
            cached.update_temperature(-272);
            assert(false && "underflowed saturation current accepted");
        } catch (const Error& error) {
            assert(error.code == "E_RANGE");
        }
        auto edited = make_shockley_diode_data(c.devices[0], temp).params;
        edited[4] = -272;
        assert(!cached.update_instance_params(0, edited));
        cached.evaluate_direct(bias, 0, 0, updated);
        fallback.evaluate_direct(bias, 0, 0, opaque);
        for (int i=0; i<c.nodes; ++i) {
            const auto& m = c.devices[i].model.diode();
            constexpr double kq = 1.380649e-23/1.602176634e-19;
            double t = temp + 273.15, tn = m.tnom + 273.15;
            double sat = m.is * std::pow(t/tn, m.xti/m.n) *
                         std::exp(m.eg/(kq*m.n)*(1/tn-1/t));
            double scale = kq*t*m.n, z = bias[i]/scale;
            double value = sat * std::expm1(z), slope = sat * std::exp(z)/scale;
            for (auto s : {&scalar, &plan, &direct, &updated, &opaque}) {
                compare("I", temp, bias[i], s->f.at(i), value);
                double g = s->csc ? s->csc->df_val.at(s->csc->pattern->find_slot(i,i))
                                  : s->df.at(i).value;
                compare("dI/dV", temp, bias[i], g, slope);
            }
        }
    }
}

// A rebuilt and a retuned cached plan must agree on the actual knee,
// its derivative and charge, as well as the next Newton trial limit.
void stored() {
    Circuit c;
    c.nodes = 2;
    c.names = {"p","n","i(D)"};
    auto& d = c.devices.emplace_back();
    d.name = "D";
    d.kind = Kind::D;
    d.pin = {0,1,-1,-1};
    d.branch = 2;
    bind_junction(d.model,{{"rs",10.},{"bv",5.1},{"tcv",.002},{"tt",1e-9},
                           {"cjo",5e-12},{"m",0.},{"ttt1",.001}});
    bind_physics_card(d);
    prepare_physics(c);
    CompiledPlan plan(c);
    int j = d.physics_start;
    Vec zero(c.size()), dx(c.size());
    dx[j] = -10;
    for (double temp : {-40.,27.,77.,125.}) {
        c.opt.temp_c = temp;
        double bv = 5.1-.002*(temp-27);
        double tt = 1e-9*(1.+.001*(temp-27));
        plan.update_temperature(temp);
        try {
            plan.update_temperature(-272.);
            assert(false && "invalid edit must leave the last valid plan intact");
        } catch (const Error& e) {
            assert(e.code == "E_RANGE");
        }
        compare("reverse limit",temp,bv,plan.damping(zero,dx),bv/10);
        Vec bias{8-bv,8,-bv,0};
        System scalar, direct;
        stamp(c,bias,0,scalar);
        plan.evaluate_direct(bias,0,0,direct);
        for (auto s : {&scalar,&direct}) {
            compare("current",temp,-bv,s->f[j],-.001);
            compare("charge",temp,-bv,s->q[j],-bv*5e-12-.001*tt);
        }
        auto slot = direct.csc->pattern->find_slot(j,j);
        double a = (temp+273.15)*1.380649e-23/1.602176634e-19;
        double sat = 1e-14*std::pow((temp+273.15)/300.15,3)*std::exp(1.11*(temp-27)/(a*300.15));
        double g = (.001-sat)/a;
        compare("breakdown g",temp,-bv,direct.csc->df_val.at(slot),g);
        compare("diffusion C",temp,-bv,direct.csc->dq_val.at(slot),5e-12+tt*g);
    }
}

// Folding identical diodes preserves current. Changing only a thermal
// parameter must leave distinct hidden nodes, even at nominal temperature.
void replicas() {
    Circuit c, reduced;
    c.opt.analysis = Analysis::Tran;
    c.nodes = 2;
    c.names = {"p", "q"};
    for (int i=0; i<2; ++i) {
        auto& d = c.devices.emplace_back();
        d.kind = Kind::D;
        d.pin = {i,-1,-1,-1};
    }
    c.devices[0].model.set_diode({.is=5e-14, .eg=.8});
    c.devices[1].model = c.devices[0].model;
    assert(quotient(c, reduced) && reduced.nodes == 1);
    assert(reduced.devices[0].model.diode().is == 1e-13);
    assert(c.devices[0].model.diode().is == 5e-14);
    assert(c.devices[1].model.diode().is == 5e-14);
    for (auto field : {&DiodeCard::eg, &DiodeCard::xti, &DiodeCard::tnom}) {
        auto copy = c;
        auto card = copy.devices[1].model.diode();
        card.*field += .1;
        copy.devices[1].model.set_diode(card);
        assert(!quotient(copy, reduced));
    }
}
}

int main() {
    junctions();
    stored();
    replicas();
}
