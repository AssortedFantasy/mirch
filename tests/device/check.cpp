// make out/check-device && out/check-device
#include "compiled_plan.hpp"
#include "device_plan.hpp"
#include <cassert>

#include <cmath>
#include <iostream>
#include <numeric>

using namespace mirch;

namespace {
void close(const string& what, double actual, double expected, double abs = 0, double rel = 2e-13) {
    if (std::isfinite(actual) && std::abs(actual - expected) <= abs + rel * std::abs(expected))
        return;
    std::cerr.precision(17);
    std::cerr << what << " expected " << expected << ", got " << actual << '\n';
    throw std::runtime_error("replay out/check-device");
}

Circuit single(Kind kind, double value = 0) {
    Circuit c;
    c.names = {"p", "n", "cp", "cn"};
    c.nodes = 4;
    c.devices.emplace_back();
    Device& d = c.devices.back();
    d.kind = kind;
    d.pin = {0, 1, 2, 3};
    d.value = value;
    if (kind == Kind::E || kind == Kind::V || kind == Kind::L) {
        d.branch = c.size();
        c.names.push_back("branch");
    }
    return c;
}

double derivative(const Entries& jac, int row, int col) {
    double value = 0;
    for (auto [i, j, v] : jac) {
        if (i < 0 || j < 0) throw std::runtime_error("ground index in Jacobian");
        if (row == i && col == j) value += v;
    }
    return value;
}

System check(const string& name, const Circuit& c, Vec x) {
    System s, hi, lo;
    stamp(c, x, 0, s);
    // A second call in the same storage must replace every contribution.
    stamp(c, x, 0, s);
    for (int j = 0; j < c.size(); ++j) {
        const double base = x[j];
        for (double h : {1e-5, 1e-6}) {
            x[j] = base + h;
            stamp(c, x, 0, hi);
            x[j] = base - h;
            stamp(c, x, 0, lo);
            x[j] = base;
            for (int i = 0; i < c.size(); ++i) {
                const string ij = name + " (" + c.names[i] + ", " + c.names[j] + ")";
                close(ij + " dF", (hi.f[i] - lo.f[i]) / (2*h),
                      derivative(s.df, i, j), 2e-12, 8e-8);
                close(ij + " dQ", (hi.q[i] - lo.q[i]) / (2*h),
                      derivative(s.dq, i, j), 2e-23, 8e-8);
            }
        }
    }
    return s;
}

void linear() {
    Vec x{0.7, 0.2, 0.5, 0.25};
    auto r = check("resistor", single(Kind::R, 200), x);
    close("R current", r.f[0], 0.0025);
    close("return", r.f[1], -r.f[0]);
    auto cap = check("capacitor", single(Kind::C, 3e-12), x);
    close("C charge", cap.q[1], -1.5e-12);
    close("G current", check("G", single(Kind::G, 2e-3), x).f[0], 0.5e-3);
    auto current = single(Kind::I, 0.01);
    current.devices[0].pin[0] = -1;
    close("I return", check("I", current, x).f[1], -0.01);
    x.push_back(0.001);
    auto inductor = check("inductor", single(Kind::L, 0.01), x);
    close("L voltage", inductor.f[4], 0.5);
    close("L flux sign", inductor.q[4], -1e-5);
    close("L current", inductor.f[0], 0.001);
    close("V equation", check("V", single(Kind::V, 1.2), x).f[4], -0.7);
    close("E equation", check("E", single(Kind::E, 4), x).f[4], -0.5);
}

void diode() {
    auto c = single(Kind::D);
    DiodeCard model;
    model.n = 1.3;
    c.devices[0].model.set_diode(model);
    const double nv = model.n * 300.15 * 1.380649e-23 / 1.602176634e-19;
    auto s = check("diode", c, {0.72, 0, 0, 0});
    close("Shockley", s.f[0], model.is * (std::exp(0.72 / nv) - 1));
    stamp(c, {1e-20, 0, 0, 0}, 0, s);
    close("small-signal diode", s.f[0], model.is * 1e-20 / nv);
    stamp(c, {-10, 0, 0, 0}, 0, s);
    close("reverse leakage", s.f[0], -model.is);
    try {
        stamp(c, {100, 0, 0, 0}, 0, s);
    } catch (const Error& e) {
        if (e.code == "E_DEVICE") return;
        throw;
    }
    throw std::runtime_error("diode overflow accepted");
}

void channel_reversal() {
    constexpr double ut = 300.15 * 1.380649e-23 / 1.602176634e-19;
    for (double sign : {-1., 1.}) {
        auto c = single(sign > 0 ? Kind::NMOS : Kind::PMOS);
        auto& d = c.devices[0];
        d.model.level = 2;
        d.name = "M1";
        d.physics = std::make_shared<PhysicsDeviceData>();
        d.physics->model = &ekv_mos_model();
        d.physics->params = {sign, sign*.4, 250e-6, 0., .7, 0., 0., 0., 0.,
                             0., 0., 0., 0., 0., 27., 0., 0., 1e-5, 1e-6, 1e6, 300.15};
        prepare_physics(c);
        CompiledPlan plan(c);
        System direct, scalar;
        // At zero drain bias gds = 2 beta Ut softplus(a) sigmoid(a),
        // where a = (Vg - Vto)/(2 Ut) in the sign-normalized frame.
        for (double gate : {-.2, .4, 1.2}) {
            double a = (gate-.4)/(2*ut);
            double slope = 2*2500*ut * std::log1p(std::exp(a))/(1+std::exp(-a));
            for (double drain : {-1e-18, 0., 1e-18}) {
                Vec x{drain, sign*gate, 0., -sign};
                stamp(c,x,0,scalar);
                close("channel balance", scalar.f[0], slope*drain);
                close("channel slope", derivative(scalar.df,0,0), slope);
                plan.evaluate_direct(x,0,0,direct);
                close("compiled channel balance", direct.f[0], slope*drain);
                Vec adjoint;
                plan.evaluate_vjp_x(x,0,{1.,0.,0.,0.},{0.,0.,0.,0.},adjoint);
                close("channel adjoint slope", adjoint[0], slope);
            }
        }
    }
}

void cold_junction() {
    constexpr double k = 1.380649e-23 / 1.602176634e-19;
    Circuit c;
    c.names = {"anode"};
    c.nodes = 1;
    c.opt.temp_c = -258.15;
    auto& d = c.devices.emplace_back();
    d.kind = Kind::Physics;
    d.name = "D1";
    d.pin[0] = 0;
    d.physics = std::make_shared<PhysicsDeviceData>();
    d.physics->model = &thermal_diode_model();
    d.physics->params = {1e-14, 1., 1., 0., 1000., 0., 0., 27., 0.};
    prepare_physics(c);
    CompiledPlan plan(c);
    System direct, scalar;
    Vec transpose;
    // At 15 K the isolated saturation current rounds to zero. Evaluate
    // the product using the nominal-temperature forward current at Eg
    // and the known exponential slope, on both sides of z=700.
    double at_gap = 1e-14 * std::exp(1. / (k*300.15));
    for (double v : {.899, .91, .99, 1.}) {
        double current = at_gap * std::exp((v-1.)/(k*15.));
        double conductance = current/(k*15.);
        Vec x{v,0.};
        stamp(c,x,0,scalar);
        close("cold forward current", scalar.f[0], current);
        close("cold AC conductance", derivative(scalar.df,0,0), conductance);
        plan.evaluate_direct(x,0,0,direct);
        close("cold compiled current", direct.f[0], current);
        plan.evaluate_vjp_x(x,0,{1.,0.},{0.,0.},transpose);
        close("cold adjoint conductance", transpose.at(0), conductance);
    }
}

void saturation_slope(double lsat) {
    Circuit c;
    c.names = {"coil", "i(L1)"};
    c.nodes = 1;
    auto& d = c.devices.emplace_back();
    d.kind = Kind::Physics;
    d.name = "L1";
    d.pin[0] = 0;
    d.branch = 1;
    d.physics = std::make_shared<PhysicsDeviceData>();
    d.physics->model = &sat_inductor_model();
    d.physics->params = {1., .001, 0., lsat, 300.15};
    prepare_physics(c);
    CompiledPlan plan(c);
    System direct, scalar;
    Vec transpose;
    // For |i/Is| >= 20 the core flux rounds to its asymptote. Without
    // an air-core component its slope still sets the entire AC response.
    for (double ratio : {-40., -20., -14., 0., 1., 14., 20., 40.}) {
        Vec x{0., .001*ratio};
        double expected = -lsat - (1-lsat) / std::pow(std::cosh(ratio), 2);
        double q = -lsat*x[1] - (1-lsat)*.001*std::tanh(ratio);
        stamp(c,x,0,scalar);
        close("coil flux", scalar.q[1], q);
        close("coil AC dQ/di", derivative(scalar.dq,1,1), expected);
        plan.evaluate_direct(x,0,0,direct);
        int slot = direct.csc->pattern->find_slot(1,1);
        close("coil CSC flux", direct.q[1], q);
        close("coil CSC dQ/di", direct.csc->dq_val.at(slot), expected);
        plan.evaluate_vjp_x(x,0,{0.,0.},{0.,1.},transpose);
        close("coil adjoint dQ/di", transpose.at(1), expected);
    }

    // A joint range failure, including a change to L0 only, must leave
    // the previous lane intact. Crossing lsat=0 requires no new topology.
    auto edit = d.physics->params;
    edit[3] = .4;
    assert(plan.update_instance_params(0,edit));
    edit[0] = .3;
    assert(!plan.update_instance_params(0,edit));
    edit[0] = 1.;
    edit[3] = 1.1;
    assert(!plan.update_instance_params(0,edit));
    plan.evaluate_direct({0.,.02},0,0,direct);
    close("coil after rejected edit", direct.q[1], -.4*.02-.6*.001*std::tanh(20.));
}

void transistor(Kind kind) {
    auto c = single(kind);
    auto& d = c.devices[0];
    const double sign = kind == Kind::PMOS ? -1 : 1;
    d.w = 2e-6;
    d.model.vto = sign * 0.4;
    d.model.kp = 1e-4;
    d.model.lambda = 0.1;
    d.model.cgs = 2e-15;
    d.model.cgd = 1e-15;
    auto bias = [&](double drain, double gate, double source, double body) {
        return check(sign > 0 ? "NMOS" : "PMOS", c,
                     {sign*drain, sign*gate, sign*source, sign*body});
    };
    auto forward = bias(1.2, 1.4, 0, 0);
    close("saturation", forward.f[0], sign * 112e-6);
    close("linear", bias(0.2, 1.4, 0, 0).f[0], sign * 36.72e-6);
    close("cutoff", bias(1, 0.3, 0, 0).f[0], 0);
    auto reverse = bias(0, 1.4, 1.2, 0);
    close("reverse", reverse.f[0], -forward.f[0]);
    close("physical Cgd", reverse.q[0], -sign * 1.4e-15);
    close("physical Cgs", reverse.q[2], -sign * 0.4e-15);
    // Centered differences lose one order at these C1 region boundaries.
    // Check the common analytic slope directly.
    System edge;
    stamp(c, {sign, 1.4 * sign, 0, 0}, 0, edge);
    close("saturation boundary", derivative(edge.df, 0, 0), 10e-6);
    stamp(c, {0, 1.4 * sign, 0, 0}, 0, edge);
    close("zero Vds", derivative(edge.df, 0, 0), 2e-4);
    stamp(c, {sign, 0.4 * sign, 0, 0}, 0, edge);
    close("turn-on", derivative(edge.df, 0, 1), 0);
    d.model.gamma = 0.4;
    for (auto body : {-0.4, 0.1, 1.3}) {
        auto a = bias(0.23, 1.4, 0, body);
        auto b = bias(0, 1.4, 0.23, body);
        close("body effect reversal", b.f[0], -a.f[0]);
        close("charge conservation", std::accumulate(a.q.begin(), a.q.end(), 0.), 0, 1e-29);
        close("KCL", std::accumulate(a.f.begin(), a.f.end(), 0.), 0);
    }
    d.pin[3] = d.pin[2];
    bias(0.23, 1.4, 0, 0);
    d.pin = {0, 1, -1, -1};
    bias(1.2, 1.4, 0, 0);
}
// Alternate accepted and speculative buffers through reversals. Ground,
// tied pins and empty derivatives must not shift the following devices.
void prepared() {
    Circuit c = single(Kind::V, 1);
    c.devices[0].source = {Wave::PWL, {0,0,1,1}};
    for (int i=0; i<11; ++i) {
        for (Kind kind : {Kind::R,Kind::D,Kind::G,Kind::I,Kind::PMOS,
                          Kind::C,Kind::L,Kind::NMOS,Kind::E,Kind::C}) {
            auto& d = c.devices.emplace_back(single(kind,.02).devices.front());
            d.pin[i%4] = -1;
            if (i%3 == 0) d.pin[1] = d.pin[0];
            d.model.cgd = i*1e-15;
            if (d.branch >= 0) {
                d.branch = c.size();
                c.names.push_back("current");
            }
        }
    }
    DevicePlan plan(c), split(c);
    split.split_storage();
    System a, b, direct, partial;
    Vec scale, expected, x(c.size());
    auto same = [](const Entries& a, const Entries& b) {
        assert(a.size() == b.size());
        for (size_t i=0; i<a.size(); ++i)
            assert(a[i].row == b[i].row && a[i].col == b[i].col && a[i].value == b[i].value);
    };
    for (int t=0; t<47; ++t) {
        for (int i=0; i<c.size(); ++i) x[i] = .5*std::sin(.7*(i+t));
        stamp(c,x,t*.02,direct,&expected);
        plan.evaluate(x,t*.02,a,&scale);
        assert(a.f==direct.f && a.q==direct.q && scale==expected);
        same(a.df,direct.df);
        same(a.dq,direct.dq);
        // Every storage term in this circuit is constant. The split
        // stamp retains every derivative but omits all absolute charge.
        split.evaluate(x,t*.02,partial);
        assert(partial.q == Vec(c.size()));
        same(partial.dq,direct.dq);
        split.add_storage(x,partial.q);
        assert(partial.q == direct.q);
        assert(a.layout && a.layout->fixed_df.size()==a.df.size());
        assert(a.layout->fixed_dq.size()==a.dq.size());
        if (b.layout) assert(a.layout==b.layout);
        std::swap(a,b);
    }
    stamp(c,x,0,a);
    assert(!a.layout);
    plan.evaluate(x,0,a);
    assert(a.layout == b.layout);
    DevicePlan fresh(c);
    fresh.evaluate(x,0,a);
    assert(a.layout != b.layout);
}

} // namespace

int main() {
    prepared();
    linear();
    diode();
    channel_reversal();
    cold_junction();
    for (double lsat : {0., .2, 1.}) saturation_slope(lsat);
    transistor(Kind::NMOS);
    transistor(Kind::PMOS);
}
