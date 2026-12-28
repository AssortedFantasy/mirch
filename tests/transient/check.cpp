#include "analysis.hpp"
#include "error.hpp"
#include <algorithm>
#include "corner.hpp"

#include <cmath>
#include <iostream>

using namespace mirch;

namespace {
void require(bool ok, const string& what) {
    if (!ok) throw std::runtime_error(what);
}

Device element(Kind kind, int p, int n, double value = 0, int branch = -1) {
    Device d;
    d.kind = kind;
    d.pin = {p,n,-1,-1};
    d.value = value;
    d.branch = branch;
    return d;
}

Circuit network(vector<string> names, int nodes, double stop) {
    Circuit c;
    c.nodes = nodes;
    c.names = std::move(names);
    c.opt.analysis = Analysis::Tran;
    c.opt.stop = stop;
    return c;
}

void rollback(bool nonlinear) {
    auto c = network({"input","out","source current"}, 2, 5e-9);
    c.opt.given = true;
    c.devices = {element(Kind::V,0,-1,1,2), element(Kind::R,0,1,1000),
                 element(Kind::C,1,-1,1e-12)};
    if (nonlinear) c.devices.push_back(element(Kind::D,1,-1));
    Vec retry;
    double first = 0;
    int samples = 0;
    Stats attempted;
    transient(c, [&](double t, const Vec& x) {
        require(samples == attempted.steps, "trial sample escaped the stepper");
        if (++samples == 2) {
            require(attempted.rejected > 0, "test failed to induce an initial rejection");
            first = t;
            retry = x;
        }
    }, attempted);
    require(first > 0 && first < c.opt.stop, "invalid first accepted step");
    if (!nonlinear) {
        double z = first * 1e9, g = 1 - std::sqrt(0.5);
        double exact_step = (z + g*g*z*z) / std::pow(1 + g*z,2);
        require(std::abs(retry[1] - exact_step) < 1e-14, "wrong SDIRK2 linear response");
    }

    c.opt.stop = first;
    Stats direct;
    Vec clean;
    transient(c, [&](double, const Vec& x) { clean = x; }, direct);
    require(direct.steps == 1 && direct.rejected == 0, "clean retry unexpectedly split");
    require(retry == clean, "rejected trial changed a state on replay");
}

// Coincident-looking breakpoints from independent drivers can be adjacent
// doubles. The internal stage still needs the exact fraction of the ramp.
void corners() {
    const double a = 1e-9;
    const double b = std::nextafter(a, infinity);
    auto c = network({"a","b","ia","ib"}, 2, 2e-9);
    c.devices = {element(Kind::V,0,-1,0,2), element(Kind::V,1,-1,0,3)};
    c.devices[0].source = {Wave::PWL,{0,0,a,1}};
    c.devices[1].source = {Wave::PWL,{0,0,b,1}};
    int hits = 0;
    double prev = -1;
    Stats stats;
    transient(c, [&](double t, const Vec& x) {
        require(t > prev, "repeated or reversed event time");
        if (t == a || t == b) ++hits;
        require(std::abs(x[0]-std::min(t/a,1.)) < 2e-15, "wrong PWL value");
        prev = t;
    }, stats);
    require(hits == 2 && prev == c.opt.stop, "skipped PWL corner or stop");
}

void tiny_stages() {
    auto c = network({"a"}, 1, 1);
    c.opt.given = true;
    c.devices = {element(Kind::I,-1,0,1e-19),element(Kind::C,0,-1,1)};
    c.devices[1].ic = 1;
    int stages = 0;
    Stats stats;
    transient_stages(c, [](double, const Vec& x) {
        require(x[0] == 1, "tiny increment unexpectedly changed rounded sample");
    }, stats, [&](double end, const Vec& delta2, const Vec& delta1) {
        ++stages;
        require(end == 1, "constant-current test unexpectedly split");
        require(std::abs(delta2[0]-1e-19) < 1e-34, "lost sub-ulp endpoint increment");
        double expected = (1-std::sqrt(.5))*1e-19;
        require(std::abs(delta1[0]-expected) < 1e-34, "lost sub-ulp first stage");
    });
    require(stages == 1, "expected exactly one accepted-stage callback");
}

void jump() {
    auto c = network({"node","source current"}, 1, 1e-9);
    c.devices = {element(Kind::V,0,-1,0,1), element(Kind::C,0,-1,1e-12)};
    c.devices[0].source = {Wave::PWL,{0,0,2e-10,0,3e-10,1}};
    double charge = 0, prev = 0, current = 0;
    Stats stats;
    transient(c, [&](double t, const Vec& x) {
        charge += 0.5 * (x[1] + current) * (t - prev);
        current = x[1];
        prev = t;
    }, stats);
    require(std::abs(charge + 1e-12) < 2e-17, "lost C*dV/dt charge at a slope change");
}

void regeneration(double seed, double base, double cycles) {
    // Positive feedback grows a tiny initial perturbation e-fold per ns.
    auto c = network({"ref","q","other","iref","iother"}, 3, cycles * 1e-9);
    c.opt.given = true;
    c.devices = {element(Kind::V,0,-1,base,3), element(Kind::G,1,-1,-1e-3),
                 element(Kind::C,1,-1,1e-12), element(Kind::V,2,-1,0,4)};
    // A large ramp on an independent node must not mask the tiny seed.
    c.devices[3].source = {Wave::PWL,{0,0,c.opt.stop,1}};
    c.devices[1].pin = {1,-1,1,0};
    c.devices[2].ic = base + seed;
    double final = 0;
    Stats stats;
    transient(c, [&](double, const Vec& x) { final = x[1]; }, stats);
    double exact = base + seed * std::exp(cycles);
    require(std::abs(final - exact) <= std::abs(exact)*1e-4,
            "wrong polarity or growth for a regenerative perturbation");
}

void unresolved_drop(double link, double load) {
    auto c = network({"input","out","source current"}, 2, 1e-9);
    c.devices = {element(Kind::V,0,-1,0,2), element(Kind::R,0,1,link),
                 element(Kind::R,1,-1,load)};
    c.devices[0].source = {Wave::PWL,{0,0,c.opt.stop,1}};
    Stats stats;
    try {
        transient(c, [](double, const Vec&) {}, stats);
    } catch (const Error& e) {
        if (e.code == "E_RESIDUAL") return;
        throw;
    }
    throw std::runtime_error("unresolved resistor drop passed KCL check");
}

void time_varying_charge() {
    // 1. Moving capacitor C(t) ramping 1 pF -> 2 pF over 1 us at constant 1 V.
    // Even though x' = 0 identically, dQ/dt = dC/dt * V = +1 uA => i(V) = -1 uA.
    auto c = network({"v","iv"}, 1, 1e-6);
    c.opt.given = true;
    c.opt.maxstep = 1e-7;
    c.devices = {element(Kind::V,0,-1,1,1), element(Kind::C,0,-1,1e-12)};
    c.devices[1].ic = 1;
    c.devices[1].source = {Wave::PWL,{0,1e-12,1e-6,2e-12}};
    Stats stats;
    double charge = 0, prev_t = 0, prev_i = 0;
    transient(c, [&](double t, const Vec& x) {
        require(std::abs(x[0] - 1.0) < 1e-13, "moving cap voltage drifted");
        require(std::abs(x[1] + 1e-6) < 1e-11, "moving cap current dC/dt*V wrong");
        if (t > 0) charge += 0.5 * (x[1] + prev_i) * (t - prev_t);
        prev_t = t; prev_i = x[1];
    }, stats);
    require(std::abs(charge + 1e-12) < 1e-16, "moving cap integrated charge wrong");

    // 2. Isolated moving capacitor C(t) 1 pF -> 2 pF with Q(0) = 1 pC: exact C(t)*V(t) = 1 pC.
    auto iso = network({"n"}, 1, 1e-6);
    iso.opt.given = true;
    iso.opt.maxstep = 5e-8;
    iso.devices = {element(Kind::C,0,-1,1e-12)};
    iso.devices[0].ic = 1;
    iso.devices[0].source = {Wave::PWL,{0,1e-12,1e-6,2e-12}};
    Stats s_iso;
    double v_end = 0;
    transient(iso, [&](double, const Vec& x) { v_end = x[0]; }, s_iso);
    require(std::abs(v_end - 0.5) < 1e-6, "isolated moving cap failed charge conservation");

    // 3. Smooth sinusoidal C(t) = 1.5 pF + 0.5 pF * cos(2*pi*1e6*t) at constant 1 V.
    auto sm = network({"v","iv"}, 1, 1e-6);
    sm.opt.given = true;
    sm.opt.maxstep = 1e-8;
    sm.devices = {element(Kind::V,0,-1,1,1), element(Kind::C,0,-1,1.5e-12)};
    sm.devices[1].ic = 1;
    sm.devices[1].source = {Wave::Tone,{1.5e-12,0.5e-12,1e6,0.0}};
    Stats s_sm;
    double max_err = 0;
    transient(sm, [&](double t, const Vec& x) {
        double exact_i = 2.0 * std::acos(-1.0) * 1e6 * 0.5e-12 * std::sin(2.0 * std::acos(-1.0) * 1e6 * t);
        max_err = std::max(max_err, std::abs(x[1] - exact_i));
    }, s_sm);
    require(max_err < 1e-15, "smooth Tone C(t) current error too large");
}

void projection_retry() {
    // Force an exception after one dynamic stamp, then retry the same
    // boundary object inside its valid range. Duplicating C1 would give
    // a spurious third microampere at the source.
    auto c = network({"v","iv"},1,2e-6);
    c.devices = {element(Kind::V,0,-1,0,1),element(Kind::C,0,-1),element(Kind::C,0,-1)};
    c.devices[0].source = {Wave::PWL,{0,0,2e-6,2}};
    c.devices[1].source = {Wave::PWL,{0,1e-12,2e-6,1e-12}};
    c.devices[2].source = {Wave::PWL,{0,1e-12,1e-6,1e-12,2e-6,-1e-12}};
    SlopeCorners limits(c);
    Stats stats;
    Vec x(2);
    System sys;
    sys.f.resize(2);
    limits.update(0,x,stats);
    x = {2,0};
    try {
        limits.project(2e-6,x,sys,stats);
        throw std::runtime_error("invalid moving C accepted");
    } catch (const Error& e) {
        if (e.code != "E_RANGE") throw;
    }
    x = {1,0};
    limits.project(1e-6,x,sys,stats);
    require(std::abs(x[1]+2e-6) < 1e-18, "failed projection changed the retry");
}

void time_varying_flux() {
    // Clamp L(t) with a current ramp. Flux is quadratic during motion.
    auto c = network({"v","il"},1,2e-6);
    c.devices = {element(Kind::I,-1,0),element(Kind::L,0,-1,1e-6,1)};
    c.devices[0].source = {Wave::PWL,{0,1,1e-6,2}};
    c.devices[1].source = {Wave::PWL,{0,1e-6,1e-6,2e-6}};
    Stats stats;
    int jumps = 0;
    transient(c,[&](double t, const Vec& x) {
        double v = t == 0 || t > 1e-6 ? 0 : 2*(1+t/1e-6);
        require(std::abs(x[0]-v) < 1e-12, "wrong d(Li)/dt at the current clamp");
    },stats,[&](double t, const Vec& x) {
        ++jumps;
        require(std::abs(x[0]-(t == 0 ? 2 : 0)) < 1e-12, "wrong inductive right limit");
    });
    require(jumps == 2, "expected jumps at both ends of the flux ramp");

    // Hold v = 0 instead. L doubles, so i must halve.
    c = network({"v","il","iv"},1,1e-6);
    c.opt.given = true;
    c.devices = {element(Kind::V,0,-1,0,2),element(Kind::L,0,-1,1e-6,1)};
    c.devices[1].source = {Wave::PWL,{0,1e-6,1e-6,2e-6}};
    c.devices[1].ic = 1;
    Stats closed;
    transient(c,[&](double t, const Vec& x) {
        require(std::abs((1+t/1e-6)*x[1]-1) < 1e-12, "moving L lost flux");
    },closed);
}

} // namespace

int main() try {
    time_varying_charge();
    time_varying_flux();
    projection_retry();
    rollback(false);
    rollback(true);
    corners();
    jump();
    tiny_stages();
    unresolved_drop(1e-16, 1);
    unresolved_drop(1e-6, 1e10);
    regeneration(1e-9,0,20);
    regeneration(-1e-9,0,20);
    regeneration(1e-6,1,13);
    regeneration(0,0,20);
} catch (const std::exception& e) {
    std::cerr << "Transient regression failed, " << e.what() << ". Replay out/check-transient\n";
    return 1;
}
