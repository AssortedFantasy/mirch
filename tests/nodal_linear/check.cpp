// Weak return paths that are lost in a rounded CSC coefficient.
#include "compiled_plan.hpp"
#include "device_plan.hpp"
#include "nodal_linear.hpp"

#include <cassert>
#include <cmath>

using namespace mirch;

namespace {
void close(double value, double target) {
    assert(std::abs(value-target) < 1e-12);
}

template<class F>
void fails(const string& code, Vec& rhs, F run) {
    auto saved = rhs;
    try {
        run();
        assert(false && "missing linear diagnostic");
    } catch (const Error& e) {
        assert(e.code == code && rhs == saved);
    }
}

Circuit wire(int n) {
    Circuit c;
    c.nodes = n;
    c.names.resize(n);
    auto resistor = [&](int p, int m) {
        auto& d = c.devices.emplace_back();
        d.pin = {p,m,-1,-1};
        d.value = 1;
    };
    resistor(0,1);
    for (int i=2; i<n; ++i) resistor(i,-1);
    return c;
}

void diode(int n, bool compiled) {
    auto c = wire(n);
    auto& d = c.devices.emplace_back();
    d.kind = Kind::D;
    d.pin[0] = 1;
    DiodeCard card;
    card.is = 1e-24;
    card.eg = card.xti = 0;
    d.model.set_diode(card);
    for (double value : {1e-24, 2e-24}) {
        auto& cap = c.devices.emplace_back();
        cap.kind = Kind::C;
        cap.pin[0] = 1;
        cap.value = value;
    }

    CompiledPlan plan(c,{.compile_builtin_nonlinear=compiled});
    NodalLinear linear;
    linear.prepare(c);
    Stats stats;
    System a,b;
    Vec x(n);
    const double temp = compiled ? 85 : 27;
    auto solve = [&](System& s, double bias, double alpha, double temp) {
        x[1] = bias;
        plan.evaluate_direct(x,0,0,s,nullptr,alpha!=0,nullptr,linear.needs_stamps());
        assert(s.layout && s.csc->df_val.at(s.csc->pattern->find_slot(1,1)) == 1);
        // The entire test current enters the diode and parallel C.
        // Their common conductance times the 1 ohm wire is <1e-20.
        const double vt = 1.380649e-23/1.602176634e-19 * (temp+273.15);
        const double g = card.is*std::exp(bias/vt)/vt + alpha*3e-24;
        Vec rhs(n);
        rhs[0] = g;
        linear.solve(c,s,alpha,rhs,stats,x,0);
        close(rhs[0],1);
        close(rhs[1],1);

        // Overwrite the input before a second solve with the saved matrix.
        x[1] = -.05;
        plan.evaluate_direct(x,0,0,s,nullptr,alpha!=0,nullptr,true);
        rhs.assign(n,0);
        rhs[1] = -2*g;
        linear.resolve(rhs,stats);
        close(rhs[0],-2);
        close(rhs[1],-2);
    };
    solve(a,0,1,27);
    auto before = stats.factors;
    solve(b,0,1,27);
    assert(a.layout == b.layout && stats.factors == before);
    solve(a,.03,1,27);
    solve(b,.03,5,27);
    if (compiled) {
        plan.update_temperature(temp);
        solve(a,.03,5,temp);
        assert(a.layout != b.layout);
    }
    solve(b,.03,0,temp);
    solve(a,.03,1,temp);
    plan.evaluate_direct(x,0,0,a);
    assert(!a.layout && a.df.empty() && a.dq.empty());
}

void late_singularity(int n) {
    auto c = wire(n);
    auto& leak = c.devices.emplace_back();
    leak.pin[0] = 1;
    leak.value = 1e24;
    NodalLinear linear;
    Stats stats;
    Vec x(n);
    System s;
    // An R path to ground suppresses the initial transform. The first
    // singular solve requests individual derivatives for later stamps.
    for (double ohms : {1e24,2e24}) {
        leak.value = ohms;
        CompiledPlan plan(c);
        linear.prepare(c);
        assert(!linear.needs_stamps());
        for (int k=1; k<=3; ++k) {
            plan.evaluate_direct(x,0,0,s,nullptr,true,nullptr,linear.needs_stamps());
            Vec rhs(n);
            rhs[0] = k/ohms;
            linear.solve(c,s,0,rhs,stats,x,0);
            assert(linear.needs_stamps());
            close(rhs[0],k);
            close(rhs[1],k);
        }
    }
}

void compiled_shunt() {
    Circuit c;
    c.nodes = 1;
    c.names = {"probe"};
    for (double g : {0x1p90,1.,0x1p-90,-1.,-0x1p90,0x1p-91}) {
        auto& d = c.devices.emplace_back();
        d.kind = Kind::G;
        d.value = g;
        d.pin = {0,-1,0,-1};
    }
    CompiledPlan plan(c);
    Linear linear;
    Stats stats;
    System s;
    constexpr double conductance = 3*0x1p-91;
    for (double volts : {1.,-2.}) {
        plan.evaluate_direct({0},0,0,s);
        assert(s.csc->df_val.at(0) == conductance);
        Vec rhs{volts*conductance};
        linear.solve(s,0,rhs,stats);
        close(rhs[0],volts);
    }
}

void cancelling_stamps(int n) {
    // The contact difference is 0 V. Two opposing controlled
    // conductances leave just the middle shunt at node 1.
    auto c = wire(n);
    NodalLinear linear;
    linear.prepare(c);
    Stats stats;
    System s;
    s.df = {{0,0,1},{0,1,-1},{1,1,1e30},{1,1,1e-22},{1,1,-1e30}};
    for (int i=2; i<n; ++i) s.df.push_back({i,i,1});
    Vec x(n), rhs(n);
    rhs[1] = 1e-22;
    linear.solve(c,s,0,rhs,stats,x,0);
    close(rhs[0],1);
    close(rhs[1],1);
    s.df[3].value = 1e-23; // Resolve must use the saved original row.
    rhs.assign(n,0);
    rhs[1] = -2e-22;
    linear.resolve(rhs,stats);
    close(rhs[0],-2);
    close(rhs[1],-2);

    rhs.assign(n,0);
    rhs[1] = 3e-23;
    linear.solve(c,s,0,rhs,stats,x,0);
    close(rhs[0],3);
    close(rhs[1],3);
}

void invalidation(int n) {
    auto c = wire(n);
    NodalLinear linear;
    linear.prepare(c);
    Stats stats;
    Vec x(n),rhs(n);
    System s;
    s.df = {{0,0,1},{0,1,-1},{1,1,1e-22}};
    for (int i=2; i<n; ++i) s.df.push_back({i,i,1});
    auto solve = [&]{ linear.solve(c,s,0,rhs,stats,x,0); };
    auto repeat = [&]{ linear.resolve(rhs,stats); };
    rhs[0] = 1;
    rhs[1] = 1e-22;
    solve();
    close(rhs[0],2);
    close(rhs[1],1);
    // The transformed equations permit rounding x1 to zero when
    // restoring it as 1-1. Its own original row forbids that error.
    rhs[0] = 1;
    rhs[1] = 1e-42;
    fails("E_BACKWARD",rhs,repeat);
    fails("E_LINEAR",rhs,repeat);
    fails("E_BACKWARD",rhs,solve);
    fails("E_LINEAR",rhs,repeat);
    s.df[2].value = 0;
    fails("E_SINGULAR",rhs,solve);
    fails("E_LINEAR",rhs,repeat);
    // Same stamp count, different untrusted coordinates.
    s.df[2] = {1,0,1e-22};
    rhs[0] = 1;
    rhs[1] = 3e-22;
    solve();
    close(rhs[0],3);
    close(rhs[1],2);
    linear.prepare(c);
    fails("E_LINEAR",rhs,repeat);
}
} // namespace

int main() {
    compiled_shunt();
    for (int n : {2,24}) {
        diode(n,false);
        diode(n,true);
        late_singularity(n);
        invalidation(n);
        cancelling_stamps(n);
    }
}
