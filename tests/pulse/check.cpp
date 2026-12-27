#include "mirch.hpp"

#include <cassert>
#include <cmath>

using namespace mirch;
namespace mirch { bool rc_pulse(const Circuit&, Results&, Stats&); }

int main() {
    Circuit c = parse("tests/pulse/billion.cir");
    Results r;
    Stats stats;
    auto evaluate = [&] {
        assert(rc_pulse(c,r,stats) && stats.steps == 0 && stats.method == "pulse-rc");
    };
    auto expect = [&](int i, double target, double tolerance) {
        assert(r[i].status == "ok" && std::abs(r[i].value-target) <= tolerance);
    };
    evaluate();

    // In units of tau, x(1) = 1/e + x(0)/e. Symmetry over the two
    // half-cycles gives the limiting state from x(5) = 1 - x(0).
    const double z = std::exp(-1.);
    const double x = (1-z)*std::exp(-4.)/(1+std::exp(-5.));
    const double rise = 1+std::log(2*(1-z-z*x));
    expect(0,1e-9*(1+std::log(2*(1-z))),1e-22);
    expect(1,10-1e-8+rise*1e-9,3e-15);
    expect(2,10-1e-8+(rise+5)*1e-9,3e-15);
    expect(3,0,0);
    expect(4,1-std::log1p(x),1e-13);
    expect(5,5,1e-14);
    expect(6,5-x*1e-9,1e-14);
    expect(7,-x*1e-12,1e-25);
    expect(8,x,1e-13);

    c.queries[0].from = c.queries[0].to = r[1].value;
    c.queries[1].count++;
    c.queries[2].level = 0;
    evaluate();
    expect(0,10-1e-8+rise*1e-9,3e-15);
    assert(r[1].status == "no_crossing_in_window");
    assert(r[2].status == "no_crossing_in_window");

    // Begin above the high rail. The first falling crossing occurs
    // during the delay, well before the first rising command.
    c.opt.given = true;
    c.devices[0].source.args[2] = 5e-9;
    c.devices[2].ic = 2;
    c.queries[2].level = 1;
    c.queries[2].count = 1;
    evaluate();
    expect(2,1e-9*std::log(2.),1e-22);
    expect(4,2,0);
    // The output has rounded to 1 V during this long hold, but a
    // finite exponential never reaches its asymptote. Current reverses
    // at the following input ramp. A direct voltage subtraction gives
    // a spurious zero-current event around 45 ns.
    c.opt.given = false;
    c.opt.stop = 2e-6;
    c.devices[0].source.args = {0,1,0,1e-9,1e-9,1e-6,3e-6};
    Query current = c.queries[7];
    current.metric = Metric::Rise;
    current.to = c.opt.stop;
    c.queries = {current};
    evaluate();
    expect(0,1.001e-6,1e-20);
    c.queries[0].to = 1e-6;
    evaluate();
    assert(r[0].status == "no_crossing_in_window");

    c.opt.stop = 1e9;
    assert(!rc_pulse(c,r,stats)); // insufficient representable time resolution
    c.opt.stop = 10;
    c.devices[2].pin[1] = c.devices[0].pin[0];
    assert(!rc_pulse(c,r,stats)); // capacitor to moving rail
}
