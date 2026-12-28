#include "meter.hpp"
#include "probe.hpp"
#include <cassert>
#include <cmath>

using namespace mirch;

int main() {
    Circuit c;
    c.nodes = 1;
    c.names = {"pad"};
    c.opt.analysis = Analysis::Tran;
    c.opt.stop = 1;
    auto& d = c.devices.emplace_back();
    d.kind = Kind::D;
    d.pin[0] = 0;
    auto& driver = c.devices.emplace_back();
    driver.kind = Kind::I;
    driver.pin[0] = 0;
    driver.value = .001;
    auto add = [&](Metric metric, int instance = 0) -> Query& {
        auto& q = c.queries.emplace_back();
        q.metric = metric;
        q.to = 1;
        q.level = .001;
        assert(bind_current(q,c,instance,c.opt.analysis));
        return q;
    };
    add(Metric::Value).at = .5;
    add(Metric::Integral);
    add(Metric::Rise);
    add(Metric::Max).to = .5;
    add(Metric::Value,1).at = .5;
    add(Metric::Integral,1);
    add(Metric::Max);

    // At a one-sided discontinuity the point sees the arriving value.
    // The zero-width jump adds no area, and both limits are available.
    Meter resolved(c);
    resolved.sample(0,{0});
    resolved.sample(.5,{0});
    resolved.jump(.5,{.7});
    resolved.sample(1,{.7});
    auto r = resolved.finish();
    for (const auto& item : r) assert(item.status == "ok");
    assert(r[0].value == 0 && r[3].value == 0);
    assert(r[2].value == .5 && r[6].extremum_at == .5);
    assert(r[6].value > .001 && r[1].value == .5*r[6].value);

    // An unresolved node interval carries over to the diode's current,
    // while the current source on that same node remains observable.
    Meter unknown(c);
    unknown.sample(0,{0});
    unknown.unresolved(1,{.7});
    unknown.sample(1,{.7});
    r = unknown.finish();
    for (int i : {0,1,3}) assert(r[i].status == "unresolved_jump");
    assert(r[2].status == "uncertain_crossing");
    for (int i : {4,5}) assert(r[i].status == "ok" && r[i].value == .001);
    assert(r[6].status == "ok" && r[6].extremum_at == 1);

    // A jump down at the window start can be followed by an exact
    // return. The earlier left limit still owns the maximum.
    c.queries.clear();
    add(Metric::Max).from = .5;
    Meter tied(c);
    tied.sample(0,{0});
    tied.sample(.5,{.7});
    tied.jump(.5,{0});
    tied.sample(1,{.7});
    r = tied.finish();
    assert(r[0].extremum_at == .5 && r[0].sampling[0].end == .5);

    // Tiny symmetric ramps have a nonzero rectified current even when
    // opposite endpoint values would cancel in a trapezoid.
    c.queries.clear();
    add(Metric::Integral);
    Meter tiny(c);
    tiny.sample(0,{-1e-12});
    tiny.sample(1,{1e-12});
    const double vt = 1.380649e-23/1.602176634e-19*300.15;
    const double expected = 1e-14*std::pow(1e-12/vt,2)/6;
    assert(std::abs(tiny.finish()[0].value/expected-1) < 1e-12);

    // A reverse sweep wider than the exponential range. The sampled
    // current rounds to -IS but no finite bias can reach that level.
    add(Metric::Fall).level = -1e-14;
    add(Metric::Fall).level = -.5e-14;
    c.opt.atol = 1e-16;
    Meter reverse(c);
    reverse.sample(0,{0});
    reverse.sample(1,{-32});
    r = reverse.finish();
    assert(std::abs(r[0].value/1e-14-(vt/32-1)) < 1e-14);
    assert(r[1].status == "no_crossing_in_window");
    assert(r[2].status == "ok" && std::abs(r[2].value-vt*std::log(2.)/32) < 1e-15);

    // An unresolved point current needs no interpolation for an
    // integral spanning the entire step. A cut through its voltage does.
    c.queries.clear();
    c.devices[0].kind = Kind::C;
    c.devices[0].value = 1e-6;
    add(Metric::Value).at = .5;
    add(Metric::Integral);
    add(Metric::Integral).to = .5;
    Meter storage(c);
    storage.sample(0,{0});
    storage.unresolved(1,{.7});
    storage.sample(1,{.7});
    r = storage.finish();
    assert(r[0].status == "unresolved_jump" && r[2].status == "unresolved_jump");
    assert(r[1].status == "ok" && r[1].value == 1e-6*.7);
}
