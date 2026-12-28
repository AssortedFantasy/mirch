#include "error.hpp"
#include "meter.hpp"
#include <cmath>
#include <iostream>

using namespace mirch;

namespace {
void require(bool pass, const char* message) {
    if (!pass) throw std::runtime_error(message);
}

void rejects(const char* code, auto action) {
    try {
        action();
    } catch (const Error& e) {
        if (e.code == code) return;
        throw;
    }
    throw std::runtime_error(string("Expected diagnostic ") + code);
}

void strobes() {
    Circuit c;
    c.opt.analysis = Analysis::Tran;
    c.opt.stop = 2;
    for (double t : {2., 1., 0., .75, 1.25, 1., 1.75, .5}) {
        Query q;
        q.at = t;
        q.index = 0;
        q.negative = 1;
        c.queries.push_back(q);
    }
    c.queries.back().negative = -1;
    Meter meter(c,nullptr,{6});
    meter.sample(0,{2,1});
    meter.sample(1,{6,3});
    require(meter.signals()[6] == 3, "a selected strobe must still trace at every step");
    meter.jump(1,{10,3});
    meter.sample(2,{15,4});
    auto result = meter.finish();
    Vec want{11,3,1,2.5,8,3,10,4};
    for (size_t i=0; i<want.size(); ++i)
        require(result[i].value == want[i], "unordered point samples at a corner");
    require(result[1].sampling[0].begin == 0 && result[4].sampling[0].begin == 1,
            "one-sided interpolation interval");
}

void windows() {
    Circuit c;
    c.names = {"p", "n", "I"};
    c.nodes = 2;
    c.opt.stop = 6;
    c.opt.analysis = Analysis::Tran;
    auto probe = [&](Metric metric, double a = 0, double b = 6, int count = 1) {
        Query q;
        q.metric = metric;
        q.from = q.at = a;
        q.to = b;
        q.level = 1;
        q.count = count;
        q.index = 0;
        q.negative = 1;
        c.queries.push_back(q);
    };
    probe(Metric::Value, .5);
    probe(Metric::Rise, 1, 1);       // singleton window, exact knot
    probe(Metric::Rise, 0, 1);       // right boundary
    probe(Metric::Rise, 1, 4);       // left boundary
    probe(Metric::Rise, 1.5, 4);     // starts on threshold plateau
    probe(Metric::Rise, 0, 6, 2);    // no double count on leaving plateau
    probe(Metric::Rise, 2, 6, 2);    // first rise precedes window
    probe(Metric::Fall, 3.5, 3.5);   // singleton window, interpolated
    probe(Metric::Max, .5, 2.75);
    probe(Metric::Min, .5, 2.75);
    probe(Metric::Integral, .5, 2.75);
    probe(Metric::Integral, 2.5, 2.5);
    probe(Metric::Integral, .5, 2.75);
    c.queries.back().index = 2;
    c.queries.back().negative = -1;
    c.queries.back().current = true;
    Meter m(c);
    // Differential voltage 0, 1, 1, 2, 0, 2 at times 0, 1, 2, 3, 4, 6.
    for (auto [t, v] : vector<std::pair<double,double>>{
            {0,0}, {1,1}, {2,1}, {3,2}, {4,0}, {6,2}})
        m.sample(t, {10 + t + v, 10 + t, -v});
    Results r = m.finish();
    require(r[0].value == .5 && r[0].unit == "V", "differential sample");
    for (int i : {1,2,3}) require(r[i].value == 1 && r[i].unit == "s", "closed knot hit");
    for (int i : {4,6}) require(r[i].status == "no_crossing_in_window", "missing edge");
    require(r[5].value == 5 && r[5].status == "ok", "second rise");
    require(r[7].value == 3.5, "fall singleton");
    require(r[8].value == 1.75 && r[9].value == .5, "clipped extrema");
    require(r[10].value == 2.40625 && r[10].unit == "V*s", "clipped integral");
    require(r[11].value == 0, "zero-duration integral");
    require(r[12].value == -2.40625 && r[12].unit == "C", "charge polarity");

    Meter partial(c);
    rejects("E_TRACE", [&] { partial.sample(.5, {0,0,0}); });
    partial.sample(0, {0,0,0});
    rejects("E_TRACE", [&] { partial.sample(0, {1,0,0}); });
    rejects("E_TRACE", [&] { partial.finish(); });
    rejects("E_TRACE", [&] { partial.sample(1, {infinity,0,0}); });
}

void unresolved_windows() {
    Circuit c;
    c.nodes = 2;
    c.opt.stop = 1;
    c.opt.analysis = Analysis::Tran;
    auto probe = [&](Metric metric, double a, double b) {
        auto& q = c.queries.emplace_back();
        q.metric = metric;
        q.index = 0;
        q.negative = 1;
        q.from = a;
        q.to = b;
    };
    probe(Metric::Min, 0, .5);
    probe(Metric::Max, .5, 1);
    probe(Metric::Max, 0, 1);
    probe(Metric::Integral, .5, .5);
    probe(Metric::Integral, .5, 1);
    probe(Metric::Integral, 0, 1);
    probe(Metric::Integral, 0, 1);
    c.queries.back().negative = -1;
    for (bool stages : {false, true}) {
        Meter m(c);
        m.sample(0, {1,1});
        m.unresolved(1, {0,-2}, stages ? Vec{1,-1} : Vec{});
        m.sample(1, {1,-1});
        auto r = m.finish();
        for (int i : {0,1,4}) require(r[i].status == "unresolved_jump", "clipped jump");
        require(r[2].status == "ok" && r[2].value == 2, "complete sampled peak");
        require(r[3].status == "ok" && r[3].value == 0, "zero width");
        if (stages)
            require(r[5].status == "ok" && r[5].value == 2 && r[5].jump_quadratures == 1,
                    "stage mean for a differential voltage");
        else require(r[5].status == "unresolved_jump", "missing stage data");
        require(r[6].status == "ok" && r[6].value == 1 && !r[6].jump_quadratures,
                "unaffected channel");
    }
}

void balance() {
    Circuit c;
    c.names = {"I"};
    c.queries.resize(1);
    auto& q = c.queries[0];
    q.index = 0;
    q.current = true;
    Meter op(c);
    op.sample(0, {-10});
    require(op.finish()[0].value == -10 && op.finish()[0].unit == "A", "op current");
    q.metric = Metric::Phase;
    require(unit(q) == "deg", "AC phase unit");
    q.metric = Metric::Integral;
    c.opt.analysis = Analysis::Tran;
    q.to = c.opt.stop = 6;
    Meter m(c);
    double t = 0;
    for (double i : {0., 2e18, 0., 2., 0., -2e18, 0.}) m.sample(t++, {i});
    require(m.finish()[0].value == 2, "charge cancellation");
    q.metric = Metric::Rise;
    q.level = 0;
    Meter edge(c);
    edge.sample(0, {0});
    edge.sample(6, {2});
    require(edge.finish()[0].status == "no_crossing_in_window", "t=0 is baseline");
}

void contacts() {
    Circuit c;
    c.nodes = 1;
    c.opt.stop = 5;
    c.opt.analysis = Analysis::Tran;
    c.opt.atol = 1e-6;
    auto& q = c.queries.emplace_back();
    q.index = 0;
    q.metric = Metric::Fall;
    q.to = 1;
    // The evidence for the hit can arrive outside the window. Keep the
    // original event time, including the plateau's first sample.
    auto trace = [&](double evidence) {
        Meter m(c);
        double t = 0;
        for (double x : {1e-7, 0., 0., evidence, 1., -1.}) m.sample(t++, {x});
        return m.finish()[0];
    };
    auto clean = trace(-1.);
    require(clean.status == "ok" && clean.value == 1, "late evidence for a resolved edge");
    require(clean.sampling[0].end == 1 && clean.confirmed_at == 3, "time of confirmation");
    auto reversal = trace(-1e-7);
    require(reversal.status == "uncertain_crossing" && reversal.confirmed_at < 0,
            "unresolved small reversal");
    Meter jump(c);
    jump.sample(0, {1e-7});
    jump.sample(1, {1e-7});
    jump.jump(1, {0});
    jump.sample(5, {0});
    require(jump.finish()[0].confirmed_at == 1, "right limit at the corner");
    q.to = 5;
    q.count = 2;
    require(trace(-1e-7).status == "uncertain_crossing", "uncertain ordinal");
    auto second = trace(-1.);
    require(second.value == 4.5 && second.confirmed_at == 5, "second resolved fall");
}

void sources() {
    Source dc;
    require(dc.at(1, -1) == -1 && dc.next(1) == infinity, "DC source");
    Source pwl{Wave::PWL, {0, 5, 1, -1, 3, 1}};
    require(pwl.at(.5, 0) == 2 && pwl.at(1, 0) == -1 && pwl.at(2, 0) == 0 &&
            pwl.at(10, 0) == 1, "piecewise linear values");
    require(pwl.next(0) == 1 && pwl.next(.5) == 1 && pwl.next(1) == 3 &&
            pwl.next(3) == infinity, "piecewise linear knots");
    Source pulse{Wave::Pulse, {-1, 1, 2, 2, 4, 1, 10}};
    for (auto [t, v] : vector<std::pair<double,double>>{
            {0,-1}, {2,-1}, {3,0}, {4,1}, {5,1}, {6,.5}, {9,-1}, {13,0}})
        require(pulse.at(t, 0) == v, "PULSE shape");

    Source tri{Wave::Pulse, {0, 1, 0, .1, .2, 0, .3}};
    double t = 0;
    for (int i = 0; i < 10000; ++i) {
        require(tri.at(t, 0) == 0, "triangle trough");
        t = tri.next(t);
        require(tri.at(t, 0) == 1, "triangle peak");
        t = tri.next(t);
    }
    require(t == 3000., "triangle phase drift");

    // Tiny edges after many periods. Check taps from either side of each
    // rounded breakpoint, including the wrap back to the next cycle.
    Source fast{Wave::Pulse, {0, 1, 1.14e-9, 3e-12, 7e-12, 2.8e-10, 2.1e-9}};
    for (double n : {0., 5., 1e6, 1e9, 1e12}) {
        t = 1.14e-9 + (n - .25) * 2.1e-9;
        for (double target : {0., 1., 1., 0., 0.}) {
            double next = fast.next(t);
            require(next > t && fast.at(next, 1) == target, "scheduled PULSE edge");
            require(fast.next(std::nextafter(next, t)) == next, "ulp before PULSE edge");
            require(fast.next(next) > next, "strictly increasing PULSE edges");
            t = next;
        }
        require(std::abs(t - (1.14e-9 + (n + 1) * 2.1e-9)) <= 4e-16 * t,
                "absolute PULSE phase");
    }
    Source tiny{Wave::Pulse, {0, 1, 1, 1e-60, .2, .3, 1}};
    rejects("E_TIME_RESOLUTION", [&] { tiny.next(1); });
}
} // namespace

int main() {
    try {
        strobes();
        windows();
        unresolved_windows();
        balance();
        contacts();
        sources();
    } catch (const std::exception& e) {
        std::cerr << "meter: " << e.what() << '\n';
        return 1;
    }
}
