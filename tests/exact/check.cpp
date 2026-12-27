#include "analysis.hpp"
#include <algorithm>

#include <cassert>
#include <cmath>

using namespace mirch;

static Device part(Kind kind, int p, int n, double value, double ic = 0) {
    Device d;
    d.kind = kind;
    d.pin = {p,n,-1,-1};
    d.value = value;
    d.ic = ic;
    return d;
}
static Query probe(int index, Metric metric, double level = 0, int negative = -1) {
    Query q;
    q.index = index;
    q.negative = negative;
    q.current = index == 3;
    q.metric = metric;
    q.level = level;
    q.at = 1e-6;
    q.to = 100e-6;
    return q;
}
static void expect(const Result& r, double x) {
    assert(r.status == "ok" && std::abs(r.value-x) <= std::abs(x)*1e-13);
}
static void absent(const Result& r) {
    assert(r.status == "no_crossing_in_window");
}

int main() {
    Circuit c;
    c.nodes = 3;
    c.names = {"in", "a", "b", "V1"};
    c.opt.analysis = Analysis::Tran;
    c.opt.given = true;
    c.opt.stop = 100e-6;
    c.devices = {
        part(Kind::R, 1, 0, 1e3), part(Kind::R, 0, 2, 2e3),
        part(Kind::C, 1, -1, 5e-10), part(Kind::C, -1, 1, 5e-10),
        part(Kind::C, 2, -1, 1e-9), part(Kind::V, 0, -1, 1)
    };
    c.devices.back().branch = 3;
    c.queries = {
        probe(1, Metric::Value), probe(2, Metric::Rise, .5), probe(3, Metric::Value),
        probe(1, Metric::Max, 0, 2), probe(2, Metric::Min, 0, 1),
        probe(1, Metric::Rise, .1875, 2), probe(1, Metric::Fall, .1875, 2),
        probe(1, Metric::Rise, .26, 2), probe(3, Metric::Integral), probe(3, Metric::Rise, -.0005),
        probe(1, Metric::Rise, 1), probe(1, Metric::Rise, 0), probe(1, Metric::Rise, .5),
        probe(1, Metric::Integral), probe(3, Metric::Rise, 0)
    };
    c.queries[12].count = 2;
    c.queries[13].to = 1e-20;
    Results r;
    Stats stats;
    auto evaluate = [&] {
        assert(exact_rc(c,r,stats) && r.size() == c.queries.size());
        assert(stats.steps == 0 && stats.method == "exact-rc");
    };
    evaluate();
    expect(r[0],1-std::exp(-1.));
    expect(r[1],2e-6*std::log(2.));
    expect(r[2],-.001*std::exp(-1.)-.0005*std::exp(-.5));
    expect(r[3],.25);
    expect(r[4],-.25);
    // v(a)-v(b) = z - z^2 with z = exp(-t / 2us).
    expect(r[5],-2e-6*std::log(.75));
    expect(r[6],-2e-6*std::log(.25));
    absent(r[7]);
    expect(r[8],-2e-9);
    assert(r[8].unit == "C");
    expect(r[9],2e-6*std::log(2.));
    absent(r[10]);
    absent(r[11]);
    absent(r[12]);
    expect(r[13],5e-35);
    absent(r[14]);
    c.queries[1].from = c.queries[1].to = r[1].value;
    c.queries[3].from = 2e-6;
    c.queries[5].from = 1e-6;
    evaluate();
    expect(r[1],2e-6*std::log(2.));
    expect(r[3],std::exp(-1.)-std::exp(-2.));
    absent(r[5]);

    // Reverse the source, add DC paths and discharge a precharged branch.
    c.devices.back().pin = {-1,0,-1,-1};
    c.devices.back().value = -1;
    c.devices[2].ic = 2;
    c.devices[3].ic = -2;
    c.devices.emplace_back(part(Kind::I, 0, 2, 1e-3));
    c.devices.emplace_back(part(Kind::R, 0, -1, 2e3));
    c.queries = {probe(1, Metric::Fall, 1.5), probe(3, Metric::Value),
                 probe(2, Metric::Value), probe(3, Metric::Max)};
    evaluate();
    expect(r[0],1e-6*std::log(2.));
    expect(r[1],.0005 - .001*std::exp(-1.) + .0015*std::exp(-.5));
    expect(r[2],3*(1-std::exp(-.5)));
    expect(r[3],.0005 + .001*.75*.75);

    c.opt.given = false;
    evaluate();
    absent(r[0]);
    expect(r[1],.0005);
    expect(r[2],3);
    c.opt.given = true;
    const double previous = r[1].value;
    auto unsupported = [&] {
        stats.method = "untouched";
        assert(!exact_rc(c,r,stats));
        assert(stats.method == "untouched" && r[1].value == previous);
    };
    c.devices[3].ic = 2;
    unsupported();
    c.devices[3].ic = -2;
    for (auto d : {part(Kind::R,1,2,2e3), part(Kind::C,1,2,5e-10),
                   part(Kind::V,0,-1,1), part(Kind::L,1,-1,1e-9), part(Kind::D,1,0,0)}) {
        c.devices.push_back(d);
        unsupported();
        c.devices.pop_back();
    }
    c.devices[5].source.wave = Wave::Pulse;
    unsupported();

    // A fixed current flows through a clamp without changing its voltage.
    c.devices = {
        part(Kind::R, 0, 1, 1e3), part(Kind::R, 2, -1, 1e3),
        part(Kind::I, 0, -1, 1e-3), part(Kind::V, 0, -1, 1)
    };
    c.devices.back().branch = 3;
    c.queries = {probe(0, Metric::Value), probe(1, Metric::Value),
                 probe(2, Metric::Value), probe(3, Metric::Value)};
    evaluate();
    expect(r[0],1);
    expect(r[1],1);
    expect(r[2],0);
    expect(r[3],-.001);

    // Near-shorts can carry an ampere through a sub-ulp voltage drop.
    c.devices = {
        part(Kind::R, 0, 1, 1e-20), part(Kind::R, 1, -1, 1),
        part(Kind::R, 0, 2, 1e20), part(Kind::R, 2, -1, 1),
        part(Kind::V, 0, -1, 1)
    };
    c.devices.back().branch = 3;
    c.queries = {probe(1, Metric::Value, 0, 0), probe(2, Metric::Value), probe(3, Metric::Value)};
    for (int order = 0; order < 2; ++order) {
        evaluate();
        expect(r[0],-1e-20);
        expect(r[1],1e-20);
        expect(r[2],-1);
        std::reverse(c.devices.begin(), c.devices.end());
    }

    // A second query used to force every probe onto the time grid.
    // For z = exp(-t/6us), the supply current in mA is
    // -z^2*(z^4 - z/2 + 1/3). The bracket's minimum is 7/48.
    c = {};
    c.opt.analysis = Analysis::Tran;
    c.opt.given = true;
    c.opt.stop = 1e-3;
    c.nodes = 5;
    c.names.resize(6);
    c.devices = {
        part(Kind::V,0,-1,1), part(Kind::R,0,1,1e3), part(Kind::C,1,-1,1e-9),
        part(Kind::R,0,2,2e3), part(Kind::C,2,-1,1e-9,2),
        part(Kind::R,0,3,3e3), part(Kind::C,3,-1,1e-9), part(Kind::R,0,4,4e3)
    };
    c.devices.front().branch = 5;
    Query rail = probe(1,Metric::Rise,1);
    rail.to = c.opt.stop;
    Query supply = rail;
    supply.index = 5;
    supply.current = true;
    supply.level = 0;
    c.queries = {rail, supply};
    evaluate();
    absent(r[0]);
    absent(r[1]);
    c.devices[4].ic = 3;
    c.queries.push_back(supply);
    c.queries.back().metric = Metric::Fall;
    evaluate();
    absent(r[0]);
    for (int i : {1,2}) {
        double z = std::exp(-r[i].value/6e-6);
        assert(r[i].status == "ok" && std::abs(z*z*z*z-z+1./3) < 1e-13);
    }
    assert(r[1].value < r[2].value);

    c.nodes = 130;
    c.names.resize(131);
    c.devices.resize(1);
    c.devices.front().branch = 130;
    for (int j = 1; j <= 129; ++j) {
        c.devices.push_back(part(Kind::R,0,j,j*1e3));
        c.devices.push_back(part(Kind::C,j,-1,1e-9,j%2 ? 0 : 2));
    }
    supply.index = 130;
    c.queries = {rail,supply,supply};
    c.queries.back().metric = Metric::Min;
    evaluate();
    absent(r[0]);
    assert(r[1].status == "uncertain_crossing");
    assert(r[2].status == "uncertain_extremum");

    // Mixed signs beyond the search budget can still be provably monotone.
    for (int j = 2; j <= 128; j += 2) c.devices[2*j].ic = 1.01;
    evaluate();
    absent(r[0]);
    absent(r[1]);
    assert(r[2].status == "ok" && r[2].value < 0);
}
