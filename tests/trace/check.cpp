#include "simulate.hpp"
#include <cassert>
#include <cmath>

using namespace mirch;

int main() {
    auto c = parse("tests/power/driver.cir");
    Request req;
    double previous = -1;
    req.trace_sink = [&](double t, const Vec& row) {
        assert(t > previous && int(row.size()) == c.size());
        assert(std::abs(row[0]-3) < 1e-12);
        assert(std::abs(row[1]-(2+2e6*t)) < 1e-12);
        previous = t;
    };
    RunStats full;
    auto original = simulate(c,req,full);
    assert(previous == c.opt.stop);

    // Return power samples in the caller's order even though the named
    // scalar observations are energies. Retain the endpoint of the window.
    assert(c.queries[3].name == "heat" && c.queries[2].name == "work");
    req.trace_probes = {3,2};
    req.trace_from = c.opt.stop/2;
    previous = -1;
    req.trace_sink = [&](double t, const Vec& row) {
        assert(t > previous && t >= req.trace_from && row.size() == 2);
        double voltage = 2e6*t-1;
        assert(std::abs(row[0]-voltage*voltage/1000) < 1e-15);
        assert(std::abs(row[0]+row[1]) < 1e-15);
        previous = t;
    };
    RunStats filtered;
    auto windowed = simulate(c,req,filtered);
    assert(previous == c.opt.stop && filtered.steps == full.steps);
    assert(windowed[3].value == original[3].value);

    req.trace_sink = [](double, const Vec&) { throw Error("E_STOP","Callback stopped."); };
    try {
        RunStats stats;
        simulate(c,req,stats);
        assert(false);
    } catch (const Error& e) {
        assert(e.code == "E_STOP");
    }
}
