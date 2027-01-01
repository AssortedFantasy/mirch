#include "meter.hpp"
#include "analysis.hpp"
#include "bipolar.hpp"
#include "error.hpp"
#include "mi.hpp"
#include "mi_experiment.hpp"

#include <cassert>
#include <cmath>
#include <numbers>

using namespace mirch;
using namespace mirch::mi;

namespace {
const char* fixture = "tests/mi_experiment/filter.mi";

Design bind(const string& name) {
    auto p = read_program(fixture, name);
    auto d = elaborate(p);
    bind_experiment(p, d);
    return d;
}

void expect(const Result& r, const char* expected_unit, double value) {
    assert(r.status == "ok" && r.unit == expected_unit);
    assert(std::abs(r.value - value) < 1e-12 * std::max(std::abs(value), 1e-12));
}

Results charge(const Design& d) {
    Stats s;
    Results r;
    assert(exact_rc(d.circuit, r, s));
    return r;
}

// A failed edit must not partly replace a previously bound experiment.
void reject(const Program& p, Design& d, const char* code) {
    try {
        bind_experiment(p,d);
        assert(false);
    } catch (const Error& e) {
        assert(e.code == code);
        assert(string(e.what()).find(fixture) != string::npos);
    }
    assert(d.initial.contains("dut.store"));
    expect(charge(d)[0], "s", 1e-6 * std::log(1.8));
}
} // namespace

int main() {
    auto d = bind("restore");
    const auto warm = charge(d);
    expect(warm.at(0), "s", 1e-6 * std::log(1.8));
    expect(warm.at(1), "V", 0.1);

    auto bad = read_program(fixture, "restore");
    auto& state = bad.top.analyses[0].expr.args[1].expr;
    state.args[0].expr.text = "1mA";
    reject(bad, d, "E_UNIT");
    state.args.clear();
    reject(bad, d, "E_IC");

    auto p = read_program(fixture, "charge");
    auto& q = p.top.queries;
    auto& threshold = q[0].expr.args[0].expr.args[1].expr;
    threshold = {Expr::Kind::Literal, "500mA", threshold.source, {}};
    reject(p, d, "E_UNIT");
    p = read_program(fixture, "charge");
    q[1].expr.args[1].expr.text = "1MHz";
    reject(p, d, "E_UNIT");
    q[1].expr.args[1].expr.text = "6us";
    reject(p, d, "E_WINDOW");
    q[1].expr.args[1].expr.text = "1us";
    q[1].expr.args[0].expr.text = "other.v";
    reject(p, d, "E_PROBE");
    q[1].expr.args[0].expr.text = "step.v";
    q[2].expr.args[0].expr.args[0].expr.text = "drive.n";
    reject(p, d, "E_PROBE");

    bind_experiment(read_program(fixture, "charge"), d);
    assert(d.initial.empty());
    const auto cold = charge(d);
    expect(cold.at(0), "s", 1e-6 * std::log(2.));
    expect(cold.at(1), "V", std::exp(-1.));
    expect(cold.at(2), "A", -1e-3 * std::exp(-1.));
    expect(cold.at(3), "C", -1e-9 * (1 - std::exp(-1.)));
    expect(cold.at(4), "V", 1 - std::exp(-1.));

    Stats stats;
    const auto dc = bind("settled");
    Meter meter(dc.circuit);
    meter.sample(0, op(dc.circuit, stats));
    const auto settled = meter.finish();
    expect(settled.at(0), "V", 1);
    expect(settled.at(1), "A", 0);

    const auto response = ac(bind("response").circuit, stats, false);
    constexpr double pi = std::numbers::pi;
    expect(response.at(0), "V", 1 / std::hypot(1, 2*pi));
    expect(response.at(1), "deg", -std::atan(2*pi) * 180/pi);
    auto tone = read_program(fixture, "response");
    for (const auto& name : {"ac.freq", "tone.freq"})
        assert(bind_program(tone, {{name, "100kHz"}}).circuit.opt.freq == 1e5);
    for (const auto& [edits, code] : vector<std::pair<Overrides,string>>{
             {{{"tone.freq", "1V"}}, "E_UNIT"}, {{{"tone.freq", "0Hz"}}, "E_RANGE"},
             {{{"tone.freq", "1Hz"}, {"ac.freq", "1Hz"}}, "E_OVERRIDE"}}) {
        try {
            bind_program(tone, edits);
            assert(false);
        } catch (const Error& e) { assert(e.code == code); }
    }
    assert(bind_program(tone).circuit.opt.freq == 1e6);
    const auto missing = charge(bind("partial"));
    assert(missing.at(0).status == "no_crossing_in_window");
    expect(missing.at(1), "V", 1);

    // Changing temperature must neither create a second internal base node
    // nor apply temperature scaling to an already adjusted saturation current.
    auto bipolar = [](const string& kelvin) {
        return parse_program("amplifier.mi", R"(net b
drive = V(b, 0, 600mV)
q = NPN(c=0, b=b, e=0, is=1fA, rb=30Ohm, trb1=0.002/1K, tbf2=-0.0001/1K/1K, tlevc=1, tvje=1mV/1K)
dc = op(temperature=)" + kelvin + ")\ncurrent = dc.i(drive.p)");
    };
    auto nominal = bipolar("300.15K");
    auto amp = elaborate(nominal);
    bind_experiment(nominal, amp);
    const auto& circuit = amp.circuit;
    auto device = [&]() { return circuit.devices[amp.devices.at("q")].model.bipolar; };
    auto original = device();
    assert(circuit.nodes == 2 && circuit.devices.size() == 3);
    assert(circuit.queries[0].index == 2);
    bind_experiment(bipolar("350K"), amp);
    assert(device()->is > original->is);
    auto hot = device();
    assert(std::abs(hot->vje - (.75-.001*49.85)) < 1e-14);
    assert(std::abs(hot->bf - 100*(1-.0001*49.85*49.85)) < 1e-12);
    auto contact = [&] { return circuit.devices.back().value; };
    double hot_r = contact();
    assert(std::abs(hot_r - 30*(1+.002*49.85)) < 1e-12);
    for (auto trial : {"410K", "1K"}) {
        try {
            bind_experiment(bipolar(trial), amp);
            assert(false);
        } catch (const Error& e) {
            assert(e.code == "E_RANGE");
        }
        assert(device() == hot && contact() == hot_r);
    }
    bind_experiment(nominal, amp);
    assert(contact() == 30);
    assert(device()->is == original->is && device()->vt == original->vt);
    assert(circuit.nodes == 2 && circuit.devices.size() == 3);
}
