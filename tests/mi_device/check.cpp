// Exercise the component binder directly and through the full reader.
#include "analysis.hpp"
#include "error.hpp"
#include "mi_experiment.hpp"
#include "simulate.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>

using namespace mirch;
using namespace mirch::mi;

namespace {
SourceSpan at(size_t line) { return {"api.mi", line, 1}; }

Expr lit(string text, int line = 1) { return {Expr::Kind::Literal, text, at(line), {}}; }
Expr ref(string name, int line = 1) { return {Expr::Kind::Name, name, at(line), {}}; }
Arg arg(Expr value, string key = {}) { return {key, value, value.source}; }

Program dividers() {
    Program p;
    Component cell;
    cell.name = "Divider";
    cell.source = at(1);
    cell.ports = {{"high", at(1)}, {"low", at(1)}};
    cell.nets = {{"mid", at(2)}};
    cell.parameters = {{"upper", lit("1kOhm"), at(1)}};
    cell.params = {{"local", ref("upper", 3), at(3)}};
    cell.instances = {
        {"load", 1, "R", {arg(ref("high")), arg(ref("mid")), arg(ref("local", 4))}, at(4)},
        {"bottom", 1, "R", {arg(ref("mid")), arg(ref("low")), arg(lit("1kOhm"))}, at(5)}
    };
    p.components.push_back(cell);
    p.top.params = {{"nominal", lit("2kOhm", 7), at(7)}};
    p.top.nets = {{"rail", at(8)}};
    p.top.instances = {
        {"drive", 1, "V", {arg(ref("rail")), arg(lit("0")), arg(lit("1V"))}, at(9)},
        {"bank", 3, "Divider", {arg(lit("0"), "low"), arg(ref("nominal", 10), "upper"),
                                 arg(ref("rail"), "high")}, at(10), true}
    };
    return p;
}

void reject(Program p, const Overrides& edits, const string& expected) {
    try {
        elaborate(p, edits);
    } catch (const Error& e) {
        assert(e.code == expected);
        assert(string(e.what()).find(':') != string::npos);
        return;
    }
    throw std::runtime_error("expected " + expected);
}

void identity() {
    auto p = dividers();
    auto original = elaborate(p);
    auto d = elaborate(p, {{"bank[1].upper", "3kOhm"}});
    assert(d.occurrences.size() == 10);
    assert(d.circuit.nodes == 4 && d.circuit.devices.size() == 7);
    assert(d.nodes.at("bank[0].high") == d.nodes.at("drive.p"));
    assert(d.nodes.at("bank[1].low") == -1);
    assert(d.nodes.at("bank[1].mid") == d.nodes.at("bank[1].load.n"));
    assert(d.nodes.at("bank[0].mid") != d.nodes.at("bank[2].mid"));

    auto& use = d.occurrences.at("bank[1]");
    assert(use.source.line == 10 && use.definition->line == 1);
    assert(use.terminals[0].name == "high" && use.terminals[0].net == "rail");
    auto& edited = d.parameters.at("bank[1].upper");
    assert(edited.overridden && edited.source.file == "<override>" && edited.declaration.line == 1);
    assert(edited.dependencies.empty());
    auto& regular = d.parameters.at("bank[2].upper");
    assert(!regular.overridden && regular.source.line == 10);
    assert(regular.dependencies == vector<string>{"nominal"});
    assert(d.parameters.at("bank[1].load.value").dependencies == vector<string>{"bank[1].local"});
    assert(d.parameters.at("bank[1].local").dependencies == vector<string>{"bank[1].upper"});
    assert(original.parameters.at("bank[1].upper").value.value == 2000);

    Stats stats;
    auto solution = op(d.circuit, stats);
    for (int i : {0, 1, 2}) {
        auto path = "bank[" + std::to_string(i) + "].mid";
        assert(std::abs(solution[d.nodes.at(path)] - (i == 1 ? 0.25 : 1./3)) < 1e-14);
    }
    assert(std::abs(solution.back() + 2./3000 + 1./4000) < 1e-17);
    auto override = elaborate(p, {{"nominal", "7kOhm"}, {"bank[1].upper", "2kOhm"},
                                  {"bank[1].load.value", "9kOhm"}});
    assert(override.parameters.at("bank[0].load.value").value.value == 7000);
    assert(override.parameters.at("bank[1].load.value").value.value == 9000);
    std::reverse(p.top.instances.begin(), p.top.instances.end());
    p.top.instances[0].count = 1;
    auto moved = elaborate(p);
    assert(moved.devices.at("bank[0].load") != original.devices.at("bank[0].load"));
    assert(moved.occurrences.at("bank[0].load").source.line == 4);
    assert(moved.occurrences.at("bank[0]").array_count == 1);
    assert(moved.occurrences.at("drive").array_count == 0);
    assert(!moved.occurrences.contains("bank.load"));
}

void failures() {
    auto p = dividers();
    for (auto key : {"bank", "bank.upper", "bank[3]", "bank[3].upper"}) {
        try {
            elaborate(p, {{key, "3kOhm"}});
            throw std::runtime_error("unspecified or out-of-range array index accepted");
        } catch (const Error& e) {
            auto msg = string(e.what());
            assert(e.code == "E_OVERRIDE");
            assert(msg.find("bank requires an explicit index from 0 to 2 (declared at api.mi:10:1)") != string::npos);
            assert(msg.find("nominal") == string::npos);
        }
    }
    reject(p, {{"bank[1].upper", "3pF"}}, "E_UNIT");
    reject(p, {{"bank[0].upper", "-1Ohm"}}, "E_RANGE");
    p.top.instances[1].args.front().expr = lit("0V");
    reject(p, {}, "E_NET");
    p = dividers();
    p.top.instances[0].args.front().expr = ref("bank[1].mid");
    reject(p, {}, "E_NET");
    p = dividers();
    p.components[0].instances[0].args[2] = arg(ref("nominal"));
    p.components[0].instances[1].constructor = "Divider";
    reject(p, {}, "E_COMPONENT");
    p = dividers();
    p.components[0].params[0].expr = ref("local");
    reject(p, {}, "E_PARAM");
    p = dividers();
    p.top.instances[1].args.front().key.clear();
    reject(p, {}, "E_BIND");
    p = dividers();
    p.top.instances[1].count = 1000000000;
    reject(p, {}, "E_RANGE");
}

// Each top-level chain reuses the whole preceding chain. Traversal order
// changes which expansions are cached, but must never change validity.
void nesting() {
    Program p;
    for (int i = 0; i < 65; ++i) {
        Component def;
        def.name = "Stage" + std::to_string(i);
        def.source = at(i+1);
        if (i == 0) {
            def.instances = {{"load", 1, "R", {arg(lit("0")), arg(lit("0")),
                                               arg(lit("1kOhm"))}, def.source}};
        } else {
            def.instances = {{"child", 1, p.components.back().name, {}, def.source}};
        }
        p.components.push_back(def);
        p.top.instances.push_back({"top" + std::to_string(i), 1, def.name, {}, def.source});
        if (i == 63) assert(elaborate(p).devices.size() == 64);
    }
    reject(p, {}, "E_COMPONENT");
    std::reverse(p.top.instances.begin(), p.top.instances.end());
    reject(p, {}, "E_COMPONENT");
}

void scopes() {
    auto p = dividers();
    p.experiment = "selected";
    p.shared_nets = 1;
    p.shared_instances = 1;
    // Only this experiment defines nominal. It can explicitly pass the
    // parameter, but the shared definition cannot capture that local name.
    auto d = elaborate(p);
    assert(d.parameters.at("bank[1].upper").value.value == 2000);
    p.components[0].instances[1].args[2] = arg(ref("nominal"));
    reject(p, {}, "E_PARAM");
    p.shared_params = 1;
    auto shared = elaborate(p);
    assert(shared.parameters.at("bank[1].bottom.value").value.value == 2000);
}

void fixed_model() {
    Program p;
    p.top.nets = {{"d", at(1)}, {"g", at(1)}};
    p.top.instances = {
        {"pull", 2, "MOS", {arg(ref("d"), "d"), arg(ref("g"), "g"), arg(lit("0"), "s"),
          arg(lit("0"), "b"), arg(ref("fet"), "model"), arg(lit("1um"), "w"),
          arg(lit("180nm"), "l")}, at(2), true},
        {"fet", 1, "NMOS", {arg(lit("0.4V"), "vto"), arg(lit("200[uA/V^2]"), "kp"),
          arg(lit(".04[1/V]"), "lambda")}, at(3)}
    };
    auto d = elaborate(p, {{"pull[1].w", "2um"}, {"fet.vto", "450mV"}});
    assert(d.occurrences.at("pull[0]").model == "fet");
    assert(d.occurrences.at("pull[1]").definition->line == 3);
    assert(d.circuit.devices[0].model.vto == .45 && d.circuit.devices[1].model.vto == .45);
    assert(d.circuit.devices[0].w == 1e-6 && d.circuit.devices[1].w == 2e-6);
    reject(p, {{"fet.kp", "200uA"}}, "E_UNIT");
    reject(p, {{"pull[0].w", "1uF"}}, "E_UNIT");
}
// The initially overcharged cell delivers current to the other two. An
// optimizer that aliases all three states gets both the ordering and total
// charge wrong, even if it preserves all the parameter values.
void stored_charge() {
    auto p = read_program("tests/mi_device/states.mi", "restore");
    try {
        elaborate(p, {{"bank[1].store.c", "2nF"}});
        throw std::runtime_error("unknown capacitor field accepted");
    } catch (const Error& e) {
        auto msg = string(e.what());
        assert(e.code == "E_OVERRIDE" && msg.find("bank[1].store.value (F)") != string::npos);
        assert(msg.find("bank[0]") == string::npos && msg.find("capacity") == string::npos);
    }
    auto edited = elaborate(p, {{"bank[1].store.value", "2nF"}});
    for (int i : {0, 1, 2}) {
        auto path = "bank[" + std::to_string(i) + "]";
        auto& cap = edited.circuit.devices.at(edited.devices.at(path + ".store"));
        assert(cap.value == (i == 1 ? 2e-9 : 1e-9));
        assert(edited.parameters.at(path + ".capacity").value.value == 1e-9);
    }
    reject(p, {{"bank.store.value", "2nF"}}, "E_OVERRIDE");
    for (double ratio : {1., 2., 1.}) {
        auto d = elaborate(p, {{"bank[1].resistance", ratio == 1 ? "1kOhm" : "2kOhm"}});
        bind_experiment(p, d);
        assert(d.initial.size() == 3);
        assert(d.nodes.at("bank[1].store.p") == d.nodes.at("bank[1].out"));
        RunStats stats;
        auto results = simulate(d.circuit, Request{}, stats);
        assert(results.size() == 5);
        for (auto& y : results) assert(y.status == "ok");
        auto y0 = results[0].value, y1 = results[1].value, y2 = results[2].value;
        assert(std::abs(y0 - (1 - std::exp(-1.))) < 1e-6);
        assert(std::abs(y1 - (1 - .75 * std::exp(-1/ratio))) < 1e-6);
        assert(std::abs(y2 - (1 + .25 * std::exp(-1.))) < 1e-6);
        assert((y0 < y1) == (ratio == 1));
        assert(std::abs(results[3].value - ratio * 1e-6 * std::log(1.5)) < 1e-11);
        assert(std::abs(results[4].value + 1e-9*(y0 + y1 + y2 - 1.5)) < 1e-14);
    }
}

void model_imports() {
    auto p = read_program("tests/mi_device/bias.mi");
    auto d = elaborate(p);
    const auto& fet = d.occurrences.at("dut.channel");
    assert(fet.model == R"(process["N-device.1"])");
    assert(fet.definition && fet.definition->file.ends_with("cards/bias.cir"));
    assert(fet.definition->line == 3 && fet.source.file.ends_with("bias.mi"));
    assert(d.occurrences.at("dut.clamp").definition->line == 4);
    assert(d.circuit.devices.at(d.devices.at("dut.channel")).model.name == "process.N-device.1");
    // The library's threshold parameter is private, and cannot be edited
    // through a device property or captured from the circuit environment.
    reject(p, {{"process.threshold", "450mV"}}, "E_OVERRIDE");
    p.top.params.push_back({"threshold", lit("1V"), at(1)});
    for (int width : {2, 3, 2}) {
        auto design = elaborate(p, {{"dut.width", std::to_string(width) + "um"}});
        bind_experiment(p, design);
        RunStats stats;
        auto y = simulate(design.circuit, Request{}, stats);
        const double thermal = 300.15 * 1.380649e-23 / 1.602176634e-19;
        const double diode = 2e-12 * std::expm1(.5/(1.5*thermal));
        const double saturation = .5 * 200e-6 * width * .3 * .3 * (1 + .04*.5);
        assert(y.size() == 1 && y[0].status == "ok");
        assert(std::abs(y[0].value + saturation + diode) < 1e-14);
    }
    p.top.nets.push_back({"process", at(9)});
    reject(p, {}, "E_DUPLICATE");
    p.top.nets.pop_back();
    p.components.front().nets.push_back({"process", at(9)});
    reject(p, {}, "E_MODEL");
    p.components.front().nets.pop_back();
    auto& model = p.components.front().instances.front().args.at(4);
    assert(model.key == "model");
    for (auto name : {"other.nmos", "process.junction", "process.n[1]", "process.unknown"}) {
        model.expr = ref(name);
        reject(p, {}, "E_MODEL");
    }
}

void mirror() {
    auto program = read_program("tests/mi_device/mirror.mi");
    double last = 0;
    for (auto width : {1., 2., 1.}) {
        for (double shift : {0., .01}) {
            for (auto factor : {1., 2.}) {
                Overrides edits{{"dut.width", std::to_string(width) + "um"},
                                {"offset.value", shift ? "10mV" : "0V"}};
                if (factor != 1)
                    edits.emplace_back("dut.copy.w", std::to_string(factor*width) + "um");
                auto d = elaborate(program, edits);
                auto& geometry = d.parameters.at("dut.copy.w");
                if (factor == 1) assert(geometry.dependencies == vector<string>{"dut.width"});
                else assert(geometry.dependencies.empty() && geometry.overridden);
                bind_experiment(program, d);
                RunStats stats;
                auto y = simulate(d.circuit, Request{}, stats);
                assert(y.size() == 3);
                for (auto& result : y) assert(result.status == "ok");
                auto gate = y[0].value;
                assert(gate > .45 && gate < 1.);
                assert(std::abs(y[1].value - shift) < 1e-12);
                // Both channels are saturated. Equal gate and length cancel
                // in the current ratio. The source probe faces the load.
                const double expected = -10e-6 * factor * (1 + .04*(gate+shift))/(1 + .04*gate);
                assert(std::abs(y[2].value - expected) < 1e-14);
                if (width == 1) last = gate;
                else assert(gate < last);
            }
        }
    }
}

} // namespace

int main() {
    identity();
    failures();
    nesting();
    scopes();
    fixed_model();
    model_imports();
    stored_charge();
    mirror();
}
