#include "error.hpp"
#include "mi.hpp"
#include <cassert>

using namespace mirch;
using namespace mirch::mi;

static void snapshot() {
    auto source = parse_program("snapshot.mi", R"(
        net src, out
        drive = V(src, 0, 1V)
        feed = R(src, out, 1kOhm)
        store = C(out, 0, 1nF)
        experiment charge {
            step = tran(stop=1000ns, start=discharged, atol=2uV)
            final = at(step.v(out), feed.value * store.value)
        }
    )");
    auto verify = [&] {
        assert(source.top.queries.size() == 1);
        assert(source.top.analyses.front().expr.args.size() == 3);
        auto c = bind_program(source).circuit;
        assert(c.queries.size() == 1 && c.queries.front().at == c.opt.stop);
        assert(c.opt.atol == 2e-6 && c.devices.front().value == 1);
    };
    verify();
    const Overrides edit{{"tran.atol", "10uV"}, {"step.maxstep", "10ns"}, {"drive.value", "2V"}};
    auto c = bind_program(source, edit, {"mid = at(step.v(out), 500ns)"}).circuit;
    assert(c.queries.size() == 2 && c.queries.back().name == "mid");
    assert(c.opt.atol == 1e-5 && c.opt.maxstep == 1e-8 && c.devices.front().value == 2);
    verify();

    auto invalid = [&](const Overrides& overrides, const vector<string>& asks, const string& code) {
        try {
            bind_program(source, overrides, asks);
            assert(false);
        } catch (const Error& e) {
            assert(e.code == code);
        }
        verify();
    };
    assert(bind_program(source, {{"step.temperature", "300.15K"}}).circuit.opt.temp_c == 27);
    invalid({{"step.temperature", "27C"}}, {}, "E_UNIT");
    invalid({{"step.temperature", "0K"}}, {}, "E_RANGE");
    const auto cold = bind_program(source, {{"tran.temperature", "298.15K"}}).circuit;
    assert(cold.opt.temp_c == 25 && cold.devices[1].value == 1000);
    verify();
    invalid({{"tran.temperature", "0K"}, {"step.temperature", "1K"}}, {}, "E_OVERRIDE");
    invalid(edit, {"x = at(step.v(out), 1s)"}, "E_WINDOW");
    invalid(edit, {"x = at(step.v(out), 10ns)", "bad("}, "E_SYNTAX");
    invalid({{"step.atol", "1V"}, {"tran.atol", "2V"}}, {}, "E_OVERRIDE");
    invalid({{"tran.maxstep", "10ns"}, {"store.value", "1pA"}}, {}, "E_UNIT");
}

static void expression_depth() {
    // Deep trees and cross-parameter lookups can be individually bounded
    // yet together consume a call stack hundreds of times deeper.
    string suffix;
    for (int i = 0; i < 300; ++i) suffix += "+1";
    string source;
    for (int i = 0; i < 100; ++i) {
        source += "param x" + std::to_string(i) + " = x" + std::to_string(i+1) + suffix + "\n";
    }
    source += "param x100 = 1\nnet n\nload = R(n, 0, x0 * 1Ohm)\nbias = op()";
    auto program = parse_program("chain.mi", source);
    assert(bind_program(program).circuit.devices.front().value == 30001);
    try {
        parse_program("tree.mi", "param x = (0" + suffix + ")" + suffix);
        assert(false);
    } catch (const Error& e) {
        assert(e.code == "E_SYNTAX");
    }
}

int main() {
    snapshot();
    expression_depth();
}
