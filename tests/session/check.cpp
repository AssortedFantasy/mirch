#include "error.hpp"
#include "session.hpp"
#include "mi.hpp"

#include <cassert>
#include <chrono>
#include <filesystem>
#include <fstream>

using namespace mirch;
namespace fs = std::filesystem;

int main() {
    auto id = std::chrono::steady_clock::now().time_since_epoch().count();
    auto dir = fs::temp_directory_path() / ("mirch-session-" + std::to_string(id));
    if (!fs::create_directory(dir)) return 1;
    auto path = dir / "divider";
    std::ofstream(path) << "V1 a 0 1\nRa a b 1k\nRb b c 2k\nRc c 0 1k\n.op\n.measure i i(V1)\n";
    Session session;
    auto observe = [&](const string& source, const vector<string>& questions, const Overrides& set = {}) {
        const auto& c = session.load(source, set, false, questions);
        Results results;
        Stats stats;
        assert(session.measure(c, results, stats));
        assert(results.size() == 1+questions.size());
        assert(results[0].unit == "A");
        return results;
    };
    auto b = observe(path, {"out v(b)"});
    assert(b[1].value == .75);
    fs::remove(path);
    auto c = observe("-", {"out v(c)"});
    assert(c[1].value == .25 && session.mode() == "probe");
    c = observe("-", {"out v(c)"}, {{"Rc.r","3k"}});
    assert(c[1].value == .5 && session.mode() == "patch");
    for (const auto& bad : {"out v(z)", "i v(b)", "out v(b)\n.control"}) {
        try {
            observe("-", {bad});
            assert(false);
        } catch (const Error& e) {
            assert(e.code == "E_PROBE" || e.code == "E_DUPLICATE" || e.code == "E_ASK");
        }
        assert(observe("-", {"out v(b)"})[1].value == b[1].value);
    }
    assert(observe("-", {}).size() == 1);
    auto diff = observe("-", {"delta v(b,c)", "branch i(V1)"});
    assert(session.mode() == "probe");
    assert(std::abs(diff[1].value-.5) < 1e-14 && diff[0].value == diff[2].value);
    auto reverse = observe("-", {"delta v(c,b)", "ground v(0,b)"});
    assert(session.mode() == "probe");
    assert(std::abs(reverse[1].value+.5) < 1e-14 && std::abs(reverse[2].value+.75) < 1e-14);

    std::ofstream(path) << ".param v=1\nV1 a 0 {v}\nR1 a b 1k\nC1 b 0 1n\n.tran to=5u init=given\n";
    session.load(path, {}, false, {"edge v(b) rise=1 level={v}"});
    auto& changed = session.load("-", {{"v",".8"}}, false, {"edge v(b) rise=1 level={v}"});
    assert(session.mode() == "rebind" && changed.queries[0].level == .8);
    session.load("-", {}, false, {"edge v(b) rise=1 level=.5"});
    auto& fixed = session.load("-", {{"v",".8"}}, false, {"edge v(b) rise=1 level=.5"});
    assert(session.mode() == "patch" && fixed.queries[0].level == .5);
    fs::remove(path);
    fs::remove(dir);

    const auto& bank = session.load("tests/hierarchy/bank.cir", {}, false,
                                    {"selected v(Xbank[733].out) at=1n"});
    assert(bank.queries.back().name == "selected");
    const auto& fresh = session.load("-", {});
    assert(fresh.queries.size() == 5 && fresh.queries.back().name == "charge");

    const string filter = "tests/mi_experiment/filter.mi";
    auto a = session.load_mi(filter, {{"tran.maxstep","10ns"}, {"step.maxsteps","321"}}, "charge",
                             {"extra = at(step.v(out), 1us)"});
    assert(session.typed_snapshot() && session.mode() == "read");
    assert(a.circuit.queries.size() == 6 && a.circuit.opt.maxstep == 10e-9);
    assert(a.circuit.opt.maxsteps == 321);
    try {
        session.load_mi("-", {{"tran.maxsteps","3.5"}}, "charge");
        assert(false);
    } catch (const Error& e) { assert(e.code == "E_RANGE"); }
    try {
        session.load_mi("-", {{"tran.maxstep","1ns"}}, "charge",
                        {"bad = at(step.v(out), 1V)"});
        assert(false);
    } catch (const Error& e) { assert(e.code == "E_UNIT"); }
    auto b2 = session.load_mi("-", {}, "charge");
    assert(b2.circuit.queries.size() == 5 && b2.circuit.opt.maxstep != 1e-9);
    assert(b2.circuit.opt.maxsteps != 321);
    auto response = session.load_mi("-", {}, "response");
    assert(response.circuit.opt.analysis == Analysis::AC);
    assert(a.circuit.queries.back().name == "extra"); // earlier answer remains valid
    session.load("tests/hierarchy/bank.cir", {});
    assert(!session.typed_snapshot());
    try {
        session.load_mi(filter + ".missing", {}, "response");
        assert(false);
    } catch (const Error& e) { assert(e.code == "E_IO"); }
    try {
        session.load("-", {});
        assert(false);
    } catch (const Error& e) { assert(e.code == "E_SNAPSHOT"); }
    session.load_mi(filter, {}, "restore");
    session.discard();
    assert(!session.typed_snapshot());
}
