#include "error.hpp"
#include "mi.hpp"
#include "session.hpp"
#include <cassert>
#include <chrono>
#include <filesystem>
#include <fstream>

using namespace mirch;
namespace fs = std::filesystem;

int main() {
    const auto id = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto dir = fs::temp_directory_path() / ("mi-library-" + std::to_string(id));
    if (!fs::create_directory(dir)) return 1;
    const auto lib = dir / "process trial";
    fs::create_directory(lib);
    const auto deck = dir / "probe.mi";
    const auto cards = lib / "cards #1.cir";
    const auto selected = lib / "selected.inc";
    const auto slow = lib / "slow.inc";
    const auto fast = lib / "fast.inc";
    std::ofstream(deck) << R"(
        models process from "process trial/cards #1.cir"
        param threshold = 5V
        net rail
        drive = V(rail, 0, 1V)
        dut = MOS(d=rail, g=rail, s=0, b=0, model=process["n-oxide.7"], w=2um, l=1um)
        experiment one {
            point = op()
            current = point.i(drive.p)
        }
        experiment two {
            point = op()
            other = point.i(drive.p)
        }
    )";
    std::ofstream(cards) << ".include selected.inc\n.model n-oxide.7 nmos (vto={threshold} kp=200u)\n";
    std::ofstream(slow) << ".param threshold=.50\n";
    std::ofstream(fast) << ".param threshold=.25\n";
    fs::create_symlink(slow.filename(), selected);

    Session session;
    auto check = [&](const string& path, const string& experiment, double vto, const string& action) {
        auto design = session.load_mi(path, {}, experiment);
        assert(session.mode() == action);
        assert(design.occurrences.at("dut").definition->file == cards.string());
        assert(design.circuit.devices.at(design.devices.at("dut")).model.vto == vto);
        assert(design.circuit.queries.front().name == (experiment == "one" ? "current" : "other"));
    };
    check(deck, "one", .5, "read");
    check(deck, "two", .5, "rebind");
    // File bytes change behind a symlink. A frozen switch must bind the
    // previous cards even when the earlier experiment is no longer selected.
    fs::remove(selected);
    fs::create_symlink(fast.filename(), selected);
    check("-", "one", .5, "rebind");
    check(deck, "two", .25, "read");

    // Same file length and timestamps, fresh bytes. Compare all includes.
    auto modified = fs::last_write_time(fast);
    std::ofstream(fast) << ".param threshold=.75\n";
    fs::last_write_time(fast, modified);
    check("-", "one", .25, "rebind");
    check(deck, "one", .75, "read");
    // No file may be needed on disk to switch frozen experiments.
    fs::remove(cards);
    check("-", "two", .75, "rebind");
    try {
        session.load_mi(deck, {}, "one");
        assert(false);
    } catch (const Error& e) { assert(e.code == "E_IO"); }
    assert(!session.typed_snapshot());
    try {
        session.load_mi("-", {}, "two");
        assert(false);
    } catch (const Error& e) { assert(e.code == "E_SNAPSHOT"); }
    fs::remove(selected);
    for (auto path : {slow, fast, deck, lib, dir}) fs::remove(path);
}
