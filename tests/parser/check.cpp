#include "error.hpp"
#include "prepared.hpp"

#include <cassert>
#include <chrono>
#include <filesystem>
#include <fstream>

using namespace mirch;
namespace fs = std::filesystem;

int main() {
    auto id = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto tmp = fs::temp_directory_path() / ("mirch-parse-" + std::to_string(id));
    if (!fs::create_directory(tmp)) return 1;
    const auto path = tmp / "deck";
    const auto include = tmp / "include";
    const auto load = tmp / "load";
    std::ofstream(path) << "V1 in 0 1\n.include include\n.op\n.measure i i(V1)\n";
    std::ofstream(include) << ".param nominal=1k r={nominal}\n.include load\n";
    const string original = "R1 in 0 {r}\n*" + string(40000, 'x') + "\n";
    std::ofstream(load) << original;
    PreparedDeck deck(path);
    assert(deck.unchanged() && !deck.patchable());
    deck.ask({"extra v(in)"});
    assert(deck.unchanged());
    auto& c = deck.bind({{"nominal", "3k"}});
    assert(c.devices.at(1).value == 3000 && deck.patchable());
    assert(c.queries.size() == 2 && c.queries.back().name == "extra");
    try {
        deck.ask({"late v(in)"});
        assert(false);
    } catch (const Error& e) {
        assert(e.code == "E_ASK");
    }
    assert(deck.device_index("r1") == 1 && deck.device_index("V1") == 0);
    assert(deck.device_index("missing") == -1);
    c.devices.at(1).value = 42;
    try {
        deck.bind({{"r1.r", "-1"}});
        assert(false);
    } catch (const Error& e) {
        assert(e.code == "E_RANGE");
    }
    assert(!deck.patchable() && deck.device_index("r1") == -1);
    assert(deck.bind({}).devices.at(1).value == 1000);
    const auto timestamp = fs::last_write_time(load);
    std::ofstream(load) << string(original).replace(39999, 1, "y");
    fs::last_write_time(load, timestamp);
    assert(!deck.unchanged());
    std::ofstream(load) << original;
    assert(deck.unchanged());
    std::ofstream(load, std::ios::app) << "*";
    assert(!deck.unchanged());
    fs::remove(load);
    assert(!deck.unchanged());
    fs::create_symlink(path, load);
    assert(!deck.unchanged());
    fs::remove(load);
    fs::remove(include);
    std::ofstream(path) << ".parallel 2 rail\nR1 rail 0 1k\n.endparallel\nV1 rail 0 1\n.op\n";
    PreparedDeck grouped(path);
    assert(grouped.bind({}).devices.at(0).value == 500);
    assert(!grouped.patchable());
    std::ofstream(path) << "V1 in 0 1\n.tran to=1u rtol=1e-4 maxstep=10n\n";
    PreparedDeck sweep(path);
    auto options = sweep.bind({{"Tran.rtol", "1e-6"}, {"tran.maxstep", "1n"}, {"tran.atol", "1p"}}).opt;
    assert(options.rtol == 1e-6 && options.atol == 1e-12 && options.maxstep == 1e-9);
    for (auto name : {"tran.maxstep", "tran.rtol", "tran.atol"}) {
        try {
            sweep.bind({{name, "0"}});
            assert(false);
        } catch (const Error& e) {
            assert(e.code == "E_RANGE");
        }
        try {
            grouped.bind({{name, "1n"}});
            assert(false);
        } catch (const Error& e) {
            assert(e.code == "E_OVERRIDE");
        }
    }
    options = sweep.bind({}).opt;
    assert(options.rtol == 1e-4 && options.atol == 1e-8 && options.maxstep == 1e-8);
    std::ofstream(path) << ".param f=1k\nV1 in 0 ac 1\n.ac freq={f}\n";
    PreparedDeck ac(path);
    assert(ac.bind({{"f", "5k"}, {"AC.Freq", "2Meg"}}).opt.freq == 2e6);
    assert(ac.bind({}).opt.freq == 1000 && ac.frequency_parameter() == "f" && !ac.sites("f"));
    std::ofstream(path, std::ios::app) << "R1 in 0 {f}\n";
    PreparedDeck shared(path);
    assert(shared.bind({{"f","4k"}}).devices.back().value == 4000);
    assert(shared.frequency_parameter().empty() && !shared.sites("f"));
    std::ofstream(path) << ".param a=1p b=1k c=1 d=2 e={d} f=3u g=4u\n"
                        << "C1 out 0 {a}\nR1 in out {b}\nV1 in 0 dc {c}\nR2 in 0 {b}\n"
                        << "I1 0 out {d}\nI2 out 0 {e}\n"
                        << "M1 out in 0 0 n w={f} l={g}\n.model n nmos\n"
                        << ".tran to=1u maxstep={a}\n";
    PreparedDeck sites(path);
    sites.bind({});
    assert(!sites.sites("a") && !sites.sites("d") && !sites.sites("e"));
    assert(sites.sites("b")->size() == 2);
    assert(sites.sites("b")->at(1).index == 3 && sites.sites("b")->at(1).suffix == "r");
    assert(sites.sites("c")->at(0).suffix == "dc");
    assert(sites.sites("f")->at(0).suffix == "w" && sites.sites("g")->at(0).suffix == "l");
    sites.bind({{"R2.r", "20k"}});
    assert(!sites.sites("b"));
    // A parameter may control both a model and a source or analysis. A table
    // hit must retain the non-patchable dependency on the model field.
    std::ofstream(path) << ".param f=1k\nV1 in 0 {f}\nR1 in 0 1k\n"
                        << ".model unused nmos kp={f}\n.ac freq={f}\n";
    PreparedDeck dependent(path);
    for (int i = 0; i < 2; ++i) {
        dependent.bind({});
        assert(!dependent.sites("f") && dependent.frequency_parameter().empty());
    }
    try {
        dependent.bind({{"f", "-1"}, {"ac.freq", "2k"}});
        assert(false);
    } catch (const Error& e) { assert(e.code == "E_RANGE"); }
    dependent.bind({});

    // Exercise linear scan, indexed duplicate detection and table growth.
    for (int n : {15, 16, 64, 128, 350}) {
        std::ofstream f(path);
        f << "V1 a 0 1\n.op\n.model unused nmos (";
        for (int i = 0; i < n; ++i) f << "q" << i << "=1 ";
        int repeat = n == 350 ? 270 : 0;
        f << "Q" << repeat << "=2)\n";
        f.close();
        try {
            PreparedDeck(path).bind({});
            assert(false);
        } catch (const Error& e) {
            assert(e.code == "E_DUPLICATE");
            assert(string(e.what()).find("duplicate field q"+std::to_string(repeat)) != string::npos);
        }
    }
    fs::remove(path);
    fs::remove(tmp);
}
