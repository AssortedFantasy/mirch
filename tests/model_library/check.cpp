#include "error.hpp"
#include "stamp.hpp"
#include "model_library.hpp"
#include "mi.hpp"
#include "session.hpp"

#include <cassert>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>

namespace {
using namespace mirch;
namespace fs = std::filesystem;

template<class F>
void rejects(const string& code, F action, const string& detail = {}) {
    try {
        action();
        throw std::runtime_error("expected " + code + " mentioning " + detail);
    } catch (const Error& e) {
        if (e.code != code || string(e.what()).find(detail) == string::npos)
            throw std::runtime_error("expected " + code + " mentioning " + detail +
                                     ", got " + e.code + " " + e.what());
    }
}

void common(const fs::path& dir) {
    auto root = dir / "library.inc";
    auto mid = dir / "other file.inc";
    auto leaf = dir / "part.inc";
    std::ofstream(root) << ".param threshold={base}\n.include \"other file.inc\"\n"
                           ".param base=.43\n   + gain=100u\n.end\n";
    std::ofstream(mid) << ".include part.inc\n.model rec d (is=1p)\n";
    const string text = "* submodel\n.model Gate nmos (level=1\n+ kp={gain}\n"
                        "\t+ vto={threshold})\n.model Other pmos (vto=-.4)\n";
    std::ofstream(leaf) << text;
    ModelLibrary library(root);
    assert(library.unchanged());
    assert(library.level("gate") == 1);
    auto card = library.resolve("GATE");
    assert(card.kind == Kind::NMOS && card.model.name == "Gate");
    assert(card.model.vto == .43 && card.model.kp == 100e-6);
    assert(card.path == leaf && card.line == 2);
    assert(card.origin.find(mid.string() + ":1") != string::npos);
    assert(card.origin.find(root.string() + ":2") != string::npos);
    assert(library.resolve("other").line == 5);
    assert(library.resolve("rec").model.diode().is == 1e-12);
    rejects("E_MODEL", [&] { library.resolve("missing"); }, root);
    rejects("E_MODEL", [&] { library.level("missing"); }, "missing");
    rejects("E_LIBRARY", [] { ModelLibrary bad("-"); });

    auto deck = dir / "test.cir";
    std::ofstream(deck) << ".include library.inc\nM1 d g 0 0 gate w=1u l=180n\n"
                           "V1 d 0 1\nV2 g 0 1\n.op\n";
    auto circuit = parse(deck, {{"base", ".5"}, {"gain", "90u"}});
    assert(circuit.devices[0].model.vto == .5 && circuit.devices[0].model.kp == 90e-6);
    assert(library.resolve("gate").model.vto == .43);
    auto modified = text;
    modified.replace(modified.find("-.4"), 3, "-.7");
    auto time = fs::last_write_time(leaf);
    std::ofstream(leaf) << modified;
    fs::last_write_time(leaf, time);
    assert(!library.unchanged());
    auto independent = ModelLibrary(root).resolve("Other");
    assert(independent.model.vto == -.7 && independent.line == 5);
    assert(library.resolve("Other").model.vto == -.4);
    std::ofstream(leaf) << text;
    assert(library.unchanged());
    auto reject_line = [&](const string& body, const string& code, const string& detail = {}) {
        std::ofstream(leaf) << text << body << "\n";
        rejects(code, [&] { ModelLibrary bad(root); }, detail);
    };
    for (auto s : {"R1 d 0 1k", "V1 d 0 2", ".op", ".measure x v(d)", ".temp 56",
                   ".subckt dummy d", ".parallel 100 d", ".tran to=1u", ".lib slow"})
        reject_line(s, "E_LIBRARY", leaf.string()+":6");
    reject_line(".control", "E_DIRECTIVE", ".control");
    reject_line(".model Gate nmos", "E_DUPLICATE");
    reject_line(".param beta={missing}", "E_PARAM", "missing");
    reject_line(".param a={b} b={a}", "E_PARAM", "cyclic");
    reject_line(".model unused pmos (unknown=1)", "E_FIELD", "unknown");
    reject_line(".model unused pmos\n+ kp=2u kp=3u", "E_DUPLICATE", leaf.string()+":6");
    reject_line(".include library.inc", "E_INCLUDE");
#ifndef MIRCH_BSIM4
    reject_line(".model unused nmos (level=54)", "E_MODEL", "BSIM4");
#endif
#ifndef MIRCH_OSDI
    reject_line(".model unused nmos (level=111)", "E_MODEL", "OSDI");
#endif
    fs::remove(leaf);
    assert(!library.unchanged());
    assert(library.resolve("Gate").model.vto == .43);
    std::ofstream(root) << ".param a=1\n";
    rejects("E_LIBRARY", [&] { ModelLibrary bad(root); }, "no .model");
    fs::remove(deck);
    fs::remove(root);
    fs::remove(mid);
}

#ifdef MIRCH_BSIM4
void sizing(const fs::path& dir) {
    const auto native = dir / "switch.cir", checked = dir / "switch.mi", cards = dir / "p.inc";
    const auto write = [&](const string& threshold) {
        std::ofstream(cards) << ".param v=" << threshold << " shift={v}\n"
          ".model n.1 nmos level=54 wmin=500n wmax=1u lmin=100n lmax=300n vth0={shift}\n"
          ".model n.2 nmos level=54 wmin=1u wmax=2u lmin=100n lmax=300n vth0=.7\n";
    };
    write(".40");
    std::ofstream(native) << ".include p.inc\nV1 a 0 1\nM1 a a 0 0 n w=650n l=180n\n.op\n";
    std::ofstream(checked) << R"(models p from "p.inc"
net a
V1 = V(a, 0, 1V)
M1 = MOS(d=a, g=a, s=0, b=0, model=p.n, w=650nm, l=180nm)
point = op()
)";
    for (bool typed : {false, true}) {
        Session session;
        auto path = (typed ? checked : native).string();
        auto bind = [&](const string& source, const Overrides& edits, double vth) {
            auto& c = typed ? session.load_mi(source, edits).circuit : session.load(source, edits);
            session.prepare_models(c);
            auto& d = c.devices.at(1);
            assert(d.model.vth0 == vth && d.bsim);
            // Holding both objects also prevents a false pass from address reuse.
            return std::pair{d.model.bsim_params, d.bsim};
        };
        auto first = bind(path, {}, .4);
        auto second = bind("-", {{"M1.w", typed ? "700nm" : "700n"}}, .4);
        assert(first.first == second.first && first.second != second.second);
        auto high = bind("-", {{"M1.w", typed ? "1um" : "1u"}}, .7);
        assert(high.first != first.first && high.second != first.second);
        rejects("E_BIN", [&] { bind("-", {{"M1.w", typed ? "8um" : "8u"}}, .4); });
        assert(first == bind("-", {}, .4));
        if (typed) {
            assert(first.second != bind("-", {{"point.temperature","350K"}}, .4).second);
            // A new circuit can share only the checked, same-path library.
            auto original = fs::file_size(checked);
            std::ofstream(checked, std::ios::app) << "load = R(a, 0, 10kOhm)\n";
            auto loaded = bind(path, {}, .4);
            assert(first.first == loaded.first && first.second != loaded.second);
            fs::resize_file(checked, original);
            assert(first.first == bind(path, {}, .4).first);
            first = bind("-", {}, .4);
        } else {
            assert(first.second != bind("-", {{"v", ".45"}}, .45).second);
            assert(first.second == bind("-", {}, .4).second);
        }
        // Same file size and mtime. A frozen load keeps the first snapshot.
        auto time = fs::last_write_time(cards);
        write(".48");
        fs::last_write_time(cards, time);
        assert(first.second == bind("-", {}, .4).second);
        assert(first.second != bind(path, {}, .48).second);
        write(".40");
    }
    for (auto file : {native, checked, cards}) fs::remove(file);
}

void bulk(const fs::path& dir) {
    auto root = dir / "bulk.inc";
    const string a = ".model FN.1 nmos (level=54 version=4.8.3 wmin=500n wmax={cut}\n"
                     "+ lmin=100n lmax=300n vth0=.3)\n";
    const string b = ".model FN.2 nmos (level=54 version=4.8.3 wmin={cut} wmax=2u\n"
                     "+ lmin=100n lmax=300n vth0=.8)\n";
    for (const auto& text : {a+b, b+a}) {
        std::ofstream(root) << ".param cut=1u\n" << text;
        ModelLibrary library(root);
        assert(library.level("Fn") == 54);
        auto low = library.resolve("fn", 999.9e-9, 180e-9);
        auto high = library.resolve("fn", 1e-6, 180e-9);
        assert(low.model.name == "FN.1" && low.model.vth0 == .3);
        assert(high.model.name == "FN.2" && high.model.vth0 == .8);
        assert(high.line == (text.starts_with(a) ? 4 : 2));
        assert(high.model.bsim_params == library.resolve("fn.2").model.bsim_params);
        rejects("E_BIN", [&] { library.resolve("FN"); });
        rejects("E_BIN", [&] { library.resolve("fn", 2.01e-6, 180e-9); });
        rejects("E_BIN", [&] { library.resolve("fn", 1e-6, 90e-9); });
        assert(library.resolve("fn", 2e-6, 300e-9).model.name == "FN.2");
    }
    std::ofstream(root) << ".model invalid.1 nmos level=1\n";
    rejects("E_BIN", [&] { ModelLibrary(root).level("invalid"); }, "polarity");
    std::ofstream(root) << ".model typo nmos level=54 madeup=1\n";
    rejects("E_MODEL", [&] { ModelLibrary bad(root); }, "madeup");
    fs::remove(root);
}
#endif

#ifdef MIRCH_OSDI
void fin(const fs::path& dir) {
    auto root = dir / "fin.inc";
    std::ofstream(root) << ".param rs=1\n.model PF pmos level=111\n"
                           "+ rdsmod={rs} rgatemod=1 rgext=5\n";
    ModelCard selected = ModelLibrary(root).resolve("pf");
    assert(selected.model.level == 111 && selected.kind == Kind::PMOS);
    assert(selected.model.osdi_params && selected.model.osdi_params->size() == 3);
    std::ofstream(root) << ".model typo nmos level=111 madeup=1\n";
    rejects("E_OSDI", [&] { ModelLibrary bad(root); }, "madeup");
    fs::remove(root);
}
#endif
} // namespace

int main([[maybe_unused]] int argc, [[maybe_unused]] char** argv) {
    auto id = std::chrono::steady_clock::now().time_since_epoch().count();
    auto dir = fs::temp_directory_path() / ("mirch-library-" + std::to_string(id));
    if (!fs::create_directory(dir)) return 1;
    common(dir);
#ifdef MIRCH_BSIM4
    bulk(dir);
    sizing(dir);
#endif
#ifdef MIRCH_OSDI
    assert(argc == 2);
    load_osdi(argv[1]);
    fin(dir);
#endif
    fs::remove(dir);
}
