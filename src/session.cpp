#include "session.hpp"
#include "deck_source.hpp"
#include "statistical.hpp"
#include "stamp.hpp"
#include "magnetics.hpp"
#include "ac_ports.hpp"
#include "ac_sensitivity.hpp"
#ifdef MIRCH_BSIM4
#include "bsim_workspace.hpp"
#endif
#include "prepared.hpp"
#include "mi.hpp"
#include "model_library.hpp"
#include "session_ports.hpp"
#include "stability.hpp"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <unordered_set>

namespace mirch {
namespace {

// A direct override on an expanded primitive has no other consumers. In particular,
// an instance override neither sets a .param nor changes another device.
// All other overrides must pass through ordinary elaboration.
struct Patch {
    size_t index;
    double Device::* field;
    double base;
};

bool direct_name(const string& name) {
    return name.find('.') != string::npos;
}

string lowercase(string text) {
    for (char& ch : text) if (ch >= 'A' && ch <= 'Z') ch += 'a' - 'A';
    return text;
}

double Device::* target(const Device& d, const string& suffix) {
    if (suffix == "ic" && (d.kind == Kind::C || d.kind == Kind::L)) return &Device::ic;
    // A nominal edit must go through the same temperature law and range
    // checks as the initial binding. Other components can still be patched.
    if ((d.kind == Kind::R || d.kind == Kind::C) && d.model.basic().passive.nominal)
        return nullptr;
    switch (d.kind) {
    case Kind::R: if (suffix == "r") return &Device::value; break;
    case Kind::C: if (suffix == "c") return &Device::value; break;
    case Kind::L: if (suffix == "l") return &Device::value; break;
    case Kind::K: if (suffix == "k") return &Device::value; break;
    case Kind::V: case Kind::I:
        if (suffix == "dc" && d.source.wave == Wave::DC) return &Device::value;
        break;
    case Kind::NMOS: case Kind::PMOS:
        if (d.model.level == 1) {
            if (suffix == "w") return &Device::w;
            if (suffix == "l") return &Device::l;
        }
        break;
    default: break;
    }
    return nullptr;
}

// A single sweep belongs to one source snapshot and experiment. Permit
// exactly one frequency override. Compare every other argument verbatim,
// including omitted edits, so an undo cannot keep a changed operating point.
struct Sweep {
    Circuit* circuit;
    string alias;
    bool checked, prepared = false;
    double original;
    Overrides fixed;
    vector<string> questions;
    AcSweep ac;
    std::optional<Stability> stability;
    AcSensitivityCachePtr ac_sens;

    bool frequency(const string& name) const {
        auto key = checked ? name : lowercase(name);
        return key == "ac.freq" || (!alias.empty() && key == alias);
    }

    Sweep(Circuit& c, const Overrides& set, const vector<string>& asks, string alias, bool checked)
        : circuit(&c), alias(std::move(alias)), checked(checked), original(c.opt.freq), questions(asks) {
        bool seen = false;
        for (const auto& edit : set) {
            if (!frequency(edit.first)) fixed.push_back(edit);
            else if (seen) circuit = nullptr; // native param plus a direct field override
            else seen = true;
        }
    }

    bool retune(const Overrides& set, const vector<string>& asks, bool legacy = false) {
        if (!circuit || circuit->opt.band.count || questions != asks) return false;
        const string* literal = nullptr;
        size_t i = 0;
        for (const auto& edit : set) {
            if (frequency(edit.first)) {
                if (literal) return false;
                literal = &edit.second;
            } else if (i == fixed.size() || fixed[i++] != edit) return false;
        }
        if (!literal || i != fixed.size()) return false;
        try {
            double hz = checked ? mi::require(mi::parse_quantity(*literal), mi::frequency_dim, "freq")
                                : parse_literal(*literal, legacy);
            if (!(hz > 0)) return false;
            circuit->opt.freq = hz;
            return true;
        } catch (const Error&) {
            return false; // ordinary binding owns the diagnostic and source location
        }
    }
};

} // namespace

struct Session::Typed {
    input::statistics::Sample sample = input::statistics::current;
    string path, contents, experiment;
    mi::Program program;
    mi::Imports captured;
    mi::Design design;
    std::optional<Sweep> sweep;
#ifdef MIRCH_BSIM4
    BsimWorkspace bsim;
#endif

    Typed(const string& path, string contents, const string& experiment,
          const mi::Imports& previous, const Overrides& set)
        : path(path), contents(std::move(contents)), experiment(experiment),
          program(mi::parse_live_program(path, this->contents, experiment, previous, set)),
          captured(program.imports) {}

    bool same_sections(const Overrides& set) const {
        size_t i = 0;
        for (const auto& edit : set) {
            if (!edit.first.ends_with(".section")) continue;
            for (const auto& item : program.imports.models) if (edit.first == item.name + ".section") {
                if (i == program.section_edits.size() || edit != program.section_edits[i++]) return false;
                break;
            }
        }
        return i == program.section_edits.size();
    }
};

struct Session::Data {
    input::statistics::Sample sample = input::statistics::current;
    string path;
    bool legacy;
    PreparedDeck deck;
    Circuit* circuit = nullptr;
    Overrides fixed;
    vector<string> questions;
    vector<Patch> changed;
    std::optional<Options> original_tran;
    SessionPorts ports;
    std::optional<Sweep> sweep;
#ifdef MIRCH_BSIM4
    BsimWorkspace bsim;
#endif
    bool models_ready = false;
    bool rebind_only = false;

    Data(const string& path, bool legacy) : path(path), legacy(legacy), deck(path, legacy) {}

    bool measure_ports(const Circuit&, Results&, Stats&);

    void clear() {
        models_ready = false;
        ports.reset();
        original_tran.reset();
        changed.clear();
        fixed.clear();
        circuit = nullptr;
    }

    bool assign(size_t index, const string& suffix, double x) {
        const auto& grid = circuit->sweep;
        if (int(index) == grid.inner.device || int(index) == grid.outer.device) return false;
        auto& d = circuit->devices[index];
        auto field = target(d, suffix);
        if (!field) return false;
        if (field == &Device::ic) {
            if (!circuit->opt.given) return false;
        } else if (d.kind != Kind::V && d.kind != Kind::I && d.kind != Kind::K && !(x > 0))
            return false;
        changed.push_back({index, field, d.*field});
        d.*field = x;
        return true;
    }

    bool apply(const Overrides& set) {
        // Every case starts at the baseline, even after a failed solve.
        if (original_tran) {
            circuit->opt = *original_tran;
            original_tran.reset();
        }
        for (const auto& p : changed) circuit->devices[p.index].*p.field = p.base;
        changed.clear();
        std::unordered_set<string> seen;
        bool instances = false;
        for (const auto& [key, value] : set) {
            string name = lowercase(key);
            if (!seen.insert(name).second) return false;
            if (!direct_name(key)) continue;
            // The native binder applies these overrides after
            // evaluating the deck fields. They have no other consumers
            // during elaboration. A parameter feeding a field still goes
            // through the normal dependency checks.
            auto& opt = circuit->opt;
            if (opt.analysis == Analysis::Tran &&
                (name == "tran.maxstep" || name == "tran.maxsteps" ||
                 name == "tran.rtol" || name == "tran.atol")) {
                double x = parse_literal(value, legacy);
                if (!(x > 0)) return false;
                if (!original_tran) original_tran = opt;
                if (name == "tran.maxstep") opt.maxstep = x;
                else if (name == "tran.maxsteps") opt.maxsteps = input::count(x, "maxsteps");
                else if (name == "tran.rtol") opt.rtol = x;
                else opt.atol = x;
                continue;
            }
            instances = true;
            auto dot = name.rfind('.');
            int index = deck.device_index(name.substr(0, dot));
            if (index < 0 || !assign(index, name.substr(dot + 1), parse_literal(value, legacy)))
                return false;
        }
        // Instance overrides win independently of argument order. The parser
        // exposes a parameter only when *all* uses are simple device fields.
        for (const auto& [key, value] : set) {
            if (direct_name(key)) continue;
            auto sites = deck.sites(lowercase(key));
            if (!sites) continue; // already elaborated as a fixed parameter
            double x = parse_literal(value, legacy);
            for (const auto& site : *sites) {
                const auto& d = circuit->devices[site.index];
                if (instances && seen.contains(lowercase(d.name) + "." + site.suffix)) continue;
                if (!assign(site.index, site.suffix, x)) return false;
            }
        }
        // A K edit can invalidate the entire energy matrix. Even an L
        // edit can put M outside binary64 range. Check the final values
        // together, after resolving instance and parameter precedence.
        for (const auto& patch : changed) {
            Kind kind = circuit->devices[patch.index].kind;
            if (kind != Kind::L && kind != Kind::K) continue;
            validate_couplings(*circuit);
            break;
        }
        return true;
    }

    Circuit& bind(const Overrides& set, string& action, const vector<string>& asks,
                  const Overrides& coordinates) {
        bool new_probes = questions != asks;
        if (new_probes) {
            if (circuit && deck.replace_requests(asks)) {
                ports.reset();
            } else {
                clear();
                rebind_only = false;
            }
            questions = asks;
        }
        // Selecting a branch can change valid names and model cards. Never
        // evaluate a speculative default circuit before applying its edits.
        if (rebind_only || deck.conditional()) return deck.bind(set, questions);
        try {
            bool previous = circuit;
            if (!circuit) {
                // Discover patch sites with only mandatory coordinates.
                // Omitted optional parameters must recover deck values.
                auto& baseline = deck.bind(coordinates, questions);
                if (!deck.patchable()) {
                    rebind_only = true;
                    return set == coordinates ? baseline : deck.bind(set, questions);
                }
                circuit = &baseline;
                for (const auto& ov : coordinates)
                    if (!deck.sites(lowercase(ov.first))) fixed.push_back(ov);
            }
            Overrides params;
            for (const auto& ov : set)
                if (!direct_name(ov.first) && !deck.sites(lowercase(ov.first)))
                    params.push_back(ov);
            if (params != fixed) {
                // Even direct axes are required when rebuilding the baseline.
                // Exclude them again from the key for subsequent field patches.
                size_t size = params.size();
                for (const auto& ov : coordinates)
                    if (deck.sites(lowercase(ov.first))) params.push_back(ov);
                clear();
                auto& baseline = deck.bind(params, questions);
                if (!deck.patchable()) return deck.bind(set, questions);
                circuit = &baseline;
                params.resize(size);
                fixed = std::move(params);
            } else if (previous) {
                action = new_probes ? "probe" : "patch";
            }
            if (apply(set)) return *circuit;
        } catch (const Error&) {
            // Preserve the exact diagnostic and validation order of parse().
            // A deck with an invalid default may be valid under an override.
        }
        if (action != "read") action = "rebind";
        clear();
        return deck.bind(set, questions);
    }
};

Session::Session() = default;
Session::~Session() = default;

void Session::open_native(const string& path, bool legacy) {
    action = "rebind";
    if (path != "-") typed.reset();
    if (path == "-") {
        if (!data || data->legacy != legacy)
            throw Error("E_SNAPSHOT", "No deck snapshot is loaded. Supply a path first.");
    } else if (!data || data->path != path || data->legacy != legacy || !data->deck.unchanged()) {
        // An unreadable replacement must not leave the old snapshot accessible.
        data.reset();
        data = std::make_unique<Data>(path, legacy);
        action = "read";
    }
    if (data->sample != input::statistics::current) {
        // Keep the exact source bytes, never the previous sampled circuit.
        data->sweep.reset();
        data->clear();
        data->sample = input::statistics::current;
    }
}

PreparedDeck& Session::parameter_deck(const string& path, bool legacy) {
    open_native(path,legacy);
    data->sweep.reset();
    data->clear();
    return data->deck;
}

Circuit& Session::load(const string& path, const Overrides& set, bool legacy,
                       const vector<string>& asks) {
    open_native(path,legacy);
    // Check before even an AC frequency retune. A direct ac.freq edit
    // cannot stand in for a missing .step parameter feeding .ac.
    Overrides coordinates;
    for (const auto& axis : data->deck.step_axes()) {
        auto it = std::find_if(set.begin(), set.end(), [&](const auto& ov) {
            return lowercase(ov.first) == axis.name;
        });
        if (it == set.end()) {
            data->sweep.reset();
            data->clear();
            return data->deck.bind(set, asks); // canonical missing-axis error
        }
        coordinates.push_back(*it);
    }
    if (auto& sweep = data->sweep) {
        if (sweep->retune(set, asks, legacy)) {
            action = "frequency";
            return *sweep->circuit;
        }
        // The native patcher restores its own changed device fields. Restore
        // the original frequency too, before it sees the old binding again.
        if (sweep->circuit) sweep->circuit->opt.freq = sweep->original;
        sweep.reset();
    }
    auto& c = data->bind(set, action, asks, coordinates);
    if (c.opt.analysis == Analysis::AC)
        data->sweep.emplace(c, set, asks, data->deck.frequency_parameter(), false);
    return c;
}

struct BsimWorkspace;
namespace {
void setup([[maybe_unused]] Circuit& c, [[maybe_unused]] BsimWorkspace* workspace = nullptr) {
#ifdef MIRCH_BSIM4
    prepare_bsim(c, workspace);
#endif
#ifdef MIRCH_OSDI
    prepare_osdi(c);
#endif
    // Compact models can insert private nodes before existing MNA
    // branches. Finalize all IR pin maps only after those shifts.
    prepare_physics(c);
}
} // namespace

void prepare_models(Circuit& c) { setup(c); }

void Session::prepare_models(Circuit& c) {
    if (!data && !typed) return mirch::prepare_models(c);
    auto& sweep = data ? data->sweep : typed->sweep;
    if (sweep && sweep->circuit == &c && sweep->prepared) return;
    // target() never patches compact-model parameters. A direct passive
    // or source edit keeps the entire prepared layout and device scratch.
    if (data && data->models_ready && data->circuit == &c && action == "patch") {
        if (sweep) sweep->prepared = true;
        return;
    }
    try {
#ifdef MIRCH_BSIM4
        // Rebind physical dimensions and select the bin first. Only exact
        // card, geometry, temperature and lane matches reuse a device setup.
        setup(c, data ? &data->bsim : &typed->bsim);
#else
        setup(c);
#endif
        if (data) data->models_ready = data->circuit == &c;
        if (sweep && sweep->circuit == &c) sweep->prepared = true;
    } catch (...) {
        // A later family's failure must also invalidate earlier node shifts.
        sweep.reset();
        if (data) data->clear();
        throw;
    }
}

bool Session::Data::measure_ports(const Circuit& c, Results& result, Stats& stats) {
    if (&c != circuit) return false;
    vector<size_t> edits;
    for (const auto& p : changed) {
        const auto& d = c.devices[p.index];
        // The reduced system already retains both pins of every source.
        if (d.kind == Kind::V || d.kind == Kind::I ||
            (d.kind == Kind::C && c.opt.analysis == Analysis::Op)) continue;
        if (d.*p.field != p.base) edits.push_back(p.index);
        if (edits.size() > SessionPorts::max_edits) return false;
    }
    std::sort(edits.begin(), edits.end());
    return ports.measure(c, edits, result, stats);
}

bool Session::measure(const Circuit& c, Results& result, Stats& stats, bool generic) {
    if (!generic && data && data->measure_ports(c, result, stats)) return true;
    if (c.opt.analysis != Analysis::AC || (!data && !typed)) return false;
    auto& sweep = data ? data->sweep : typed->sweep;
    if (!sweep || sweep->circuit != &c) return false;
    result = sweep->ac.solve(c, stats, generic);
    return true;
}

Stability Session::stability(const Circuit& c) {
    // Just as for the bias derivatives, a frequency-only retune leaves
    // every coefficient of the homogeneous pencil unchanged.
    if (data || typed) {
        auto& sweep = data ? data->sweep : typed->sweep;
        if (sweep && sweep->circuit == &c) {
            if (!sweep->stability)
                sweep->stability = equilibrium_stability(c,sweep->ac.factor ? &sweep->ac.derivatives : nullptr);
            return *sweep->stability;
        }
    }
    return equilibrium_stability(c);
}

bool Session::measure_sensitivity(const Circuit& c, Sensitivity& result, std::optional<bool> compact_geometry,
                                  const ExperimentLinks* links, const CheckedEdit* edit, bool delvto) {
    if (c.opt.analysis != Analysis::AC || (!data && !typed)) return false;
    auto& sweep = data ? data->sweep : typed->sweep;
    if (!sweep || sweep->circuit != &c) return false;
    result = ac_sensitivity_cached(c, sweep->ac_sens, compact_geometry, links, edit, delvto);
    return true;
}

mi::Design& Session::load_mi(const string& path, const Overrides& set, const string& experiment,
                            const vector<string>& asks, const string& wrt) {
    action = "rebind";
    if (path != "-") {
        data.reset();
        try {
            std::ifstream input(std::filesystem::path(path), std::ios::binary);
            if (!input) throw Error("E_IO", "cannot open " + path);
            string contents;
            std::array<char, 16384> block;
            while (input.read(block.data(), block.size()) || input.gcount())
                contents.append(block.data(), input.gcount());
            if (input.bad() || !input.eof()) throw Error("E_IO", "cannot read " + path);
            if (!typed || typed->sample != input::statistics::current || typed->path != path ||
                typed->contents != contents ||
                !typed->same_sections(set) || !typed->program.imports.unchanged()) {
                mi::Imports previous;
                if (typed) previous = std::move(typed->program.imports);
                typed.reset();
                typed = std::make_unique<Typed>(path, std::move(contents), experiment, previous, set);
                action = "read";
            } else {
                // A live path establishes a new snapshot, even after a
                // frozen request selected a different dependency subset.
                typed->captured = typed->program.imports;
            }
        } catch (...) {
            typed.reset();
            throw;
        }
    }
    if (!typed) throw Error("E_SNAPSHOT", "No checked design is loaded. Supply a path first.");
    if (typed->sample != input::statistics::current || typed->experiment != experiment ||
        !typed->same_sections(set)) {
        // A section or experiment switch must not reopen any source.
        auto next = mi::parse_program(typed->path, typed->contents, experiment, &typed->captured, set);
        typed->sweep.reset();
        typed->sample = input::statistics::current;
        typed->experiment = experiment;
        typed->program = std::move(next);
    }
    auto& design = typed->design;
    auto& sweep = typed->sweep;
    if (wrt.empty() && sweep && sweep->retune(set, asks)) {
        action = "frequency";
        return design;
    }
    sweep.reset();
    design = {};
    design = mi::bind_program(typed->program, set, asks, wrt);
    if (design.circuit.opt.analysis == Analysis::AC && wrt.empty() &&
        design.circuit.derived.empty() && design.links.empty()) {
        auto alias = typed->program.top.analyses.front().name + ".freq";
        // The ordinary binder diagnoses physical paths shadowing a control.
        if (!design.parameters.contains(alias) && !design.parameters.contains("ac.freq"))
            sweep.emplace(design.circuit, set, asks, alias, true);
    }
    return design;
}

void Session::visit_sources(const InputVisitor& visit) const {
    if (typed) {
        visit(typed->path, typed->contents);
        typed->program.imports.visit_sources(visit);
    } else if (data) data->deck.visit_sources(visit);
    else throw Error("E_SNAPSHOT", "No sources have been bound.");
}

bool Session::visit_snapshot(const InputVisitor& visit) const {
    if (typed) {
        visit(typed->path, typed->contents);
        typed->captured.visit_sources(visit);
    } else if (data) data->deck.visit_sources(visit);
    else return false;
    return true;
}

void Session::discard() {
    data.reset();
    typed.reset();
    action = "fresh";
}

} // namespace mirch
