#include "vswitch.hpp"
#include "stamp.hpp"
#include "bipolar_input.hpp"
#include "cascade_input.hpp"
#include "compiled_plan.hpp"
#include "physics_models.hpp"
#include "threshold_shift.hpp"
#ifdef MIRCH_OSDI
#include "osdi_input.hpp"
#endif
#include "deck_source.hpp"
#include "library_section.hpp"
#include "hierarchy.hpp"
#include "affine_source.hpp"
#include "parameter_arithmetic.hpp"
#include "magnetics.hpp"
#ifdef MIRCH_BSIM4
#include "geometry_bins.hpp"
#endif
#include "multiplicity.hpp"
#include "model_library.hpp"
#include "native_measure.hpp"
#include "prepared.hpp"
#include "probe.hpp"
#include "rf/tone.hpp"
#include "temperature.hpp"
#include "thermal_input.hpp"

#include <algorithm>
#include <functional>
#include <cmath>
#include <bit>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <span>
#include <unordered_set>

namespace mirch {

double DCSweep::at(int index) const {
    if (!index) return start;
    if (index == count-1) return stop;
    return std::fma(index,step,start);
}

namespace {
namespace fs = std::filesystem;
using namespace input;

struct Param {
    Line line;
    View expression;
    enum { Unseen, Active, Ready } state = Unseen;
    double value = 0;
    bool direct = true;
    vector<ParamSite> sites{};
};

struct Deck {
    enum class Purpose { Simulation, Models };
    bool legacy;
    Purpose purpose;
    bool hierarchy = false;
    // Keep stable buffers for forward references. Only the resolved circuit
    // escapes parse(), so a batch case never depends on a previous deck.
    std::deque<File> files;
    std::deque<string> continued;
    vector<Line> analyses, models, bin_rules, devices, queries, cascades, temperatures, prebias, nodesets;
    using Group = input::Group;
    vector<Group> groups;
    Map<Param> params;
    std::unordered_set<string> includes;

    Deck(const string& path, bool legacy, Purpose purpose = Purpose::Simulation,
         const string& section = {}, const Deck* snapshot = nullptr)
        : legacy(legacy), purpose(purpose) {
        if (purpose == Purpose::Models && path == "-")
            fail("model imports require an explicit file", "E_LIBRARY");
        load(path, 0, {}, section, snapshot);
        if (purpose == Purpose::Models) {
            if (models.empty()) fail(path + " contains no .model declarations", "E_LIBRARY");
            return;
        }
        if (devices.empty() && cascades.empty()) fail(path + " has no devices", "E_DECK");
        if (analyses.empty()) fail(path + " requires .tran, .ac, .hb, .op or .dc", "E_ANALYSIS");
        if (analyses.size() != 1)
            fail(analyses[1].origin() + " expected one analysis per deck", "E_ANALYSIS");
    }

    // Keep original bytes for snapshot validation. Diagnostics point at
    // the first physical line, even on cards spanning hundreds of lines.
    void join_card(Line& line, View& tail, int& number) {
        if (!continuation(tail, number)) return;
        auto& joined = continued.emplace_back(line.text);
        do {
            Cursor part{physical_line(tail)};
            ++number;
            part.require('+');
            if (part.empty())
                fail(line.file->path + ":" + std::to_string(number) +
                     " empty continuation" + line.file->parent);
            joined += ' ';
            joined += part.text;
        } while (continuation(tail, number));
        line.text = joined;
    }

    void load(const fs::path& path, int depth, string parent, const string& section,
              const Deck* snapshot, int enclosing = 0) {
        if (depth > 64) fail("include nesting exceeds 64 files", "E_INCLUDE");
        bool stream = !depth && path == "-";
        // Never follow a replaced symlink or open a previously inactive
        // include while selecting a different section of frozen input.
        auto key = stream || snapshot ? path.string() : fs::weakly_canonical(path).string();
        string identity = key + '\0' + section;
        if (!includes.insert(identity).second)
            fail("recursive include of " + key + (section.empty() ? "" : " section " + section), "E_INCLUDE");
        File& file = files.emplace_back(path.string(), string{}, std::move(parent));
        if (snapshot) {
            const auto& saved = snapshot->files;
            auto i = std::find_if(saved.begin(), saved.end(), [&](const File& item) {
                return item.path == file.path;
            });
            if (i == saved.end())
                fail(file.path + " is not in the frozen model snapshot. Supply the design path "
                     "to select this section from live files.", "E_SNAPSHOT");
            file.contents = i->contents;
        } else {
            std::ifstream input;
            if (!stream) {
                input.open(path);
                if (!input) fail("cannot open " + file.path, "E_IO");
            }
            std::istream& source = stream ? std::cin : input;
            std::array<char, 16384> block;
            while (source.read(block.data(), block.size()) || source.gcount())
                file.contents.append(block.data(), source.gcount());
            if (source.bad() || !source.eof()) fail("cannot read " + file.path, "E_IO");
        }

        int number = 0;
        bool ended = false, parallel = false;
        // An include inherits the surrounding definition but must balance
        // all of its own delimiters before returning to the including file.
        int nesting = enclosing;
        View tail = section.empty() ? View(file.contents) : select_section(file, section, number);
        while (!tail.empty()) {
            Cursor start{physical_line(tail)};
            ++number;
            if (legacy && !depth && number == 1) continue;
            if (start.empty() || start.eat('*')) continue;
            Line line{&file, number, start.text};
            if (start.eat('+'))
                fail(line.origin() + " continuation without a preceding statement" + file.parent);
            join_card(line, tail, number);
            line.parse([&](Cursor& in) {
                if (ended) fail("content after .end");
                if (in.text.find('\0') != View::npos) fail("embedded null byte");
                if (in.text.front() != '.') {
                    if (purpose == Purpose::Models)
                        fail("a model library cannot contain circuit instances", "E_LIBRARY");
                    if (in.text.front() == 'x' || in.text.front() == 'X' || affine_source(in)) hierarchy = true;
                    devices.push_back(line);
                } else {
                    auto keyword = lower(in.word());
                    // Include recursion uses this same mode. Never read a circuit
                    // as a library by discarding its devices or analyses.
                    if (purpose == Purpose::Models && keyword != ".param" && keyword != ".model" &&
                        keyword != ".bins" && keyword != ".include" && keyword != ".lib" && keyword != ".end" && keyword != ".control")
                        fail("a model library cannot contain " + keyword +
                             ". Use .model, .bins, .param, .lib and .include declarations", "E_LIBRARY");
                    bool include = keyword == ".include" || keyword == ".lib";
                    if ((nesting && !include) || keyword == ".subckt" || keyword == ".ends") {
                        if (parallel) fail("definitions cannot be inside .parallel", "E_PARALLEL");
                        if (keyword == ".subckt") {
                            if (++nesting > 64) fail(".subckt nesting exceeds 64 levels", "E_SUBCKT");
                        } else if (keyword == ".ends") {
                            if (nesting == enclosing) fail("unmatched .ends in this file", "E_SUBCKT");
                            --nesting;
                        } else if (keyword != ".param" && keyword != ".model") {
                            fail(keyword + " is unsupported within .subckt", "E_SUBCKT");
                        }
                        hierarchy = true;
                        devices.push_back(line);
                        in.text = {};
                        return;
                    }
                    if (keyword == ".endparallel") {
                        if (!parallel) fail("unmatched .endparallel", "E_PARALLEL");
                        parallel = false;
                        groups.back().end = devices.size();
                        if (groups.back().end == groups.back().begin)
                            fail("empty .parallel group", "E_PARALLEL");
                        return;
                    }
                    if (parallel) fail("only device lines allowed in .parallel", "E_PARALLEL");
                    if (keyword == ".parallel") {
                        groups.push_back({line, devices.size(), 0});
                        parallel = true;
                    } else if (keyword == ".param") {
                        Fields fields(in);
                        if (fields.items.empty()) fail("expected .param NAME=VALUE");
                        for (auto& [name, value] : fields.items) {
                            if (name.find('.') != string::npos) fail("parameter names cannot contain '.'");
                            if (!params.emplace(name, Param{line, value}).second)
                                fail("duplicate parameter " + name, "E_DUPLICATE");
                        }
                        return;
                    } else if (include) {
                        View target = reference_path(in);
                        string child_section;
                        if (keyword == ".lib") {
                            if (in.empty()) fail("select a library with .lib FILE SECTION", "E_LIBRARY");
                            child_section = lower(in.name());
                        }
                        in.finish();
                        fs::path child(target);
                        if (stream && child.is_relative())
                            fail("stdin requires an absolute include path", "E_INCLUDE");
                        load(path.parent_path() / child, depth + 1, " (included by " + line.origin() + ")" +
                             file.parent, child_section, snapshot, nesting);
                        return;
                    } else if (keyword == ".end") { ended = true; return; }
                    else if (keyword == ".model") models.push_back(line);
                    else if (keyword == ".bins") bin_rules.push_back(line);
                    else if (keyword == ".nodeset") nodesets.push_back(line);
                    else if (keyword == ".prebias") {
                        if (!prebias.empty()) fail("duplicate .prebias", "E_DUPLICATE");
                        prebias.push_back(line);
                    }
                    else if (keyword == ".temp") {
                        if (!temperatures.empty()) fail("duplicate .temp", "E_DUPLICATE");
                        temperatures.push_back(line);
                    }
                    else if (keyword == ".measure") queries.push_back(line);
                    else if (keyword == ".cascade" || keyword == ".tap" || keyword == ".edit")
                        cascades.push_back(line);
                    else if (keyword == ".tran" || keyword == ".ac" || keyword == ".hb" || keyword == ".op" || keyword == ".dc")
                        analyses.push_back(line);
                    else if (keyword == ".control")
                        fail("Mirch does not execute .control blocks. Declare the analysis and measurements "
                             "in the deck and run loops or edits in the caller. See docs/interface.md.", "E_DIRECTIVE");
                    else fail("unsupported directive " + keyword, "E_DIRECTIVE");
                }
                in.text = {};
            });
        }
        if (nesting != enclosing) fail(file.path + " missing .ends", "E_SUBCKT");
        if (parallel) fail(groups.back().header.origin() + " missing .endparallel", "E_PARALLEL");
        includes.erase(identity);
    }

    bool unchanged() const {
        std::array<char, 16384> chunk;
        for (const File& file : files) {
            if (file.path == "-") return false;
            std::ifstream input(file.path, std::ios::binary);
            if (!input) return false;
            View original = file.contents;
            while (input.read(chunk.data(), chunk.size()) || input.gcount()) {
                View bytes(chunk.data(), static_cast<size_t>(input.gcount()));
                if (!original.starts_with(bytes)) return false;
                original.remove_prefix(bytes.size());
            }
            if (input.bad() || !input.eof() || !original.empty()) return false;
        }
        return true;
    }
};

// One request can add two primitive queries and a derived result. Keep
// both boundaries when replacing a session's row-local --ask requests.
struct QueryPrefix { size_t primitive = 0, derived = 0; };

// A measurement can read resolved names and physical values. It never
// changes the devices. Both initial binding and later script probes use
// this same grammar, terminal lookup, windows and validation.
struct Observations {
    const Circuit& c;
    const Map<int>& nodes;
    const Map<int>& instances;
    const Map<ReplicaAlias>& aliases;
    std::function<double(View)> value;
    std::unordered_set<string> measures{};
    vector<bool> thermal{};

    bool temperature(int node) {
        if (node < 0 || !c.names[node].starts_with("@")) return false;
        // The node name alone is ambiguous. Index private temperatures
        // once per batch instead of scanning all devices for every probe.
        if (thermal.empty()) {
            thermal.resize(c.nodes);
            for (const auto& d : c.devices)
                if (d.physics_start >= 0 && thermal_sink_pin(d) >= 0)
                    thermal[d.physics_start] = true;
        }
        return thermal[node];
    }

    double field(Fields& fields, View key, double fallback) const {
        auto val = fields.take(key);
        return val.empty() ? fallback : value(val);
    }

    void reserve_name(const string& name) {
        if (!measures.insert(lower(name)).second)
            fail("duplicate measurement " + name, "E_DUPLICATE");
    }

    void query(Cursor& in, Query& q) {
        auto type = lower(in.word());
        in.require('(');
        auto pin = in.name();
        q.probe = type + "(" + string(pin);
        if (type == "i") {
            auto key = lower(pin);
            if (auto alias = aliases.find(key); alias != aliases.end()) {
                key = alias->second.name;
                q.current_copies = alias->second.copies;
            }
            auto it = instances.find(key);
            if (it == instances.end()) fail("unknown device " + string(pin), "E_PROBE");
            if (!bind_current(q,c,it->second,c.opt.analysis == Analysis::DC ? Analysis::Op : c.opt.analysis))
                fail("current through " + string(pin) + " requires a solved branch, R, fixed C, C(V) or G "
                     "in .ac, .op or .tran, I, F or an ordinary diode in .op or .tran, "
                     "or a MOS drain in .op", "E_PROBE");
        } else if (type == "v") {
            auto lookup = [&](View name) {
                auto key = lower(name);
                if (auto alias = aliases.find(key); alias != aliases.end()) key = alias->second.name;
                auto it = nodes.find(key);
                if (it == nodes.end()) fail("unknown node " + string(name), "E_PROBE");
                return it->second;
            };
            q.index = lookup(pin);
            if (in.eat(',')) {
                auto other = in.name();
                q.probe += "," + string(other);
                q.negative = lookup(other);
            }
            // Exposed private thermal unknowns use kelvin, never volts.
            bool a = temperature(q.index), b = temperature(q.negative);
            if (a != b && q.index >= 0 && q.negative >= 0)
                fail("cannot subtract voltage and temperature rise", "E_PROBE");
            q.thermal = a || b;
        } else fail("expected a v(node) or i(branch) probe", "E_PROBE");
        q.probe += ")";
        in.require(')');

        if (c.opt.analysis == Analysis::Op || c.opt.analysis == Analysis::DC) return;
        if (c.opt.analysis == Analysis::AC || c.opt.analysis == Analysis::HB) {
            auto mode = lower(in.word());
            if (mode == "real") q.metric = Metric::Real;
            else if (mode == "imag") q.metric = Metric::Imag;
            else if (mode == "mag") q.metric = Metric::Mag;
            else if (mode == "phase") q.metric = Metric::Phase;
            else fail("expected real, imag, mag or phase");
            if (c.opt.analysis == Analysis::HB) {
                Fields fields(in);
                auto index = [&](View key, int limit) {
                    double x = field(fields, key, 0);
                    if (std::abs(x) > limit || x != std::floor(x))
                        fail(string(key) + " must be an integer within the requested harmonics", "E_RANGE");
                    return static_cast<int>(x);
                };
                q.k = index("k", c.opt.harmonics);
                q.l = index("l", c.opt.harmonics2);
                fields.finish();
            }
            return;
        }

        Cursor start = in;
        auto mode = lower(in.word());
        if (mode == "min") q.metric = Metric::Min;
        else if (mode == "max") q.metric = Metric::Max;
        else if (mode == "integral") q.metric = Metric::Integral;
        else if (mode == "settled") q.metric = Metric::Settled;
        else in = start;
        Fields fields(in);
        if (q.metric == Metric::Value) {
            if (auto at = fields.take("at"); !at.empty()) {
                q.at = value(at);
                if (q.at < 0 || q.at > c.opt.stop) fail("at outside simulation interval", "E_WINDOW");
                fields.finish();
                return;
            }
            auto rise = fields.take("rise");
            auto fall = fields.take("fall");
            if (rise.empty() == fall.empty()) fail("expected at, rise, fall, min, max, settled or integral");
            q.metric = rise.empty() ? Metric::Fall : Metric::Rise;
            q.count = count(value(rise.empty() ? fall : rise), "crossing count");
            q.level = value(fields.take("level", true));
        }
        if (q.metric == Metric::Settled) {
            q.lower = field(fields, "lower", -infinity);
            q.upper = field(fields, "upper", infinity);
            if (q.lower == -infinity && q.upper == infinity)
                fail("settled needs lower=, upper= or both", "E_MEASURE");
            if (q.lower >= q.upper) fail("settled requires lower < upper", "E_MEASURE");
        }
        q.from = field(fields, "from", 0);
        q.to = field(fields, "to", c.opt.stop);
        if (q.from < 0 || q.to < q.from || q.to > c.opt.stop)
            fail("expected 0 <= from <= to <= stop", "E_WINDOW");
        if (q.metric == Metric::Settled && q.from == q.to)
            fail("settled requires a window of positive duration", "E_WINDOW");
        fields.finish();
    }

    void append(std::span<const Line> lines, vector<Query>& queries, DerivedPlan& derived) {
        if (measures.empty()) {
            for (const auto& q : queries) reserve_name(q.name);
            for (const auto& q : derived) reserve_name(q.name);
        }
        for (const auto& line : lines) line.parse([&](Cursor& in) {
            auto [label, first, target] = measurement(in);
            auto add = [&](string name, View body) {
                reserve_name(name);
                auto& q = queries.emplace_back();
                q.name = std::move(name);
                Cursor probe{body};
                query(probe, q);
                probe.finish();
                if (!target.empty() && q.metric != Metric::Rise && q.metric != Metric::Fall)
                    fail(q.name + " requires a rise or fall crossing", "E_MEASURE");
            };
            string name(label);
            if (target.empty()) return add(std::move(name), first);
            if (c.opt.analysis != Analysis::Tran)
                fail("trig and targ require .tran", "E_MEASURE");
            reserve_name(name);
            size_t i = queries.size();
            add(name + ".trig", first);
            add(name + ".targ", target);
            string probe = "elapsed(" + queries[i].name + ", " + queries[i+1].name + ")";
            derived.push_back({std::move(name), std::move(probe), Elapsed{i, i+1}});
        });
    }
};

// Keep the geometry index with its stable card addresses. Remember every
// resolved model input so a device-only edit can skip all card parsing.
struct CardTable {
    std::unordered_map<CardKey, std::pair<Kind, Model>, CardKeyHash> cards;
#ifdef MIRCH_BSIM4
    GeometryBins bins;
#endif
    Map<std::uint64_t> inputs;
};

// Native decks and explicit model imports share parameter evaluation,
// card validation and bin selection. No circuit is needed to bind a library.
struct CardBinding {
    const Deck& deck;
    bool legacy;
    size_t device_index = 0;
    Map<Param> params;
    Map<double> overrides;
    string method_override;
    CardTable local;
    const CardTable* table = &local;
    bool reading_cards = false;
    CardBinding(const Deck& source, const Overrides& set)
        : deck(source), legacy(deck.legacy), params(deck.params) {
        for (const auto& [name, val] : set) {
            if (name.empty() || val.empty()) fail("expected NAME=VALUE", "E_OVERRIDE");
            try {
                if (lower(name) == "tran.method") {
                    if (!method_override.empty()) fail("duplicate override", "E_OVERRIDE");
                    method_override = lower(val);
                    continue;
                }
                if (!overrides.emplace(lower(name), literal(val, legacy)).second)
                    fail("duplicate override", "E_OVERRIDE");
            } catch (const Error& e) {
                throw Error(e.code, "override " + name + " " + e.what());
            }
        }
    }

    double value(View expr, int depth = 0, View suffix = {}) {
        if (arithmetic_token(expr, [&](const string& name) { return params.contains(name); }))
            return arithmetic(expr, [&](View token) { return value(token, depth); }, legacy);
        // Historical SPICE writes the same arithmetic quoted ('1e-9 + 2*x')
        // or bare (temp1=parn1) instead of the native {name} / {(...)} forms.
        // Evaluate it with the same binder, so scope and scales survive.
        if (expr.starts_with('\'')) {
            if (expr.size() < 2 || !expr.ends_with('\''))
                fail("unterminated quoted parameter expression '" + string(expr) + "'", "E_PARAM");
            return expression(expr.substr(1, expr.size() - 2),
                              [&](View token) { return value(token, depth); }, legacy);
        }
        // A bare identifier is a parameter reference only when a
        // parameter of that name is declared. An unknown bare token
        // keeps the native literal diagnostic (E_NUMBER) instead of
        // being reported as an undefined parameter.
        string owned;
        if (is_identifier(expr) && params.contains(lower(expr))) {
            owned = "{" + string(expr) + "}";
            expr = owned; // owned lives for the rest of value()
        } else if (is_identifier(expr)) {
            return literal(expr, legacy); // undeclared bare token: E_NUMBER
        } else if (expr.starts_with('{') && !expr.ends_with('}')) {
            fail("expected a complete {name} token '" + string(expr) + "'", "E_PARAM");
        } else if (!expr.starts_with('{')) {
            if (is_numeric_shaped(expr)) return literal(expr, legacy);
            return expression(expr, [&](View token) { return value(token, depth); }, legacy);
        }
        auto name = lower(expr.substr(1, expr.size() - 2));
        double number = resolve(name, depth);
        if (reading_cards) local.inputs.emplace(name, std::bit_cast<std::uint64_t>(number));
        auto& param = params.at(name);
        // Most contexts cannot be patched in place. Every use must explicitly
        // opt in, including repeated uses of a parameter on multiple devices.
        if (suffix.empty() || param.expression.starts_with('{')) param.direct = false;
        if (param.direct) param.sites.push_back({device_index, string(suffix)});
        return number;
    }

    double resolve(const string& name, int depth = 0) {
        auto it = params.find(name);
        if (it == params.end()) fail("undefined parameter " + name, "E_PARAM");
        auto& p = it->second;
        if (p.state == Param::Active) fail("cyclic definition of " + name, "E_PARAM");
        if (p.state == Param::Ready) return p.value;
        if (depth >= 128) fail("parameter nesting exceeds 128", "E_PARAM");
        p.state = Param::Active;
        try {
            // Overrides are applied by replace() only after the
            // definition itself evaluates; an override never masks a
            // binding error in the definition.
            p.value = replace(name, value(p.expression, depth + 1));
        } catch (const Error& e) {
            p.state = Param::Unseen;
            throw Error(e.code, p.line.origin() + " parameter " + name + " " + e.what() + p.line.file->parent);
        }
        p.state = Param::Ready;
        return p.value;
    }

    double replace(const string& name, double original) {
        if (overrides.empty()) return original;
        auto match = overrides.extract(name);
        return match.empty() ? original : match.mapped();
    }

    double field(Fields& fields, View key, double fallback, bool direct = false) {
        auto val = fields.take(key);
        return val.empty() ? fallback : value(val, 0, direct ? key : View{});
    }

    void missing_model(const string& item, const string& family) {
        fail(item + " requires a build with " + family + " enabled. "
             "Run 'python3 tools/models.py' in the checkout. See docs/models.md.", "E_MODEL");
    }

    void model(Cursor& in, const Line& line, Map<Line>* locations, CardTable* scoped = nullptr) {
        in.word();
        Model m;
        auto in_name = in.name();
        m.name = line.scope;
        m.name += in_name;
        auto type = lower(in.word());
        Kind kind;
        Fields fields(in, in.eat('('));
        if (type == "d") {
            kind = Kind::D;
            DiodeCard diode;
            diode.is = positive(field(fields, "is", diode.is), "is");
            diode.n = positive(field(fields, "n", diode.n), "n");
            diode.eg = field(fields, "eg", diode.eg);
            diode.xti = field(fields, "xti", diode.xti);
            diode.tnom = field(fields, "tnom", diode.tnom);
            if (diode.eg < 0) fail("eg must be nonnegative", "E_RANGE");
            if (diode.tnom <= -273.15) fail("tnom must exceed absolute zero", "E_RANGE");
            auto rth_tok = fields.take("rth");
            if (!rth_tok.empty()) {
                double rth = positive(value(rth_tok), "rth");
                double cth = field(fields, "cth", 0.0);
                double cj0 = field(fields, "cj0", 0.0);
                if (cth < 0 || cj0 < 0)
                    fail("invalid thermal diode model parameters", "E_RANGE");
                const auto& tm = thermal_diode_model();
                auto pd = std::make_shared<PhysicsDeviceData>();
                pd->model = &tm;
                pd->model_name = m.name;
                pd->params.resize(tm.params.size(), 0.0);
                pd->params[0] = diode.is;
                pd->params[1] = diode.n;
                pd->params[2] = diode.eg;
                pd->params[3] = diode.xti;
                pd->params[4] = rth;
                pd->params[5] = cth;
                pd->params[6] = cj0;
                pd->params[7] = diode.tnom;
                pd->exposed_params = {{"is", 0}, {"rth", 4}, {"cth", 5}};
                m.physics_model = std::move(pd);
            } else m.set_diode(diode);
        } else if (type == "res") {
            kind = Kind::R;
            if (field(fields, "tce", 0) != 0)
                fail("RES requires TCE=0 for a fixed resistance", "E_MODEL");
            if (auto temp = fields.take("t_abs"); !temp.empty()) {
                if (value(temp) != -273.15)
                    fail("RES supports T_ABS=-273.15 for zero noise or omit T_ABS for ambient", "E_MODEL");
                m.noiseless = true;
            }
        } else if (type == "vswitch") {
            kind = Kind::Physics;
            const auto& law = vswitch_model();
            auto data = std::make_shared<PhysicsDeviceData>();
            data->model = &law;
            data->model_name = m.name;
            data->params.resize(law.params.size());
            for (int i=0; i<law.temp_k_param; ++i) {
                const auto& p = law.params[i];
                double v = field(fields,p.name,p.default_value);
                if (p.positive && (!(v > 0) || !std::isfinite(1/v)))
                    fail(p.name + " needs a positive finite resistance and conductance", "E_RANGE");
                data->params[i] = v;
                data->exposed_params.emplace_back(p.name,i);
            }
            double span = data->params[2]-data->params[3];
            if (!std::isfinite(span) || !std::isfinite(1/span))
                fail("VSWITCH needs distinct, resolvable VON and VOFF", "E_RANGE");
            m.physics_model = std::move(data);
        } else if (type == "sw" || type == "csw") {
            kind = Kind::Switch;
            const bool current = type == "csw";
            const double ron = positive(field(fields, "ron", 1), "ron");
            const double roff = positive(field(fields, "roff", 1e12), "roff");
            const double center = field(fields, current ? "it" : "vt", 0);
            const double half = field(fields, current ? "ih" : "vh", 0);
            if (half < 0) fail("switch hysteresis must be nonnegative", "E_RANGE");
            if (!std::isfinite(1/ron) || !std::isfinite(1/roff) ||
                !std::isfinite(center-half) || !std::isfinite(center+half) ||
                (half > 0 && center-half == center+half))
                fail("unresolved switch conductance or threshold", "E_RANGE");
            m.relay = std::make_shared<SwitchCard>(ron, roff, center-half, center+half, current);
        } else if (type == "njf" || type == "pjf") {
            kind = Kind::Physics;
            if (field(fields,"level",1) != 1)
                fail("only level 1 JFET models are supported", "E_MODEL");
            const auto& law = jfet_model();
            auto data = std::make_shared<PhysicsDeviceData>();
            data->model = &law;
            data->model_name = m.name;
            for (const auto& desc : law.params) {
                double x = desc.default_value;
                if (desc.name == "sign") x = type == "pjf" ? -1 : 1;
                else if (desc.stage == Stage::Model) x = field(fields, desc.name, x);
                if ((desc.positive && x <= 0) || (desc.nonnegative && x < 0) ||
                    (desc.name == "fc" && x > .95) || (desc.name == "tnom" && x <= -273.15))
                    fail("invalid JFET parameter " + desc.name, "E_RANGE");
                data->params.push_back(x);
            }
            m.physics_model = std::move(data);
        } else if (type == "psp103va") {
#ifdef MIRCH_OSDI
            // This is a module name. The separate integer LEVEL on these
            // cards belongs to PSP itself and is passed to the evaluator.
            m.level = 103;
            const double polarity = value(fields.take("type", true));
            if (polarity != 1 && polarity != -1)
                fail("PSP103VA requires type=1 or type=-1", "E_MODEL");
            kind = polarity > 0 ? Kind::NMOS : Kind::PMOS;
            parse_osdi(m, fields, [&](View token) { return value(token); }, kind);
#else
            missing_model("PSP103VA", "OSDI");
#endif
        } else if (type == "npn" || type == "pnp") {
            kind = type == "npn" ? Kind::NPN : Kind::PNP;
            if (field(fields, "level", 1) != 1)
                fail("only level 1 bipolar models are supported", "E_MODEL");
            parse_bipolar(m, fields, [&](View token) { return value(token); });
        } else if (type == "nmos" || type == "pmos" || type == "ekvn" || type == "ekvp") {
            kind = (type == "nmos" || type == "ekvn") ? Kind::NMOS : Kind::PMOS;
            // The experimental EKV-like law has its own explicit card names.
            // Never reinterpret a SPICE MOS2 card as this law.
            const bool ekv = type == "ekvn" || type == "ekvp";
            m.level = ekv ? 2 : count(field(fields, "level", m.level), "level");
            if (m.level == 1) {
                m.vto = field(fields, "vto", m.vto);
                m.kp = positive(field(fields, "kp", m.kp), "kp");
                m.phi = positive(field(fields, "phi", m.phi), "phi");
                m.lambda = field(fields, "lambda", m.lambda);
                m.gamma = field(fields, "gamma", m.gamma);
                m.cgs = field(fields, "cgs", m.cgs);
                m.cgd = field(fields, "cgd", m.cgd);
                if (m.lambda < 0 || m.gamma < 0 || m.cgs < 0 || m.cgd < 0)
                    fail("lambda, gamma, cgs and cgd must be nonnegative", "E_RANGE");
            } else if (ekv) {
                // Declarative Physics IR smooth charge-conserving EKV + Ward-Dutton MOSFET.
                const double sign = kind == Kind::PMOS ? -1.0 : 1.0;
                const auto& em = ekv_mos_model();
                auto pd = std::make_shared<PhysicsDeviceData>();
                pd->model = &em;
                pd->model_name = m.name;
                pd->params.resize(em.params.size(), 0.0);
                pd->params[0] = sign;
                pd->params[1] = field(fields, "vto", sign * 0.4);
                pd->params[2] = positive(field(fields, "kp", 200e-6), "kp");
                pd->params[3] = field(fields, "cox", 1e-2);
                pd->params[4] = positive(field(fields, "phi", 0.7), "phi");
                pd->params[5] = field(fields, "gamma", 0.0);
                pd->params[6] = field(fields, "lambda", 0.0);
                pd->params[7] = field(fields, "theta", 0.0);
                pd->params[8] = field(fields, "ucrit", 0.0);
                pd->params[9] = field(fields, "cgso", 0.0);
                pd->params[10] = field(fields, "cgdo", 0.0);
                pd->params[11] = field(fields, "cgbo", 0.0);
                pd->params[12] = field(fields, "cgs", 0.0);
                pd->params[13] = field(fields, "cgd", 0.0);
                pd->params[14] = field(fields, "tnom", 27.0);
                pd->params[15] = field(fields, "tcv", 1.5e-3);
                pd->params[16] = field(fields, "bex", -1.5);
                if (pd->params[3] < 0 || pd->params[5] < 0 || pd->params[6] < 0 ||
                    pd->params[7] < 0 || pd->params[8] < 0 || pd->params[9] < 0 ||
                    pd->params[10] < 0 || pd->params[11] < 0 || pd->params[12] < 0 ||
                    pd->params[13] < 0 || pd->params[14] <= -273.15)
                    fail("invalid EKV MOS parameter range", "E_RANGE");
                m.vto = pd->params[1];
                m.kp = pd->params[2];
                m.phi = pd->params[4];
                m.gamma = pd->params[5];
                m.lambda = pd->params[6];
                m.cgs = pd->params[12];
                m.cgd = pd->params[13];
                m.physics_model = std::move(pd);
            } else if (m.level == 54) {
#ifdef MIRCH_BSIM4
                m.bsim_version = fields.take("version");
                auto params = std::make_shared<vector<std::pair<string,double>>>();
                params->reserve(fields.items.size());
                bool mobility_terms = false;
                for (auto& [key, token] : fields.items) {
                    if (token.empty()) continue;
                    auto x = value(token);
                    if (key == "vth0" || key == "vtho") m.vth0 = x;
                    if (key == "u0") m.u0 = x;
                    if (key == "lu0" || key == "wu0" || key == "pu0") mobility_terms |= x != 0;
                    params->emplace_back(key, x);
                    token = {};
                }
                // A geometry-dependent fit can have an intercept outside
                // the SI range. Check its value at the actual Leff and Weff
                // during BSIM4 setup, before accepting a selected device.
                if (!mobility_terms && (m.u0 <= 0 || m.u0 > 1))
                    fail("u0 must be in (0, 1] m^2/Vs unless geometry terms correct it", "E_RANGE");
                m.bsim_params = std::move(params);
                validate_bsim(m);
#else
                missing_model("level=54", "BSIM4");
#endif
            } else if (m.cmg()) {
#ifdef MIRCH_OSDI
                parse_osdi(m, fields, [&](View token) { return value(token); }, kind);
#else
                missing_model("level=" + std::to_string(m.level), "OSDI");
#endif
            } else fail("unsupported MOS level " + std::to_string(m.level), "E_MODEL");
        } else fail("unsupported model type " + type, "E_MODEL");
        const bool mos1 = (kind == Kind::NMOS || kind == Kind::PMOS) && m.level == 1;
        const bool jfet = type == "njf" || type == "pjf";
        if (mos1 || jfet || m.bipolar || (kind == Kind::D && !m.physics_model)) {
            NoiseCard noise;
            noise.kf = field(fields, "kf", noise.kf);
            noise.af = field(fields, "af", noise.af);
            if (noise.kf < 0 || noise.af < 0) fail("kf and af must be nonnegative", "E_RANGE");
            if (mos1) {
                noise.cox = positive(field(fields, "noise_cox", noise.cox), "noise_cox");
                double nlev = field(fields, "nlev", noise.nlev);
                if (nlev < 0 || nlev > 3 || nlev != int(nlev))
                    fail("MOS1 nlev must be 0, 1, 2 or 3", "E_RANGE");
                noise.nlev = int(nlev);
            }
            if (noise != NoiseCard{}) m.set_basic({m.diode(), noise});
        }
        fields.finish();
        auto card_key = CardKey{lower(line.scope), lower(in_name)};
        auto& cards = scoped ? scoped->cards : local.cards;
        auto [it, added] = cards.emplace(card_key, std::pair{kind, m});
        if (!added) fail("duplicate model " + m.name, "E_DUPLICATE");
        if (locations) locations->emplace(it->first.name, line);
#ifdef MIRCH_BSIM4
        // Scoped cards are keyed by instance path, so their bin family
        // (scope, base name) is distinct from any global family.
        (scoped ? scoped->bins : local.bins).add(it->first, it->second, line);
#endif
    }

    void resolve_parameters() {
        for (auto& param : params) {
            try {
                resolve(param.first);
            } catch (const Error& e) {
                // Defer only a well-formed stochastic definition
                // (directly, quoted, or through an alias): it is not a
                // numeric value this binder can produce, and unused
                // distribution parameters in a shared library must not
                // block unrelated deterministic devices. Any actual read
                // still fails in resolve(). The typed code, not a
                // substring of the message, selects this case.
                if (e.code != "E_STOCHASTIC") throw;
            }
        }
    }

    void resolve_cards(Map<Line>* locations = nullptr) {
        if (table != &local) {
            // All parameters, including aliases, were resolved for this row.
            // On a hit replay the dependency marks used by Session::apply.
            const auto& deps = table->inputs;
            if (std::all_of(deps.begin(), deps.end(), [&](const auto& item) {
                return std::bit_cast<std::uint64_t>(params.at(item.first).value) == item.second;
            })) {
                for (const auto& item : deps) params.at(item.first).direct = false;
                return;
            }
            table = &local;
        }
        reading_cards = true;
        for (const auto& line : deck.models)
            line.parse([&](Cursor& in) { model(in, line, locations); });
        for (const auto& line : deck.bin_rules) line.parse([&](Cursor& in) {
            in.word();
#ifdef MIRCH_BSIM4
            auto name = lower(in.name());
            if (exact(name))
                fail(".bins " + name + " is shadowed by an exact model name", "E_BIN");
            local.bins.configure(CardKey{"", name}, lower(in.name()));
#else
            missing_model(".bins", "BSIM4");
#endif
        });
        reading_cards = false;
    }

    const std::pair<Kind, Model>* exact(const string& key) const {
        auto it = table->cards.find(CardKey{"", key});
        return it == table->cards.end() ? nullptr : &it->second;
    }
};

// Device, node and measurement state is local to an individual circuit
// binding and cannot leak into a prior or subsequent case.
struct Binding : CardBinding {
    using CardBinding::CardBinding;
    Circuit c;
    Map<int> nodes{{"0", -1}}, instances;
    Map<ReplicaAlias> aliases;
    bool has_bipolar = false, has_physics = false;
    struct PendingPair {
        size_t index;
        std::array<string,2> names;
    };
    CardTable scoped;

    // Walk instance scopes from innermost outward, checking exact
    // cards (including dotted names such as j.1) at each level before
    // moving outward. Only the empty scope falls through to global.
    const std::pair<Kind,Model>* lookup(View scope, const string& name) const {
        while (!scope.empty()) {
            auto it = scoped.cards.find(CardKey{lower(scope), name});
            if (it != scoped.cards.end()) return &it->second;
            scope.remove_suffix(1);
            auto dot = scope.rfind('.');
            if (dot == View::npos) break;
            scope = scope.substr(0, dot + 1);
        }
        return exact(name);
    }

    static View parent_scope(View scope) {
        if (scope.empty()) return scope;
        scope.remove_suffix(1);
        auto dot = scope.rfind('.');
        return dot == View::npos ? View{} : scope.substr(0, dot + 1);
    }

    vector<PendingPair> pairs;
    vector<std::pair<size_t,string>> controls;
    ThermalCases thermal_cases;
    BehaviorMap behaviors;

    string sweep_source;

    void dc_grid(Cursor& in) {
        c.opt.analysis = Analysis::DC;
        sweep_source = lower(in.name());
        if (overrides.contains(sweep_source + ".dc"))
            fail("cannot override a source swept by .dc", "E_OVERRIDE");
        auto& grid = c.sweep;
        grid.start = value(in.word());
        grid.stop = value(in.word());
        grid.step = value(in.word());
        if (!grid.step || (grid.stop != grid.start && (grid.stop > grid.start) != (grid.step > 0)))
            fail(".dc requires a nonzero step toward the stop value", "E_RANGE");
        // A closed grid makes a missing endpoint explicit. Allow for
        // roundoff in all three literals, including offset cancellation.
        auto span = (long double)grid.stop - grid.start;
        auto n = std::round(span/grid.step);
        if (!(n >= 0 && n < 100000))
            fail(".dc supports at most 100000 points", "E_RANGE");
        auto scale = std::max({std::abs(span),std::abs((long double)grid.start),
                               std::abs((long double)grid.stop)});
        auto tolerance = std::min(8*std::numeric_limits<double>::epsilon()*scale,
                                  1e-6L*std::abs(grid.step));
        if (std::abs(n*grid.step - span) > tolerance || (!n && span))
            fail(".dc step must divide the interval into a whole number of steps", "E_RANGE");
        grid.count = int(n)+1;
        double last = grid.start;
        for (int i=1; i<grid.count; ++i) {
            double next = grid.at(i);
            if (!std::isfinite(next) || (grid.step > 0 ? next <= last : next >= last))
                fail(".dc points must be distinct and finite. Increase the step.", "E_RANGE");
            last = next;
        }
    }

    void analysis(Cursor& in) {
        auto kind = lower(in.word());
        auto& o = c.opt;
        if (!method_override.empty() && kind != ".tran")
            fail("tran.method requires .tran", "E_OVERRIDE");
        if (!deck.prebias.empty() && kind != ".tran")
            fail(".prebias requires .tran init=prebias", "E_IC");
        if (kind == ".dc") return dc_grid(in);
        Fields fields(in);
        if (kind == ".tran") {
            o.analysis = Analysis::Tran;
            o.stop = positive(value(fields.take("to", true)), "to");
            o.maxstep = positive(replace("tran.maxstep", field(fields, "maxstep", o.maxstep)), "maxstep");
            o.rtol = positive(replace("tran.rtol", field(fields, "rtol", o.rtol)), "rtol");
            o.atol = positive(replace("tran.atol", field(fields, "atol", o.atol)), "atol");
            o.maxsteps = count(field(fields, "maxsteps", o.maxsteps), "maxsteps");
            auto method = lower(fields.take("method"));
            if (!method.empty() && method != "bdf" && method != "auto")
                fail("expected method=bdf or method=auto", "E_OPTION");
            if (!method_override.empty()) method = method_override;
            if (method == "bdf") o.bdf = true;
            else if (!method.empty() && method != "auto")
                fail("expected tran.method=bdf or tran.method=auto", "E_OVERRIDE");
            auto init = lower(fields.take("init"));
            if (init == "prebias" && deck.prebias.empty())
                fail("init=prebias requires .prebias v(node)=volts current_ramp=seconds", "E_IC");
            if (init != "prebias" && !deck.prebias.empty())
                fail(".prebias requires .tran init=prebias", "E_IC");
            if (init == "given") o.given = true;
            else if (!init.empty() && init != "op" && init != "prebias")
                fail("expected init=given, init=op or init=prebias");
        } else if (kind == ".ac" || kind == ".hb") {
            o.analysis = kind == ".ac" ? Analysis::AC : Analysis::HB;
            auto freq = fields.take("freq", true);
            o.freq = positive(o.analysis == Analysis::AC
                              ? replace("ac.freq", value(freq, 0, "ac.freq")) : value(freq), "freq");
            if (o.analysis == Analysis::HB) {
                o.harmonics = count(value(fields.take("harmonics", true)), "harmonics");
                if (auto f2 = fields.take("freq2"); !f2.empty()) {
                    o.freq2 = positive(value(f2), "freq2");
                    if (o.freq2 == o.freq) fail("HB requires distinct frequencies", "E_RANGE");
                    o.harmonics2 = count(value(fields.take("harmonics2", true)), "harmonics2");
                }
                if (auto samples = fields.take("samples"); !samples.empty())
                    o.samples = count(value(samples), "samples");
                int h = std::max(o.harmonics, o.harmonics2);
                if (h > 2047 || o.samples > 4096 || (o.samples && o.samples < 2*h + 1))
                    fail("HB requires 2*max(harmonics,harmonics2)+1 <= samples <= 4096", "E_RANGE");
                o.rtol = positive(field(fields, "rtol", o.rtol), "rtol");
            }
        }
        fields.finish();
    }

    void source(Cursor& in, Device& d, const string& key) {
        // Probe the keyword without consuming it, so plain and dc
        // values are read with the same field_value reader the
        // hierarchy rewriter uses.
        auto type = in.source_keyword();
        bool periodic = c.opt.analysis == Analysis::HB;
        bool harmonic = type == "tone" || type == "mix";
        if (harmonic && !periodic) fail("TONE and MIX require .hb", "E_ANALYSIS");
        if (periodic && (type == "pulse" || type == "pwl" || type == "ac" || type == "sin"))
            fail("HB sources require DC, TONE or MIX", "E_ANALYSIS");
        if (harmonic || type == "pulse" || type == "pwl" || type == "sin") {
            auto& args = d.source.args;
            in.word();
            in.require('(');
            do {
                args.push_back(value(in.argument()));
                if (in.eat(')')) break;
                in.eat(',');
            } while (true);
            if (type == "tone") {
                d.source.wave = Wave::Tone;
                if (args.size() != 4) fail("expected TONE(offset amplitude Hz phase_deg)");
                if (!rf::tone_order(args[2],c.opt.freq,c.opt.harmonics) &&
                    !rf::tone_order(args[2],c.opt.freq2,c.opt.harmonics2))
                    fail("TONE frequency must be a retained harmonic of .hb freq or freq2", "E_RANGE");
            } else if (type == "mix") {
                d.source.wave = Wave::Mix;
                if (args.size() != 6) fail("expected MIX(amplitude Hz1 phase_deg1 Hz2 phase_deg2 gain)");
                if (args[5] < 0) fail("MIX gain must be nonnegative", "E_RANGE");
                if (!c.opt.freq2 || !((args[1] == c.opt.freq && args[3] == c.opt.freq2) ||
                                      (args[3] == c.opt.freq && args[1] == c.opt.freq2)))
                    fail("MIX frequencies must match .hb freq and freq2", "E_RANGE");
            } else if (type == "sin") {
                d.source.wave = Wave::Sin;
                if (args.size() != 3) fail("expected SIN(offset amplitude Hz)");
                if (!(args[2] > 0) || !std::isfinite(std::abs(args[0]) + std::abs(args[1])) ||
                    !std::isfinite(d.source.sin_slope()))
                    fail("SIN requires positive frequency, finite amplitude and finite slope", "E_RANGE");
            } else if (type == "pulse") {
                d.source.wave = Wave::Pulse;
                if (args.size() != 7) fail("expected PULSE(low high delay rise fall width period)");
                double span = args[3] + args[4] + args[5];
                if (args[2] < 0 || args[3] <= 0 || args[4] <= 0 || args[5] < 0 || args[6] <= 0
                    || !std::isfinite(span) || span - args[6] > 4 * std::numeric_limits<double>::epsilon() * span)
                    fail("PULSE requires nonnegative delay and width, positive rise and fall, and rise + fall + width <= period", "E_RANGE");
            } else {
                d.source.wave = Wave::PWL;
                if (args.size() < 4 || args.size() % 2 || args.front() != 0)
                    fail("PWL requires two or more time/value pairs starting at time 0", "E_RANGE");
                for (size_t i = 2; i < args.size(); i += 2)
                    if (args[i] <= args[i - 2]) fail("PWL times must increase strictly", "E_RANGE");
            }
        } else if (type == "ac") {
            in.word();
            d.source.ac = value(in.field_value());
            d.value = replace(key + ".dc", 0);
            return;
        } else {
            if (type == "dc") in.word();
            d.value = replace(key + ".dc", value(in.field_value(), 0, "dc"));
        }
        if (!in.empty()) {
            if (periodic) fail("HB sources do not take an AC suffix", "E_ANALYSIS");
            if (lower(in.word()) != "ac") fail("only AC may follow a source value");
            d.source.ac = value(in.field_value());
        }
    }

    int node(View id) {
        auto [it, added] = nodes.emplace(lower(id), c.nodes);
        if (added) {
            c.names.emplace_back(id);
            ++c.nodes;
        }
        return it->second;
    }

    void device(Cursor& in, const Line& line) {
        device_index = c.devices.size();
        Device& d = c.devices.emplace_back();
        d.origin = line.origin();
        auto bare = in.name();
        d.name = line.scope;
        d.name += bare;
        char tag = d.name[line.scope.size()];
        if ('A' <= tag && tag <= 'Z') tag += 'a' - 'A';
        auto key = lower(d.name);
        if (!instances.emplace(key, c.devices.size() - 1).second)
            fail("duplicate device " + d.name, "E_DUPLICATE");
        if (tag == 'y') {
            thermal_cases.parse(in, line, d, device_index, [&](const string& field, View token) {
                return replace(key + "." + field, token.empty() ? 0.0 : value(token));
            });
            has_physics = true;
            return;
        }
        if (tag == 'k') {
            d.kind = Kind::K;
            auto& pair = pairs.emplace_back();
            pair.index = device_index;
            for (auto& name : pair.names) name = string(line.scope) + string(in.name());
            d.value = replace(key + ".k", value(in.field_value(),0,"k"));
            return;
        }
        if (behavioral(tag, in)) {
            auto law = deck.hierarchy ? std::move(behaviors.scoped.at(device_index)) :
                behaviors.read(tag,in, [](View pin) { return string(pin); },
                               [&](View token) { return value(token); });
            in.text = {};
            d.kind = Kind::Physics;
            d.physics = std::move(law.data);
            for (size_t i = 0; i < law.pins.size(); ++i) {
                int p = node(law.pins[i]);
                if (i < d.pin.size()) d.pin[i] = p;
                else d.physics->extra_pins.push_back(p);
            }
            has_physics = true;
            return;
        }
        bool four = tag == 'm' || tag == 'e' || tag == 'g' || tag == 't' || tag == 's';
        if (View("rclvidmegtqfhjsw").find(tag) == View::npos)
            fail("unsupported device " + d.name, "E_DEVICE");
        int pins = four ? 4 : (tag == 'q' || tag == 'j') ? 3 : 2;
        for (int i = 0; i < pins; ++i) d.pin[i] = node(in.name());

        switch (tag) {
        case 'r': case 'c': case 'l': {
            auto initial = [&](View token) {
                if (token.empty() && overrides.empty()) return;
                const string name = key + ".ic";
                if (token.empty() && !overrides.contains(name)) return;
                if (!c.opt.given) fail("ic requires .tran init=given", "E_IC");
                d.ic = replace(name, token.empty() ? 0. : value(token, 0, "ic"));
            };
            Cursor look = in;
            // Look ahead with the same reader used for the value itself,
            // so a quoted, parenthesized or function-call value is one
            // token and does not look like trailing thermal fields.
            auto first_word = look.field_value();
            bool named = look.eat('=');
            bool named_r = tag == 'r' && lower(first_word) == "r" && named;
            if (tag == 'c' && named) {
                Fields fields(in);
                double c0 = positive(replace(key + ".c0", value(fields.take("c0", true))), "c0");
                auto vc1 = fields.take("vc1"), vc2 = fields.take("vc2");
                if (!vc1.empty() || !vc2.empty()) {
                    double a = replace(key + ".vc1", vc1.empty() ? 0. : value(vc1));
                    double b = replace(key + ".vc2", vc2.empty() ? 0. : value(vc2));
                    if (!positive_capacitance(a,b))
                        fail("voltage capacitor requires vc1² < 4 vc2 or both coefficients zero", "E_RANGE");
                    initial(fields.take("ic"));
                    fields.finish();
                    d.kind = Kind::Physics;
                    d.physics = std::make_shared<PhysicsDeviceData>();
                    d.physics->model = &voltage_cap_model();
                    d.physics->params = {c0, a, b};
                    d.physics->params.resize(d.physics->model->params.size());
                    d.physics->exposed_params = {{"c0", 0}, {"vc1", 1}, {"vc2", 2}};
                    has_physics = true;
                    break;
                }
                // Moving capacitor: Cname p n c0=... c1=... [t0=...] t1=...
                double c1 = positive(replace(key + ".c1", value(fields.take("c1", true))), "c1");
                double t0 = replace(key + ".t0", field(fields, "t0", 0.0));
                double t1 = positive(replace(key + ".t1", value(fields.take("t1", true))), "t1");
                initial(fields.take("ic"));
                if (t0 < 0 || !(t1 > t0)) fail("moving capacitor requires 0 <= t0 < t1", "E_RANGE");
                fields.finish();
                const auto& cm = moving_cap_model();
                d.kind = Kind::Physics;
                d.physics = std::make_shared<PhysicsDeviceData>();
                d.physics->model = &cm;
                d.physics->params.resize(cm.params.size(), 0.0);
                d.physics->params[0] = c0;
                d.physics->params[1] = c1;
                d.physics->params[2] = t0;
                d.physics->params[3] = t1;
                d.physics->exposed_params = {{"c0", 0}, {"c1", 1}};
                has_physics = true;
                break;
            }
            if (tag == 'l' && named) {
                // Nonlinear Saturating Magnetic Inductor: Lname p n l0=... isat=... [rser=...]
                Fields fields(in);
                double l0 = positive(replace(key + ".l0", value(fields.take("l0", true))), "l0");
                double isat = positive(replace(key + ".isat", value(fields.take("isat", true))), "isat");
                double rser = replace(key + ".rser", field(fields, "rser", 0.0));
                if (rser < 0) fail("rser must be nonnegative", "E_RANGE");
                fields.finish();
                const auto& lm = sat_inductor_model();
                d.kind = Kind::Physics;
                d.physics = std::make_shared<PhysicsDeviceData>();
                d.physics->model = &lm;
                d.physics->params.resize(lm.params.size(), 0.0);
                d.physics->params[0] = l0;
                d.physics->params[1] = isat;
                d.physics->params[2] = rser;
                d.physics->exposed_params = {{"l0", 0}, {"isat", 1}};
                if (rser > 0) d.physics->exposed_params.emplace_back("rser", 2);
                has_physics = true;
                break;
            }
            if (named_r) {
                in.name();
                in.require('=');
                auto r = positive(replace(key + ".r", value(in.field_value())), d.name);
                if (!in.empty()) {
                    thermal_resistor(in, d, r, [&](const string& field, View token, double fallback) {
                        return replace(key + "." + field, token.empty() ? fallback : value(token));
                    });
                    has_physics = true;
                } else {
                    d.kind = Kind::R;
                    d.value = r;
                }
                break;
            }
            if (tag == 'r' && !look.empty()) {
                // R p n value rth=... or R p n model value.
                look.field_value();
                if (look.eat('=')) {
                    auto r = positive(replace(key + ".r", value(in.field_value())), d.name);
                    thermal_resistor(in, d, r, [&](const string& field, View token, double fallback) {
                        return replace(key + "." + field, token.empty() ? fallback : value(token));
                    });
                    has_physics = true;
                    break;
                }
                auto name = lower(in.name());
                auto card = lookup(line.scope, name);
                if (!card || card->first != Kind::R)
                    fail(d.name + " needs a RES model, got " + name, "E_MODEL");
                d.model = card->second;
            }
            d.kind = tag == 'r' ? Kind::R : tag == 'c' ? Kind::C : Kind::L;
            d.value = positive(replace(key + "." + tag, value(in.field_value(), 0, View(&tag, 1))), d.name);
            if (tag != 'r' && (!in.empty() || !overrides.empty())) {
                Fields fields(in);
                initial(fields.take("ic"));
                fields.finish();
            }
            break;
        }
        case 'v': case 'i':
            d.kind = tag == 'v' ? Kind::V : Kind::I;
            source(in, d, key);
            break;
        case 't': {
            if (c.opt.given || !deck.prebias.empty())
                fail("transmission lines require .op, .ac, .hb or .tran init=op", "E_ANALYSIS");
            d.kind = Kind::T;
            Fields fields(in);
            d.value = positive(replace(key + ".z0", value(fields.take("z0", true))), "z0");
            d.td = positive(replace(key + ".td", value(fields.take("td", true))), "td");
            fields.finish();
            break;
        }
        case 'f': case 'h':
            d.kind = tag == 'f' ? Kind::F : Kind::H;
            controls.emplace_back(device_index, string(line.scope) + string(in.name()));
            d.value = replace(key + ".gain", value(in.field_value()));
            break;
        case 'g': case 'e':
            d.kind = tag == 'g' ? Kind::G : Kind::E;
            d.value = value(in.field_value());
            break;
        case 's': case 'w': {
            const bool current = tag == 'w';
            if (current) controls.emplace_back(device_index, string(line.scope) + string(in.name()));
            auto name = lower(in.name());
            auto card = lookup(line.scope, name);
            if (!current && card && card->second.physics_model &&
                card->second.physics_model->model == &vswitch_model()) {
                d.kind = Kind::Physics;
                d.model = card->second;
                d.physics = std::make_shared<PhysicsDeviceData>(*d.model.physics_model);
                has_physics = true;
                if (!in.empty()) fail(d.name + " VSWITCH has no initial state", "E_IC");
                break;
            }
            if (!card || !card->second.relay || card->second.relay->current != current)
                fail(d.name + (current ? " needs a CSW model, got " : " needs an SW or VSWITCH model, got ") +
                     name, "E_MODEL");
            d.kind = Kind::Switch;
            d.model = card->second;
            if (!in.empty()) {
                auto state = lower(in.word());
                if (state != "off" && state != "on") fail(d.name + " expected ON or OFF", "E_IC");
                d.ic = state == "on";
            }
            if (c.opt.analysis != Analysis::Op && c.opt.analysis != Analysis::Tran)
                fail(d.name + " needs .op or .tran for a discrete switch", "E_ANALYSIS");
            break;
        }
        case 'j': {
            auto name = lower(in.name());
            auto card = lookup(line.scope, name);
            if (!card || !card->second.physics_model ||
                card->second.physics_model->model != &jfet_model())
                fail(d.name + " needs an NJF or PJF model, got " + name, "E_MODEL");
            d.kind = Kind::Physics;
            d.model = card->second;
            d.physics = std::make_shared<PhysicsDeviceData>(*d.model.physics_model);
            double area = in.empty() ? 1 : value(in.field_value());
            int slot = jfet_model().find_param("area");
            d.physics->params[slot] = positive(replace(key + ".area", area), "area");
            d.physics->exposed_params.emplace_back("area",slot);
            has_physics = true;
            break;
        }
        case 'q': {
            // Q c b e [substrate] model [area=...]. A token followed by
            // '=' starts the field list, so the prior token is the model.
            auto name = in.name();
            Cursor look = in;
            if (!look.empty()) {
                look.name();
                if (!look.eat('=')) {
                    d.pin[3] = node(name);
                    name = in.name();
                }
            }
            auto card = lookup(line.scope, lower(name));
            if (!card || !card->second.bipolar)
                fail(d.name + " needs an NPN or PNP model, got " + string(name), "E_MODEL");
            d.kind = card->first;
            d.model = card->second;
            Fields fields(in);
            d.value = positive(replace(key + ".area", field(fields, "area", 1)), "area");
            fields.finish();
            has_bipolar = true;
            break;
        }
        case 'd': case 'm': {
            auto name = lower(in.name());
            Fields fields(in);
            auto dimensions = [&](double default_w, double default_l) {
                d.w = positive(replace(key + ".w", field(fields, "w", default_w, true)), "w");
                d.l = positive(replace(key + ".l", field(fields, "l", default_l, true)), "l");
            };
            const std::pair<Kind, Model>* card = nullptr;
            bool named = false;
#ifdef MIRCH_BSIM4
            if (tag == 'm') {
                // Check exact cards and bin families at each instance
                // scope, innermost first, before falling through to the
                // global exact card or global family. A local bin must
                // not be masked by a global exact card.
                bool dims_done = false;
                auto ensure_dimensions = [&] {
                    if (!dims_done) { dims_done = true; dimensions(0, 0); }
                };
                for (View s = line.scope; !s.empty(); s = parent_scope(s)) {
                    CardKey family{lower(s), name};
                    auto it = scoped.cards.find(family);
                    if (it != scoped.cards.end()) { card = &it->second; named = true; break; }
                    if (scoped.bins.contains(family)) {
                        ensure_dimensions();
                        card = &scoped.bins.select(family, d.w, d.l);
                        break;
                    }
                }
                if (!card) {
                    if (const auto* global = exact(name)) { card = global; named = true; }
                    else if (table->bins.contains(CardKey{"", name})) {
                        ensure_dimensions();
                        card = &table->bins.select(CardKey{"", name}, d.w, d.l);
                    }
                }
            } else {
                card = lookup(line.scope, name);
                named = card != nullptr;
            }
#else
            card = lookup(line.scope, name);
            named = card != nullptr;
#endif
            if (!card) fail(d.name + " uses undefined model " + name, "E_MODEL");
            auto& [kind, model] = *card;
            if (tag == 'd' ? kind != Kind::D : kind != Kind::NMOS && kind != Kind::PMOS)
                fail(d.name + " is incompatible with model " + name, "E_MODEL");
            d.kind = kind;
            d.model = model;
            if (tag == 'm') {
                if (supports_threshold_shift(d)) {
                    auto shift = fields.take("delvto");
                    // Preserve the existing BSIM4 spelling ending in zero.
                    if (model.level == 54) {
                        auto alias = fields.take("delvt0");
                        if (!alias.empty()) {
                            if (!shift.empty()) fail("delvt0 duplicates delvto", "E_DUPLICATE");
                            shift = alias;
                        }
                    }
                    double x = shift.empty() ? 0 : value(shift);
                    if (model.level == 54 && overrides.contains(key + ".delvt0")) {
                        if (overrides.contains(key + ".delvto"))
                            fail("delvt0 duplicates delvto", "E_OVERRIDE");
                        x = replace(key + ".delvt0", x);
                    }
                    bind_threshold(d, replace(key + ".delvto", x));
                }
#ifdef MIRCH_OSDI
                if (model.psp()) {
                    dimensions(0, 0);
                    fields.finish();
                    break;
                }
                if (model.cmg()) {
                    d.nfin = positive(replace(key + ".nfin", field(fields, "nfin", d.nfin)), "nfin");
                    d.l = positive(replace(key + ".l", field(fields, "l", model.cmg_length())), "l");
                    fields.finish();
                    break;
                }
#endif
                if (named) dimensions(d.w, d.l);
                if (model.physics_model)
                    d.mult = positive(replace(key + ".m", field(fields, "m", 1.0)), "m");
#ifdef MIRCH_BSIM4
                if (model.level == 54) {
                    for (auto& [parameter, token] : fields.items) {
                        if (token.empty()) continue;
                        d.bsim_params.emplace_back(parameter, replace(key + "." + parameter, value(token)));
                        token = {};
                    }
                }
#endif
            }
            if (model.physics_model) {
                bind_physics_card(d);
                has_physics = true;
            }
            fields.finish();
            break;
        }
        }
    }

    // An explicit group describes N synchronized replicas. Check every pin,
    // including high-impedance MOS and controlled-source inputs. Each retained
    // stamp carries the group current. Indexed probes recover a single copy.
    void parallel_groups(const vector<Deck::Group>& groups) {
        if (groups.empty()) return;
        constexpr size_t outside = 0, unseen = size_t(-1);
        vector<size_t> owner(c.nodes, unseen);
        vector<bool> fixed(c.nodes);
        size_t next = 0;
        for (size_t i = 0; i < c.devices.size();) {
            if (next < groups.size() && i == groups[next].begin) {
                i = groups[next++].end;
                continue;
            }
            auto& d = c.devices[i++];
            for (int p : d.pin) if (p >= 0) owner[p] = outside;
            if (d.physics) for (int p : d.physics->extra_pins) if (p >= 0) owner[p] = outside;
            if (d.kind == Kind::V && (d.pin[0] < 0) != (d.pin[1] < 0))
                fixed[std::max(d.pin[0], d.pin[1])] = true;
        }

        for (size_t k = 0; k < groups.size(); ++k) {
            auto& group = groups[k];
            group.header.parse([&](Cursor& in) {
                in.word();
                int copies = count(value(in.word()), "replica count");
                std::unordered_map<int, bool> ports;
                while (!in.empty()) {
                    auto name = lower(in.name());
                    auto n = nodes.find(name);
                    if (n == nodes.end() || n->second < 0 || !fixed[n->second])
                        fail(name + " must be driven by an external voltage source to ground", "E_PARALLEL");
                    if (!ports.emplace(n->second, false).second)
                        fail("duplicate rail " + name, "E_PARALLEL");
                }
                for (size_t i = group.begin; i < group.end; ++i) {
                    auto& d = c.devices[i];
                    for (int p : d.pin) {
                        if (p < 0) continue;
                        auto port = ports.find(p);
                        if (port != ports.end()) {
                            port->second = true;
                        } else if (owner[p] == unseen || owner[p] == k + 1) {
                            owner[p] = k + 1;
                        } else {
                            fail(d.origin + " " + c.names[p] + " shared outside group. "
                                 "Declare the fixed rail or use distinct local nodes", "E_PARALLEL");
                        }
                    }
                    bool mos = d.kind == Kind::NMOS || d.kind == Kind::PMOS;
                    if (d.kind != Kind::R && d.kind != Kind::C && d.kind != Kind::D
                        && !(mos && d.model.level == 1))
                        fail(d.origin + " " + d.name + " requires explicit copies. "
                             "Only R, C, D and level 1 MOS are supported", "E_PARALLEL");
                    if (!scale_parallel(d, copies))
                        fail(d.origin + " " + d.name + " replica scaling out of range", "E_PARALLEL");
                }
                for (auto [p, used] : ports)
                    if (!used) fail("unused rail " + c.names[p], "E_PARALLEL");
            });
        }
    }

    void place(const vector<Line>& devices, const vector<Deck::Group>& groups) {
        c.has_parallel = !groups.empty();
        c.devices.reserve(devices.size());
        instances.reserve(devices.size());
        for (auto& line : devices) line.parse([&](Cursor& in) { device(in, line); });
        parallel_groups(groups);
        for (const auto& pair : pairs) {
            auto& d = c.devices[pair.index];
            for (int j=0; j<2; ++j) {
                const auto& name = pair.names[j];
                auto it = instances.find(lower(name));
                if (it == instances.end() || c.devices[it->second].kind != Kind::L)
                    fail(d.origin + " " + d.name + " expected a linear inductor named " + name, "E_COUPLING");
                d.windings[j] = it->second;
            }
        }
        if (!pairs.empty()) validate_couplings(c);
    }

    void temperature(Cursor& in) {
        in.word();
        c.opt.temp_c = value(in.word());
        validate_temperature(c, c.opt.temp_c, ".temp");
    }

    void nodesets() {
        if (deck.nodesets.empty()) return;
        std::unordered_set<int> seen;
        for (const auto& line : deck.nodesets) line.parse([&](Cursor& in) {
            in.word();
            if (c.opt.given || !deck.prebias.empty())
                fail(".nodeset requires a DC start. Omit init=given or init=prebias", "E_IC");
            if (c.has_parallel)
                fail(".nodeset requires explicit instances outside .parallel", "E_IC");
            do {
                if (in.empty() || lower(in.word()) != "v")
                    fail("expected .nodeset v(node)=volts", "E_IC");
                in.require('(');
                auto name = in.name();
                auto it = nodes.find(lower(name));
                if (it == nodes.end()) fail("unknown .nodeset node " + string(name), "E_IC");
                if (it->second < 0) fail("cannot seed ground with .nodeset", "E_IC");
                if (!seen.insert(it->second).second)
                    fail("duplicate .nodeset for " + string(name), "E_DUPLICATE");
                in.require(')');
                in.require('=');
                c.nodeset.push_back({it->second, value(in.word()), line.origin()});
            } while (!in.empty());
        });
    }

    void prebias(Cursor& in, const Line& line) {
        in.word();
        if (c.has_parallel) fail("prebias requires explicit instances outside .parallel", "E_IC");
        auto& start = c.prebias;
        std::unordered_set<int> clamped;
        while (!in.empty()) {
            auto key = lower(in.word());
            if (key == "current_ramp") {
                if (start.current_ramp) fail("duplicate current_ramp", "E_DUPLICATE");
                in.require('=');
                start.current_ramp = positive(value(in.word()), key);
                if (start.current_ramp >= c.opt.stop)
                    fail("current_ramp must end before the transient stop", "E_RANGE");
            } else if (key == "v") {
                in.require('(');
                auto name = in.name();
                auto it = nodes.find(lower(name));
                if (it == nodes.end()) fail("unknown prebias node " + string(name), "E_IC");
                if (it->second < 0) fail("cannot prebias ground", "E_IC");
                if (!clamped.insert(it->second).second)
                    fail("duplicate clamp for " + string(name), "E_DUPLICATE");
                in.require(')');
                in.require('=');
                start.clamps.push_back({it->second, value(in.word()), line.origin()});
            } else fail("expected v(node)=volts or current_ramp=seconds", "E_IC");
        }
        if (!start || !start.current_ramp)
            fail("supply .prebias v(node)=volts current_ramp=seconds", "E_IC");
    }

    Circuit build(const vector<Line>& queries, QueryPrefix& keep, size_t extra = 0) {
        resolve_parameters();
        deck.analyses.front().parse([&](Cursor& in) { analysis(in); });
        resolve_cards();

        if (deck.hierarchy) {
            std::deque<string> generated;
            auto groups = deck.groups;
            vector<Line> models;
            auto flat = expand(deck.devices, generated, overrides,
                               {[&](View token) { return value(token); },
                                [&](const string& name) { return params.contains(name); }},
                               groups, queries, aliases, models, behaviors, deck.legacy);
            for (const auto& line : models)
                line.parse([&](Cursor& in) { model(in, line, nullptr, &scoped); });
            place(flat, groups);
        } else {
            place(deck.devices, deck.groups);
        }
        if (c.opt.analysis == Analysis::DC) {
            auto it = instances.find(sweep_source);
            if (it == instances.end())
                fail(deck.analyses.front().origin() + " unknown .dc source " + sweep_source, "E_ANALYSIS");
            c.sweep.device = it->second;
            const auto& d = c.devices[c.sweep.device];
            if ((d.kind != Kind::V && d.kind != Kind::I) || d.source.wave != Wave::DC)
                fail(d.origin + " .dc requires a constant independent voltage or current source", "E_ANALYSIS");
        }
        for (auto& line : deck.temperatures) line.parse([&](Cursor& in) { temperature(in); });
        if (!deck.cascades.empty()) {
            if (!deck.groups.empty() || deck.hierarchy)
                fail(deck.cascades.front().origin() + " use .cascade in a flat deck without .parallel", "E_CASCADE");
            parse_cascades(deck.cascades, c, overrides, [&](View token) { return value(token); },
                           [&](View name) { return node(name); });
        }
        nodesets();
        for (const auto& line : deck.prebias) line.parse([&](Cursor& in) { prebias(in, line); });
        if (has_bipolar) expand_bipolar(c);
        if (has_physics) {
            int first = c.nodes;
            prepare_physics(c);
            thermal_cases.connect(c,instances);
            for (int i = first; i < c.nodes; ++i)
                if (!nodes.emplace(lower(c.names[i]), i).second)
                    fail("private node conflicts with " + c.names[i], "E_DUPLICATE");
        }
        if (!overrides.empty())
            fail("unknown or inapplicable override " + overrides.begin()->first, "E_OVERRIDE");
        for (auto& d : c.devices) {
            if (d.kind == Kind::D) validate_diode(d, c.opt.temp_c);
            if (d.physics && d.physics->model == &thermal_resistor_model())
                validate_thermal_resistor(d,c.opt.temp_c);
            bool phys_branch = d.kind == Kind::Physics && d.physics && d.physics->model &&
                               d.physics->model->num_branches() > 0;
            if (d.kind == Kind::V || d.kind == Kind::L || d.kind == Kind::E || d.kind == Kind::H || phys_branch) {
                d.branch = c.size();
                c.names.push_back("i(" + d.name + ")");
            }
        }
        // Resolve after allocating every branch. A forward reference and
        // a control in a child instance must see the same solved unknown.
        for (const auto& [index, name] : controls) {
            auto& d = c.devices[index];
            auto it = instances.find(lower(name));
            if (it == instances.end() || c.devices[it->second].kind != Kind::V)
                fail(d.origin + " " + d.name + " expected an independent voltage source named " +
                     name + " for current control", "E_CONTROL");
            d.control = c.devices[it->second].branch;
        }
        if (has_physics) {
            for (auto& d : c.devices)
                if (d.physics && d.physics->model) resolve_physics_pins(d, d.physics->resolved_pins);
        }
        Observations obs{c, nodes, instances, aliases, [&](View text) { return value(text); }};
        std::span lines{queries};
        obs.append(lines.first(lines.size() - extra), c.queries, c.derived);
        keep = {c.queries.size(), c.derived.size()};
        if (extra) obs.append(lines.last(extra), c.queries, c.derived);
        return std::move(c);
    }
};
} // namespace

struct ModelLibrary::Data {
    Deck source;
    CardBinding binding;
    input::Map<input::Line> locations;

    Data(const string& path, const string& section, const Deck* snapshot = nullptr)
        : source(path, false, Deck::Purpose::Models, input::lower(section), snapshot), binding(source, {}) {
        binding.resolve_parameters();
        binding.resolve_cards(&locations);
    }

    [[noreturn]] void missing(const string& name) const {
        throw Error("E_MODEL", source.files.front().path + " has no model named " + name);
    }
};

ModelLibrary::ModelLibrary(const string& path, const string& section)
try : data(std::make_unique<Data>(path, section)) {}
catch (const std::system_error& e) {
    throw Error("E_IO", path + " " + e.what());
}
ModelLibrary::ModelLibrary(const ModelLibrary& snapshot, const string& section)
    : data(std::make_unique<Data>(snapshot.data->source.files.front().path, section,
                                  &snapshot.data->source)) {}
ModelLibrary::~ModelLibrary() = default;

void ModelLibrary::visit_sources(const InputVisitor& visit) const {
    for (const auto& file : data->source.files) visit(file.path, file.contents);
}
bool ModelLibrary::unchanged() const { return data->source.unchanged(); }

int ModelLibrary::level(const string& name) const {
    auto key = input::lower(name);
    if (const auto* card = data->binding.exact(key)) return card->second.level;
#ifdef MIRCH_BSIM4
    if (data->binding.table->bins.contains(input::CardKey{"", key})) {
        data->binding.table->bins.validate(input::CardKey{"", key});
        return 54;
    }
#endif
    data->missing(name);
}

ModelCard ModelLibrary::resolve(const string& name, double w, double l) const {
    auto key = input::lower(name);
    const auto* card = data->binding.exact(key);
#ifdef MIRCH_BSIM4
    if (!card && data->binding.table->bins.contains(input::CardKey{"", key})) {
        try {
            if (!(w > 0 && l > 0 && std::isfinite(w) && std::isfinite(l)))
                throw Error("E_BIN", name + " requires positive finite width and length for bin selection");
            card = &data->binding.table->bins.select(input::CardKey{"", key}, w, l);
        } catch (const Error& e) {
            throw Error(e.code, data->source.files.front().path + " " + e.what());
        }
    }
#else
    (void)w;
    (void)l;
#endif
    if (!card) data->missing(name);
    const auto& line = data->locations.at(input::lower(card->second.name));
    return {card->first, card->second, line.file->path, line.line, line.origin() + line.file->parent};
}

struct PreparedDeck::Data {
    Deck source;
    std::unique_ptr<const CardTable> table;
    Circuit circuit;
    input::Map<int> instances, nodes;
    input::Map<input::ReplicaAlias> aliases;
    bool accepts_probes = false;
    input::Map<Param> params;
    vector<string> questions;
    QueryPrefix keep;
    bool started = false;
    string frequency_parameter;
    bool patchable = false;
    Data(const string& path, bool legacy) : source(path, legacy) {}
};

PreparedDeck::PreparedDeck(const string& path, bool legacy)
try : data(std::make_unique<Data>(path, legacy)) {}
catch (const std::system_error& e) {
    throw Error("E_IO", path + " " + e.what());
}

PreparedDeck::~PreparedDeck() = default;

void PreparedDeck::visit_sources(const InputVisitor& visit) const {
    for (const auto& file : data->source.files) visit(file.path, file.contents);
}
bool PreparedDeck::unchanged() const { return data->source.unchanged(); }

static void check_request(const string& body) {
    if (body.find_first_of("\r\n") != string::npos || body.find('\0') != string::npos)
        throw Error("E_ASK", "--ask expects a single measurement body.");
}

namespace {

struct Requests {
    std::deque<input::File> files;
    vector<input::Line> lines;

    void append(const vector<string>& bodies, size_t offset = 0) {
        for (const auto& body : bodies) {
            check_request(body);
            auto& file = files.emplace_back("--ask", ".measure " + body, "");
            lines.push_back({&file, static_cast<int>(offset + files.size()), file.contents});
        }
    }
};

bool numeric_requests(const vector<string>& bodies) {
    return std::none_of(bodies.begin(), bodies.end(), [](const string& s) {
        return s.find('{') != string::npos;
    });
}

} // namespace

void PreparedDeck::ask(const vector<string>& bodies) {
    if (data->started) throw Error("E_ASK", "Add measurement requests before binding the deck.");
    for (const auto& body : bodies) check_request(body);
    data->questions.insert(data->questions.end(), bodies.begin(), bodies.end());
}

Circuit& PreparedDeck::bind(const Overrides& set, const vector<string>& extra) {
    data->started = true;
    data->patchable = false;
    data->circuit = {};
    data->instances.clear();
    data->accepts_probes = false;
    data->nodes.clear();
    data->aliases.clear();
    data->params.clear();
    Binding binding(data->source, set);
    if (data->table) binding.table = data->table.get();
    if (data->questions.empty() && extra.empty()) {
        data->circuit = binding.build(data->source.queries, data->keep);
    } else {
        // Hierarchical expansion needs all probes up front to preserve
        // selected replica aliases. Keep the loaded sources immutable.
        Requests requests;
        requests.lines = data->source.queries;
        requests.append(data->questions);
        requests.append(extra);
        data->circuit = binding.build(requests.lines, data->keep, extra.size());
    }
    // Publish only a completely validated table. Moving an unordered_map
    // preserves the card addresses referenced by its geometry bins.
    if (binding.table == &binding.local && !binding.local.cards.empty())
        data->table = std::make_unique<const CardTable>(std::move(binding.local));
    data->instances = std::move(binding.instances);
    // Explicit X leaves have unique qualified names and ordinary primitive
    // values. A scoped parameter such as X1.w cannot alias X1.Mn.w because
    // parameter names exclude dots. Indexed banks still require expansion.
    data->patchable = !binding.has_bipolar && !binding.has_physics &&
        binding.scoped.cards.empty() && data->source.groups.empty() &&
        data->source.cascades.empty() &&
        (data->source.models.empty() ||
         std::none_of(data->circuit.devices.begin(), data->circuit.devices.end(),
                     // Session patches source and passive values around
                     // BSIM4. Its geometry and model edits require binding.
                     [](const Device& d) { return d.model.level != 1 && d.model.level != 54; }));
    // Retain the existing name index for interactive observations. A
    // parameterized request participates in dependency tracking. Indexed
    // banks and private model layouts can require different probe bindings.
    if (data->patchable && numeric_requests(extra) &&
        (data->source.models.empty() ||
         std::all_of(data->circuit.devices.begin(), data->circuit.devices.end(),
                     [](const Device& d) { return d.model.level == 1; }))) {
        data->accepts_probes = true;
        data->nodes = std::move(binding.nodes);
        data->aliases = std::move(binding.aliases);
    }
    // A sweep may vary a parameter iff frequency is its only use. In
    // particular a source, model, alias or component can read it too.
    // Never hand an analysis site to the device-only patcher.
    data->frequency_parameter.clear();
    if (data->circuit.opt.analysis == Analysis::AC) {
        for (auto& [name, p] : binding.params) {
            if (p.sites.empty() || p.sites.front().suffix != "ac.freq") continue;
            if (p.direct && p.sites.size() == 1) data->frequency_parameter = name;
            p.direct = false;
        }
    }
    if (data->patchable && std::none_of(set.begin(), set.end(), [](const auto& item) {
            return item.first.find('.') != string::npos;
        })) data->params = std::move(binding.params);
    return data->circuit;
}

bool PreparedDeck::replace_requests(const vector<string>& extra) {
    if (!data->accepts_probes || !numeric_requests(extra)) return false;
    try {
        Requests requests;
        requests.append(extra, data->questions.size());
        auto& c = data->circuit;
        auto [primitive, derived] = data->keep;
        if (primitive > c.queries.size() || derived > c.derived.size()) return false;
        vector<Query> next(c.queries.begin(), c.queries.begin()+primitive);
        DerivedPlan plan(c.derived.begin(), c.derived.begin()+derived);
        Observations{c, data->nodes, data->instances, data->aliases,
                     [&](View text) { return input::literal(text, data->source.legacy); }}
            .append(requests.lines, next, plan);
        c.queries.swap(next);
        c.derived.swap(plan);
        return true;
    } catch (const Error&) {
        // Rebinding reports diagnostics in the ordinary validation order.
        return false;
    }
}

const vector<ParamSite>* PreparedDeck::sites(const string& name) const {
    auto it = data->params.find(name);
    if (it == data->params.end() || !it->second.direct || it->second.sites.empty()) return nullptr;
    return &it->second.sites;
}

bool PreparedDeck::patchable() const { return data->patchable; }
const string& PreparedDeck::frequency_parameter() const { return data->frequency_parameter; }

int PreparedDeck::device_index(const string& name) const {
    auto it = data->instances.find(input::lower(name));
    return it == data->instances.end() ? -1 : it->second;
}

double parse_literal(const string& value, bool legacy) { return input::literal(value, legacy); }

Circuit parse(const string& path, const Overrides& set, bool legacy) {
    PreparedDeck deck(path, legacy);
    return std::move(deck.bind(set));
}
} // namespace mirch
