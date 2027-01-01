#include "junction_diode.hpp"
#include "passive_input.hpp"
#include "mi_elaborate.hpp"
#include "bipolar.hpp"
#include "error.hpp"
#include "stamp.hpp"
#include "sine.hpp"
#include "magnetics.hpp"
#include "mi_net_hint.hpp"
#include "model_library.hpp"
#include "mi_spice.hpp"
#include "statistical.hpp"
#include "physics_models.hpp"
#include "threshold_shift.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <set>
#include <span>

namespace mirch::mi {

bool intrinsic(const string& type) {
    static const std::set<string> names{"R","C","L","K","T","V","I","E","G","D",
                                        "MOS","NMOS","PMOS","BJT","NPN","PNP"};
    return names.contains(type);
}

bool model_declaration(const string& type, const vector<Arg>& args) {
    if (type == "NMOS" || type == "PMOS") return true;
    if (type != "NPN" && type != "PNP") return false;
    // A wired NPN/PNP is one physical instance with a private card.
    return std::none_of(args.begin(), args.end(), [](const Arg& arg) {
        return arg.key == "c" || arg.key == "b" || arg.key == "e" || arg.key == "s";
    });
}

namespace {

[[noreturn]] void fail(const SourceSpan& at, const string& message, const string& code = "E_BIND") {
    throw Error(code, at.location() + " " + message);
}

void check(Quantity q, Dimension expected, const SourceSpan& at, const string& path) {
    try {
        require(q, expected, path);
    } catch (const Error& e) {
        fail(at, e.what(), e.code);
    }
}

// Consume named arguments once. Positional syntax exists only where the
// constructor explicitly supplies an ordered signature.
struct Arguments {
    const SourceSpan& site;
    string path;
    std::map<string, const Arg*> fields;

    Arguments(const SourceSpan& site, const string& path, const vector<Arg>& args,
              vector<string> positional = {}, std::string_view constructor = {}) : site(site), path(path) {
        size_t i = 0;
        bool named = false;
        for (auto& a : args) {
            string key = a.key;
            if (key.empty()) {
                if (named) fail(a.source, path + " positional argument after named argument");
                if (i >= positional.size())
                    fail(a.source, path + (positional.empty() ?
                         " requires named arguments" : " has too many positional arguments"));
                key = positional[i++];
            } else named = true;
            if (!fields.emplace(key, &a).second) {
                string hint;
                if (constructor=="D" && key=="n")
                    hint = ". The n argument names the negative terminal. Use ideality= for the diode emission coefficient.";
                fail(a.source, path + " duplicate argument " + key + hint, "E_DUPLICATE");
            }
        }
    }

    const Arg* take(const string& name) {
        auto entry = fields.extract(name);
        return entry.empty() ? nullptr : entry.mapped();
    }

    const Arg& need(const string& name) {
        auto a = take(name);
        if (!a) fail(site, path + " missing argument " + name);
        return *a;
    }

    void finish() const {
        if (fields.empty()) return;
        const auto& [key, arg] = *fields.begin();
        if (key == "ic" || key == "initial")
            fail(arg->source, path + " initial state belongs in the experiment. Use start=state(...)", "E_IC");
        fail(arg->source, path + " unknown argument " + key, "E_FIELD");
    }
};

// The temporary derivative is active only while evaluating a requested
// override direction. Ordinary designs keep no per-binding gradient storage.
struct Pending : Binding {
    std::optional<long double> derivative;
};

struct Slot {
    const Param* declaration;
    std::optional<Pending> supplied;
    bool resolving = false;

    bool per_use() const {
        return !supplied && declaration->expr.kind == Expr::Kind::Spice &&
               input::statistics::per_use(declaration->expr.text);
    }
};

struct Scope {
    string prefix;
    // A component closes over its defining file, never its caller.
    Scope* globals = nullptr;
    const ComponentLibrary* library = nullptr;
    const ModelImport* wrappers = nullptr;
    const Component* wrapper = nullptr;
    std::shared_ptr<const ModelLibrary> local;
    std::map<string, SourceSpan> names;
    std::map<string, Slot> slots;
    std::map<string, int> nets;

    Scope& file() { return globals ? *globals : *this; }
    Scope& lookup(const string& name) { return names.contains(name) ? *this : file(); }

    void declare(const string& name, const SourceSpan& at) {
        auto [it, ok] = names.emplace(name, at);
        if (!ok) fail(at, "duplicate name " + prefix + name + ", first declared at " +
                      it->second.location(), "E_DUPLICATE");
    }
};

// A reader may combine declarations shared by all experiments and declarations
// local to one selected experiment. Keep lexical visibility independent of that
// storage layout without copying any expressions or source positions.
struct Body {
    std::span<const Param> params, analyses, queries;
    std::span<const Name> nets;
    std::span<const Call> instances;

    Body(const Block& b) : params(b.params), analyses(b.analyses), queries(b.queries),
                           nets(b.nets), instances(b.instances) {}
};

struct Card {
    Kind kind;
    Model model;
    SourceSpan source;
};

Dimension bipolar_unit(std::string_view key) {
    if (key == "is" || key == "ikf" || key == "ise" || key == "ikr" ||
        key == "isc" || key == "itf" || key == "iss" || key == "irb") return current_dim;
    if (key == "vaf" || key == "var" || key == "vje" || key == "vtf" ||
        key == "vjc" || key == "vjs" || key == "eg") return voltage_dim;
    if (key == "rc" || key == "rb" || key == "rbm" || key == "re") return resistance_dim;
    if (key == "cje" || key == "cjc" || key == "cjs") return capacitance_dim;
    if (key == "tf" || key == "tr") return time_dim;
    if (key == "tnom") return temperature_dim;
    if (key.starts_with("ct")) return {.kelvins=-1};
    if (key.starts_with("tvj")) return {.volts=1, .kelvins=-1};
    return scalar_dim;
}

// Foreign punctuation belongs to the card key. Render the selected model
// in a form that can be pasted into a checked declaration, including bins.
string model_reference(const string& ns, const string& key) {
    auto letter = [](char c) { return c == '_' || (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z'); };
    if (!key.empty() && letter(key.front()) &&
        std::all_of(key.begin(), key.end(), [&](char c) { return letter(c) || (c >= '0' && c <= '9'); }))
        return ns + "." + key;
    return ns + "[\"" + key + "\"]";
}

// Never correct an index or redirect a leaf edit to a shared parameter.
// Offer only keys in the exact namespace the caller addressed.
string override_hint(const Design& d, const string& key) {
    // Diagnose the first missing or invalid index before suggesting fields.
    // A bare array name can otherwise elicit unrelated top-level parameters.
    for (size_t start = 0; start < key.size();) {
        auto end = key.find('.', start);
        auto bracket = key.find('[', start);
        auto item = key.substr(0, end);
        if (!d.occurrences.contains(item)) {
            auto name = key.substr(0, std::min(end, bracket));
            auto array = d.occurrences.find(name + "[0]");
            if (array != d.occurrences.end())
                return ". " + name + " requires an explicit index from 0 to " +
                       std::to_string(array->second.array_count - 1) +
                       " (declared at " + array->second.source.location() + ")";
            break;
        }
        if (end == string::npos) break;
        start = end + 1;
    }
    auto dot = key.rfind('.');
    string prefix = dot == string::npos ? "" : key.substr(0, dot+1);
    if (d.occurrences.contains(key)) prefix = key + ".";
    vector<string> choices;
    for (auto it = d.parameters.lower_bound(prefix); it != d.parameters.end(); ++it) {
        const auto& [path, binding] = *it;
        if (!path.starts_with(prefix)) break;
        if (path.find_first_of(".[", prefix.size()) != string::npos) continue;
        if (choices.size() == 4) {
            choices.push_back("...");
            break;
        }
        choices.push_back(path + " (" + unit_name(binding.value.dim) + ")");
    }
    if (!choices.empty()) {
        string message = ". Available here";
        for (size_t i = 0; i < choices.size(); ++i)
            message += (i ? ", " : " ") + choices[i];
        return message;
    }
    return ". Use mirch inspect to find an exact physical path";
}

struct Elaboration {
    Design design;
    Scope top;
    std::map<string, Scope> modules;
    std::map<string, const Component*> types;
    std::map<string, Card> cards;
    struct Coupling {
        size_t index;
        std::array<string,2> names;
    };
    vector<Coupling> couplings;
    bool has_bipolar = false;
    std::shared_ptr<const BasicCard> last_diode;
    std::map<string, const ModelImport*> libraries;
    std::map<string, std::pair<Quantity, SourceSpan>> overrides;

    Scope& module(const string& prefix) {
        return prefix.empty() ? top : modules.at(prefix);
    }

    void declare_import(const string& name, const SourceSpan& source) {
        const auto begin = name.rfind('.') + 1;
        module(name.substr(0, begin)).declare(name.substr(begin), source);
    }

    Elaboration(const Overrides& edits, const string& wrt) {
        design.edit.name = wrt;
        design.nodes.emplace("0", -1);
        for (size_t i = 0; i < edits.size(); ++i) {
            auto& [target, literal] = edits[i];
            SourceSpan source{"<override>", i+1, 1};
            Quantity value;
            try {
                value = parse_quantity(literal);
            } catch (const Error& e) {
                fail(source, target + " " + e.what(), e.code);
            }
            if (!overrides.emplace(target, std::pair{value, source}).second)
                fail(source, "duplicate override " + target, "E_OVERRIDE");
        }
    }

    const Binding& bind(const string& path, Pending b) {
        auto edit = overrides.extract(path);
        if (edit) {
            auto& [qty, source] = edit.mapped();
            check(qty, b.value.dim, source, path);
            b.value = qty;
            b.source = source;
            b.overridden = true;
            b.dependencies.clear();
            b.derivative.reset();
        }
        if (path == design.edit.name) {
            design.edit.nominal = b.value.value;
            design.edit.unit = unit_name(b.value.dim);
            b.derivative = 1;
        }
        if (b.derivative) design.direction.emplace(path,*b.derivative);
        auto [it, ok] = design.parameters.emplace(path, std::move(b));
        if (!ok) fail(it->second.source, "duplicate binding " + path, "E_DUPLICATE");
        return it->second;
    }

    static Quantity unit(const Expr& e) { return parse_quantity(e.args.at(0).expr.text); }

    // SPICE expressions see scalar values only. Undo the formal's unit
    // conversion before evaluating native arithmetic, then attach the
    // destination unit exactly once. Record each dependency by occurrence.
    Pending spice(Scope& scope, const Expr& e, const SourceSpan& decl, int depth) try {
        Pending b{{{}, decl, e.source, {}, false}, {}};
        std::map<string,long double> active;
        auto lookup = [&](const string& key) {
            auto slot = scope.slots.find(key);
            if (slot == scope.slots.end())
                return scope.file().wrappers->library->constant(key);
            if (slot->second.per_use() && !design.parameters.contains(scope.prefix + key) &&
                !overrides.contains(scope.prefix + key)) {
                // Keep the consuming property's random counter. An ordinary
                // alias goes through resolve() and captures its scalar once.
                auto& s = slot->second;
                auto& p = *s.declaration;
                if (s.resolving || depth >= 128)
                    fail(p.source, "cyclic or too deeply nested parameter " + key, "E_PARAM");
                s.resolving = true;
                Pending sample;
                try {
                    sample = spice(scope, p.expr, p.source, depth+1);
                } catch (...) {
                    s.resolving = false;
                    throw;
                }
                s.resolving = false;
                if (!design.edit.name.empty())
                    fail(p.source, "use a fixed sample edit for a per-use expression", "E_SENSITIVITY");
                b.dependencies.insert(b.dependencies.end(), sample.dependencies.begin(), sample.dependencies.end());
                return double(sample.value.wide / unit(p.expr).wide);
            }
            const auto& value = resolve(scope,key,slot->second,depth).value;
            string path = scope.prefix + key;
            b.dependencies.push_back(path);
            const auto factor = unit(slot->second.declaration->expr);
            if (auto it = design.direction.find(path); it != design.direction.end())
                active.emplace(key,it->second / factor.wide);
            return static_cast<double>(value.wide / factor.wide);
        };
        const auto factor = unit(e);
        const auto& library = *scope.file().wrappers->library;
        double raw = library.scalar(e.text,lookup);
        long double wide = raw * factor.wide;
        if (!std::isfinite(double(wide)) || (!double(wide) && raw))
            fail(e.source, "SPICE quantity outside floating-point range","E_RANGE");
        b.value = {double(wide),factor.dim,wide};
        if (!active.empty()) {
            auto refs = b.dependencies.size();
            b.derivative = spice_derivative(e,library,lookup,active) * factor.wide;
            b.dependencies.resize(refs);
        }
        return b;
    } catch (const Error& ex) {
        fail(e.source,"SPICE expression " + e.text + " " + ex.what(),ex.code);
    }

    // A component body sees its own locals and its file's outer scope.
    // Only explicit port/argument bindings cross an instance boundary.
    Pending evaluate_in(Scope& scope, const Expr& e, const SourceSpan& decl,
                        std::string_view path, int depth = 0) {
        if (e.kind == Expr::Kind::Spice) {
            // Fully qualified paths include every outer component and are case sensitive.
            // Nested parameter resolution must not inherit the referencing site's key.
            input::statistics::Binding request(input::statistics::current);
            input::statistics::Namespace instance(path);
            input::statistics::Site distribution({}, "value", 'c');
            return spice(scope,e,decl,depth);
        }
        Pending b{{{}, decl, e.source, {}, false}, {}};
        Partials partials;
        b.value = evaluate(e, [&](const Name& name) {
            auto& env = scope.lookup(name.text);
            auto found = env.slots.find(name.text);
            if (found == env.slots.end())
                fail(name.source, "unknown parameter " + name.text +
                     ". Pass caller quantities as component arguments", "E_PARAM");
            b.dependencies.push_back(env.prefix + name.text);
            return resolve(env, found->first, found->second, depth).value;
        }, design.edit.name.empty() ? nullptr : &partials);
        // Each lookup appends its qualified dependency in the same order
        // as evaluate() emits local partials, including repeated names.
        for (size_t i=0; i<partials.size(); ++i) {
            auto d = design.direction.find(b.dependencies.at(i));
            if (d != design.direction.end())
                b.derivative = b.derivative.value_or(0) + d->second * partials[i].second;
        }
        return b;
    }

    const Binding& resolve(Scope& scope, const string& key, Slot& slot, int depth = 0) {
        string path = scope.prefix + key;
        auto done = design.parameters.find(path);
        if (done != design.parameters.end()) return done->second;
        auto& p = *slot.declaration;
        if (slot.resolving) fail(p.source, "cyclic definition of " + path, "E_PARAM");
        if (depth >= 128) fail(p.source, "parameter nesting exceeds 128 at " + path, "E_PARAM");
        slot.resolving = true;
        Pending b;
        try {
            b = evaluate_in(scope, p.expr, p.source, path, depth+1);
        } catch (...) {
            slot.resolving = false;
            throw;
        }
        slot.resolving = false;
        if (slot.supplied) {
            check(slot.supplied->value, b.value.dim, slot.supplied->source, path);
            b = std::move(*slot.supplied);
        }
        return bind(path, std::move(b));
    }

    Terminal terminal(Scope& scope, const string& path, const string& pin, const Arg& a) {
        const auto& expr = a.expr;
        string net = expr.text;
        int node = -1;
        if (expr.kind == Expr::Kind::Name) {
            auto it = scope.nets.find(net);
            if (it == scope.nets.end()) {
                auto message = path + "." + pin + " unknown net " + net;
                if (net.find('.') != string::npos)
                    fail(expr.source, message + ". A probe can use a path inside an instance."
                         " To wire across the boundary, pass a local net through a named port", "E_NET");
                if (auto site = scope.names.find(net); site != scope.names.end())
                    fail(expr.source, message + ". The declaration at " + site->second.location() +
                         " is neither a net nor a port", "E_NET");
                auto hint = net_hint(scope.nets, net, &scope.names);
                fail(expr.source, message + (hint.empty() ? ". Declare a local net or use a port" : hint), "E_NET");
            }
            node = it->second;
            net = scope.prefix + net;
        } else if (expr.kind != Expr::Kind::Literal || net != "0") {
            fail(expr.source, path + "." + pin + " requires a net or ground 0", "E_NET");
        }
        design.nodes.emplace(path + "." + pin, node);
        return {pin, net, node, expr.source};
    }

    enum Range { Any, Positive, Nonnegative, Count, Kelvin };

    double property(Scope& scope, const string& path, const Arg& a,
                    Dimension dim, Range range = Any) {
        auto b = evaluate_in(scope, a.expr, a.source, path);
        check(b.value, dim, b.source, path);
        auto& resolved = bind(path, std::move(b));
        if (auto d = design.direction.find(path); d != design.direction.end())
            design.edit.fields.emplace(path,d->second);
        double v = resolved.value.value;
        if (range == Kelvin) {
            // Match the conversion of experiment temperatures before rounding.
            v = static_cast<double>(resolved.value.wide - 273.15L);
            if (v <= -273.15) fail(resolved.source, path + " must exceed absolute zero", "E_RANGE");
        }
        if (range == Positive && v <= 0)
            fail(resolved.source, path + " must be positive", "E_RANGE");
        if (range == Nonnegative && v < 0)
            fail(resolved.source, path + " cannot be negative", "E_RANGE");
        if (range == Count && (v < 1 || v != std::trunc(v) || v > std::numeric_limits<int>::max()))
            fail(resolved.source, path + " requires a positive integer count", "E_RANGE");
        return v;
    }

    Card bipolar_card(Scope& scope, const Call& call, Arguments& args) {
        auto card = std::make_shared<Bipolar>();
        for (auto [key, field] : bipolar_fields) {
            const string name(key);
            auto arg = args.take(name);
            if (!arg) continue;
            if (key == "rbm") card->rbm_given = true;
            card.get()->*field = property(scope, args.path + "." + name, *arg, bipolar_unit(key),
                                          key == "tnom" ? Kelvin : Any);
            if (key == "subs" && std::abs(card->subs) != 1)
                fail(arg->source, args.path + ".subs requires 1 (vertical) or -1 (lateral)", "E_RANGE");
        }
        bipolar_scales(*card, [&](const string& name, int order) -> std::optional<double> {
            auto arg = args.take(name);
            if (!arg) return {};
            return property(scope, args.path+"."+name, *arg, {.kelvins=-order});
        });
        args.finish();
        try {
            input::validate_bipolar(*card);
        } catch (const Error& e) {
            fail(call.source, args.path + "." + e.what(), e.code);
        }
        Model model;
        model.name = args.path;
        model.bipolar = std::move(card);
        return {call.constructor == "NPN" ? Kind::NPN : Kind::PNP, std::move(model), call.source};
    }

    void model(Scope& scope, const Call& call) {
        auto path = scope.prefix + call.name;
        if (call.array) fail(call.source, "model definitions cannot be arrays");
        Arguments args(call.source, path, call.args);
        if (call.constructor == "NPN" || call.constructor == "PNP") {
            cards.emplace(path, bipolar_card(scope, call, args));
            return;
        }
        Model m;
        m.name = path;
        m.vto = property(scope, path + ".vto", args.need("vto"), voltage_dim);
        m.kp = property(scope, path + ".kp", args.need("kp"), kp_dim, Positive);
        if (auto a = args.take("lambda"))
            m.lambda = property(scope, path + ".lambda", *a, Dimension{-1}, Nonnegative);
        if (auto a = args.take("cgs"))
            m.cgs = property(scope, path + ".cgs", *a, capacitance_dim, Nonnegative);
        if (auto a = args.take("cgd"))
            m.cgd = property(scope, path + ".cgd", *a, capacitance_dim, Nonnegative);
        args.finish();
        auto kind = call.constructor == "NMOS" ? Kind::NMOS : Kind::PMOS;
        cards.emplace(path, Card{kind, std::move(m), call.source});
    }

    void source(Scope& scope, const string& path, Device& d, Arguments& args) {
        Dimension unit = d.kind == Kind::V ? voltage_dim : current_dim;
        auto& a = args.need("value");
        auto& e = a.expr;
        if (e.kind != Expr::Kind::Call) {
            d.value = property(scope, path + ".value", a, unit);
        } else if (e.text == "sin" || e.text == "tone" || e.text == "mix") {
            const bool mix = e.text == "mix", tone = e.text == "tone";
            d.source.wave = mix ? Wave::Mix : tone ? Wave::Tone : Wave::Sin;
            auto& v = d.source.args;
            const auto prefix = path + "." + e.text;
            vector<string> keys;
            if (mix) keys = {"amplitude", "freq", "phase", "freq2", "phase2", "gain"};
            else if (tone) keys = {"offset", "amplitude", "freq", "phase"};
            else keys = {"offset", "amplitude", "freq", "delay", "damping", "phase"};
            Arguments wave(e.source, prefix, e.args, keys);
            for (const auto& key : keys) {
                bool optional = d.source.wave == Wave::Sin && v.size() >= 3;
                if (optional && wave.fields.empty()) break;
                auto input = optional ? wave.take(key) : &wave.need(key);
                const auto dim = key == "offset" || key == "amplitude" ? unit :
                                 key == "delay" ? time_dim :
                                 key.starts_with("freq") || key == "damping" ? frequency_dim : scalar_dim;
                const auto range = key.starts_with("freq") ? Positive :
                    key == "gain" || key == "delay" || key == "damping" ? Nonnegative : Any;
                v.push_back(input ? property(scope, prefix + "." + key, *input, dim, range) : 0);
            }
            wave.finish();
            if (d.source.wave == Wave::Sin && !sine::valid(v))
                fail(e.source, path + " sin requires finite amplitude and slope", "E_RANGE");
        } else if (e.text == "pulse") {
            d.source.wave = Wave::Pulse;
            auto& v = d.source.args;
            vector<string> keys{"low", "high", "delay", "rise", "fall", "width", "period"};
            Arguments pulse(e.source, path + ".pulse", e.args, keys);
            for (size_t i = 0; i < keys.size(); ++i) {
                auto& input = pulse.need(keys[i]);
                auto range = i < 2 ? Any : (i == 2 || i == 5 ? Nonnegative : Positive);
                v.push_back(property(scope, path + ".pulse." + keys[i], input,
                                     i < 2 ? unit : time_dim, range));
            }
            pulse.finish();
            double span = v[3] + v[4] + v[5];
            if (!std::isfinite(span) || span-v[6] > 4*std::numeric_limits<double>::epsilon()*span)
                fail(e.source, path + " rise + width + fall exceeds period", "E_RANGE");
        } else if (e.text == "pwl") {
            d.source.wave = Wave::PWL;
            auto& v = d.source.args;
            if (e.args.size() < 4 || e.args.size() % 2)
                fail(e.source, path + " pwl needs at least two time/value pairs");
            for (size_t i = 0; i < e.args.size(); ++i) {
                const auto& arg = e.args[i];
                if (!arg.key.empty()) fail(arg.source, "pwl expects positional pairs");
                double x = property(scope, path + ".pwl[" + std::to_string(i) + "]",
                                    arg, i % 2 ? unit : time_dim);
                if (!(i % 2) && (i == 0 ? x != 0 : x <= v[i-2]))
                    fail(arg.source, path + " pwl times must start at 0s and increase", "E_RANGE");
                v.push_back(x);
            }
        } else fail(e.source, path + " unknown waveform " + e.text);
        if (auto ac = args.take("ac"))
            d.source.ac = property(scope, path + ".ac", *ac, unit);
    }

    // Keep units on the caller side of the boundary. Neither geometry nor
    // card contents pass through a decimal formatting or parsing round trip.
    void geometry(Scope& scope, Device& d, Arguments& args, int level) {
        d.l = property(scope, d.name + ".l", args.need("l"), length_dim, Positive);
#ifdef MIRCH_OSDI
        if (cmg_level(level)) {
            if (auto width = args.take("w"))
                fail(width->source, d.name + " uses BSIM-CMG. Specify nfin and l", "E_FIELD");
            d.nfin = property(scope, d.name + ".nfin", args.need("nfin"), scalar_dim, Positive);
            return;
        }
#endif
        if (auto fins = args.take("nfin"))
            fail(fins->source, d.name + " requires w and l for a planar MOS model", "E_FIELD");
        d.w = property(scope, d.name + ".w", args.need("w"), length_dim, Positive);
        if (level != 54) return;
#ifdef MIRCH_BSIM4
        // W is the total drawn width, including all fingers. Leave unset
        // quantities absent so the selected model owns its physical defaults.
        auto optional = [&](const string& name, Dimension dim, Range range = Nonnegative) {
            if (auto arg = args.take(name))
                d.bsim_params.emplace_back(name, property(scope, d.name + "." + name,
                                                        *arg, dim, range));
        };
        optional("nf", scalar_dim, Count);
        optional("m", scalar_dim, Positive);
        for (auto key : {"ad","as"}) optional(key, area_dim);
        for (auto key : {"pd","ps","sa","sb","sd","sc"}) optional(key, length_dim);
        for (auto key : {"nrd","nrs"}) optional(key, scalar_dim);
#endif
    }

    void bind_model(Scope& scope, Device& d, Arguments& args, Occurrence& instance,
                    const Expr& ref) {
        const bool mos = instance.type == "MOS";
        auto accepts = [&](Kind kind) {
            if (mos) return kind == Kind::NMOS || kind == Kind::PMOS;
            if (instance.type == "BJT") return kind == Kind::NPN || kind == Kind::PNP;
            if (instance.type == ".osdi") return kind == Kind::OSDI;
            if (instance.type == "R") return kind == Kind::R;
            if (instance.type == "C") return kind == Kind::C;
            return kind == Kind::D;
        };
        auto dot = ref.text.find('.');
        if (ref.kind != Expr::Kind::Name && ref.kind != Expr::Kind::ModelRef)
            fail(ref.source, d.name + " requires a model reference", "E_MODEL");
        if (dot == string::npos) {
            auto& env = scope.lookup(ref.text);
            auto it = cards.find(env.prefix + ref.text);
            if (!env.names.contains(ref.text) || it == cards.end())
                fail(ref.source, d.name + " expected a declared model or library.card", "E_MODEL");
            if (!accepts(it->second.kind))
                fail(ref.source, ref.text + " at " + it->second.source.location() +
                     " is incompatible with " + instance.type, "E_MODEL");
            if (mos) geometry(scope, d, args, 1);
            instance.definition = it->second.source;
            d.kind = it->second.kind;
            d.model = it->second.model;
            instance.model = d.model.name;
        } else {
            auto local = ref.text.substr(0, dot);
            auto ns = scope.file().prefix + local;
            if (local.empty() && scope.wrapper) ns = scope.file().wrappers->name;
            auto it = libraries.find(ns);
            if (it == libraries.end())
                fail(ref.source, "unknown model namespace " + ns, "E_MODEL");
            if (scope.globals && scope.names.contains(local))
                fail(ref.source, local + " hides the model library declared at " +
                     it->second->source.location() + ". Rename the local declaration", "E_MODEL");
            auto name = ref.text.substr(dot+1);
            const bool scoped = scope.local && scope.local->contains(name);
            auto& library = scoped ? *scope.local : *it->second->library;
            if (scoped) ns += "." + scope.prefix.substr(0,scope.prefix.size()-1);
            if (ref.kind == Expr::Kind::Name && name.find_first_of(".[") != string::npos)
                fail(ref.source, "quote the foreign card name as " + model_reference(local, name), "E_MODEL");
            // A family can select a different card after a width or length
            // edit. Resolve only after binding the final physical quantities.
            auto select = [&](auto get) {
                try {
                    return get();
                } catch (const Error& e) {
                    fail(ref.source, ref.text + " from " + it->second->path + " " + e.what(), e.code);
                }
            };
            if (mos) geometry(scope, d, args, select([&] { return library.level(name); }));
            auto card = select([&] { return library.resolve(name, d.w, d.l); });
            if (!accepts(card.kind))
                fail(ref.source, ref.text + " at " + card.origin + " is incompatible with " +
                     instance.type, "E_MODEL");
            instance.definition = SourceSpan{card.path, static_cast<size_t>(card.line), 1};
            d.kind = card.kind;
            d.model = std::move(card.model);
            if (d.model.physics_model) bind_physics_card(d);
            // Preserve the selected native spelling while distinguishing
            // identical names in different process libraries on this chip.
            instance.model = model_reference(ns, d.model.name);
            d.model.name = ns + "." + d.model.name;
            d.origin += " using " + instance.model + " from " + card.origin;
        }
        if (supports_threshold_shift(d)) {
            auto path = d.name + ".delvto";
            if (auto a = args.take("delvto")) {
                bind_threshold(d, property(scope, path, *a, voltage_dim));
            } else if (overrides.contains(path) || design.edit.name == path) {
                // Bind the implicit zero only on demand. Untouched arrays
                // need no extra entry per leaf in the parameter map.
                Arg zero{"delvto", {Expr::Kind::Literal, "0V", args.site, {}}, args.site};
                bind_threshold(d, property(scope, path, zero, voltage_dim));
            }
        }
    }

    void passive(Scope& scope, Device& d, Arguments& args, Occurrence& instance, Dimension unit) {
        if (auto model = args.take("model")) bind_model(scope,d,args,instance,model->expr);
        auto read = [&](string key, Dimension dim) -> std::optional<double> {
            if (auto a = args.take(key))
                return property(scope,d.name+"."+key,*a,dim,Positive);
            return {};
        };
        auto nominal = read("value",unit);
        auto l = read("l",length_dim), w = read("w",length_dim);
        d.value = input::passive_value(d,nominal,l,w);

        auto card = d.model.basic();
        auto& p = card.passive;
        input::passive_coefficients(p,[&](string key, double& value, std::string_view = {}) {
            auto a = args.take(key);
            if (!a) return false;
            string name = d.name+"."+key;
            if (key=="tnom")
                value = a->expr.kind==Expr::Kind::Spice ? property(scope,name,*a,scalar_dim) :
                                                          property(scope,name,*a,temperature_dim,Kelvin);
            else value = property(scope,name,*a,Dimension{0,0,0,0,key=="tc2" ? -2 : -1});
            return true;
        });
        p.has_mult = args.fields.contains("m");
        p.has_scale = args.fields.contains("scale");
        p.mult = read("m",scalar_dim).value_or(1);
        p.scale = read("scale",scalar_dim).value_or(1);
        if (auto t = args.take("temp")) {
            p.fixed_temp = true;
            p.temp = t->expr.kind==Expr::Kind::Spice ?
                property(scope,d.name+".temp",*t,scalar_dim) :
                property(scope,d.name+".temp",*t,temperature_dim,Kelvin);
        }
        if (auto t = args.take("dtemp")) {
            if (p.fixed_temp) fail(t->source,"choose TEMP or DTEMP","E_MODEL");
            p.dtemp = property(scope,d.name+".dtemp",*t,temperature_dim);
        }
        if (d.model.noiseless && (p.fixed_temp || p.dtemp || p.tc1 || p.tc2 || p.tce))
            fail(args.site,"a noiseless resistance has fixed temperature","E_MODEL");

        // Bind only after the experiment supplies its temperature. Keep
        // the nominal value even if the first trajectory is at TNOM.
        p.nominal = d.value;
        d.model.set_basic(card);
        design.passives.push_back(design.circuit.devices.size());
    }

    void primitive(Scope& scope, const Call& call, const string& path, Occurrence& instance) {
        const auto& type = call.constructor;
        bool mos = type == "MOS", control = type == "E" || type == "G";
        const bool bipolar = type == "BJT" || type == "NPN" || type == "PNP";
        vector<string> order;
        if (type == "K") order = {"l1", "l2", "k"};
        else if (type == "T") order = {"p1", "n1", "p2", "n2"};
        else if (!mos && !control && !bipolar) {
            order = {"p", "n"};
            if (type != "D") order.push_back("value");
        }
        Arguments args(call.source, path, call.args, order, type);
        Device d;
        d.name = path;
        d.origin = call.source.location() + " " + path;
        auto pin = [&](const string& key) {
            auto t = terminal(scope, path, key, args.need(key));
            d.pin[instance.terminals.size()] = t.node;
            instance.terminals.push_back(std::move(t));
        };
        if (type == "K") {
            d.kind = Kind::K;
            auto winding = [&](const string& key) {
                const auto& e = args.need(key).expr;
                if (e.kind != Expr::Kind::Name || e.text.find('.') != string::npos ||
                    !scope.names.contains(e.text.substr(0, e.text.find('['))))
                    fail(e.source, path + " expects a local inductor name for " + key, "E_COUPLING");
                return scope.prefix + e.text;
            };
            couplings.push_back({design.circuit.devices.size(), {winding("l1"), winding("l2")}});
            d.value = property(scope, path + ".k", args.need("k"), scalar_dim);
        } else if (type == "T") {
            d.kind = Kind::T;
            pin("p1"); pin("n1"); pin("p2"); pin("n2");
            d.value = property(scope, path + ".z0", args.need("z0"), resistance_dim, Positive);
            d.td = property(scope, path + ".td", args.need("td"), time_dim, Positive);
        } else if (type == ".osdi") {
#ifdef MIRCH_OSDI
            bind_model(scope,d,args,instance,args.need(".model").expr);
            d.osdi_binding = std::make_shared<OsdiBinding>();
            for (size_t j=0;; ++j) {
                auto a = args.take("."+std::to_string(j));
                if (!a) break;
                auto t = terminal(scope,path,"pin"+std::to_string(j+1),*a);
                if (j < d.pin.size()) d.pin[j] = t.node;
                d.osdi_binding->pins.push_back(t.node);
                instance.terminals.push_back(std::move(t));
            }
            // The wrapper's units belong to the public formal parameters.
            // Generic model descriptors receive native scalar quantities.
            for (const auto& [name,a] : args.fields)
                d.osdi_binding->parameters.emplace_back(name,property(scope,path+"."+name,*a,scalar_dim));
            args.fields.clear();
            instance.type = "OSDI";
#else
            fail(call.source, path+" needs an OSDI-enabled build", "E_MODEL");
#endif
        } else if (mos) {
            pin("d"); pin("g"); pin("s"); pin("b");
            bind_model(scope, d, args, instance, args.need("model").expr);
        } else if (bipolar) {
            pin("c"); pin("b"); pin("e");
            if (args.fields.contains("s")) pin("s");
            d.value = 1;
            if (auto a = args.take("area"))
                d.value = property(scope, path + ".area", *a, scalar_dim, Positive);
            if (type == "BJT") {
                bind_model(scope, d, args, instance, args.need("model").expr);
            } else {
                auto card = bipolar_card(scope, call, args);
                d.kind = card.kind;
                d.model = std::move(card.model);
            }
            has_bipolar = true;
        } else {
            pin("p"); pin("n");
            if (control) {
                pin("cp"); pin("cn");
                d.kind = type == "E" ? Kind::E : Kind::G;
                d.value = property(scope, path + ".value", args.need("value"),
                                   d.kind == Kind::E ? scalar_dim : conductance_dim);
            } else if (type == "V" || type == "I") {
                d.kind = type == "V" ? Kind::V : Kind::I;
                source(scope, path, d, args);
            } else if (type == "D") {
                d.kind = Kind::D;
                if (auto a = args.take("model")) {
                    bind_model(scope, d, args, instance, a->expr);
                    vector<std::pair<string,double>> values;
                    auto read = [&](const string& key, Dimension dim, Range range) {
                        auto arg = args.take(key);
                        if (!arg) return;
                        // A SPICE wrapper can bind a locally shadowed card.
                        // Only now do we know if AREA and PJ are scale
                        // factors (level 1) or physical dimensions (level 3).
                        bool ratio = dim==scalar_dim && (key=="area" || key=="pj");
                        if (arg->expr.kind==Expr::Kind::Spice && ratio) {
                            auto adjusted = *arg;
                            adjusted.expr.args.at(0).expr.text = "1";
                            values.emplace_back(key,property(scope,path+"."+key,adjusted,dim,range));
                        } else if (arg->expr.kind==Expr::Kind::Spice && key=="temp") {
                            values.emplace_back(key,property(scope,path+"."+key,*arg,scalar_dim,Any));
                        } else values.emplace_back(key=="m" ? "mult" : key,
                            property(scope,path+"."+key,*arg,dim,range));
                    };
                    bool density = d.model.level==3;
                    read("area",density ? area_dim : scalar_dim,Positive);
                    read("pj",density ? length_dim : scalar_dim,Nonnegative);
                    for (auto k : {"w","l","wm","lm","wp","lp"}) read(k,length_dim,Positive);
                    read("m",scalar_dim,Positive);
                    read("dtemp",temperature_dim,Any);
                    read("temp",temperature_dim,Kelvin);
                    bind_diode_geometry(d,values);
                } else {
                    DiodeCard diode;
                    if (auto a = args.take("is"))
                        diode.is = property(scope, path + ".is", *a, current_dim, Positive);
                    if (auto a = args.take("ideality"))
                        diode.n = property(scope, path + ".ideality", *a, scalar_dim, Positive);
                    if (auto a = args.take("eg"))
                        diode.eg = property(scope, path + ".eg", *a, voltage_dim, Nonnegative);
                    if (auto a = args.take("xti"))
                        diode.xti = property(scope, path + ".xti", *a, scalar_dim);
                    if (auto a = args.take("tnom"))
                        diode.tnom = property(scope, path + ".tnom", *a, temperature_dim, Kelvin);
                    // Repeated anonymous cells often bind the very same
                    // card. A leaf override must split off its own copy.
                    if (last_diode && diode == last_diode->diode)
                        d.model.basic_card = last_diode;
                    else {
                        d.model.set_diode(diode);
                        last_diode = d.model.basic_card;
                    }
                    vector<std::pair<string,double>> extra;
                    auto read = [&](const string& key, Dimension dim) {
                        if (auto a = args.take(key))
                            extra.emplace_back(key,property(scope,path+"."+key,*a,dim));
                    };
                    read("cjo",capacitance_dim);
                    read("vj",voltage_dim);
                    read("m",scalar_dim);
                    read("fc",scalar_dim);
                    read("tt",time_dim);
                    read("rs",resistance_dim);
                    read("bv",voltage_dim);
                    read("ibv",current_dim);
                    read("nbv",scalar_dim);
                    read("tcv",Dimension{1,0,0,0,-1});
                    for (auto key : {"trs","ttt1"}) read(key,Dimension{0,0,0,0,-1});
                    for (auto key : {"trs2","ttt2"}) read(key,Dimension{0,0,0,0,-2});
                    if (!extra.empty()) {
                        bind_junction(d.model,extra);
                        bind_physics_card(d);
                        for (auto& [key,index] : d.physics->exposed_params)
                            if (key == "n") key = "ideality";
                    }
                }
            } else {
                d.kind = type == "R" ? Kind::R : type == "C" ? Kind::C : Kind::L;
                auto unit = d.kind == Kind::R ? resistance_dim :
                            d.kind == Kind::C ? capacitance_dim : inductance_dim;
                if (type!="L" && (args.fields.size()!=1 || !args.fields.contains("value")))
                    passive(scope,d,args,instance,unit);
                else d.value = property(scope, path + ".value", args.need("value"), unit, Positive);
            }
        }
        args.finish();
        auto& c = design.circuit;
        design.devices.emplace(path, static_cast<int>(c.devices.size()));
        c.devices.push_back(std::move(d));
    }

    // Resolve a constructor only in the file that uses it or one of that
    // file's direct imports. Aliases can share a parsed definition while
    // binding the same defaults and cards in separate lexical scopes.
    struct Type {
        const Component* definition;
        Scope* globals;
    };
    Type resolve_type(Scope& scope, const Call& call) {
        auto& name = call.constructor;
        if (intrinsic(name) || (scope.file().wrappers && name == ".osdi")) return {};
        auto* file = &scope.file();
        auto dot = name.find('.');
        if (dot != string::npos) {
            if (dot != name.rfind('.'))
                fail(call.source, "address a component through a direct import, e.g. cells.Inverter", "E_COMPONENT");
            auto alias = name.substr(0, dot);
            if (scope.globals && scope.names.contains(alias))
                fail(call.source, alias + " hides the component library. Rename the local declaration", "E_COMPONENT");
            auto found = modules.find(file->prefix + alias + ".");
            if (found == modules.end())
                fail(call.source, "unknown component namespace " + alias +
                     ". Declare components " + alias + " from \"cells.mi\" in this file", "E_COMPONENT");
            file = &found->second;
        }
        if (!file->library) {
            auto found = types.find(name);
            if (found == types.end() && name == "noise")
                fail(call.source, "For noise, bind ac(freq=...) and a mag observation, then run "
                     "mirch noise FILE.mi --input SOURCE", "E_ANALYSIS");
            if (found == types.end() && name == "ports")
                fail(call.source, "For S parameters, bind ac(freq=...) without an AC drive, then run "
                     "mirch ports FILE.mi --port in,0,50Ohm --port out,0,50Ohm", "E_ANALYSIS");
            if (found == types.end() && name == "Q")
                fail(call.source, "Use BJT(c=..., b=..., e=..., model=...) or specify polarity "
                     "with NPN(c=..., b=..., e=...) or PNP(...)", "E_COMPONENT");
            if (found == types.end()) fail(call.source, "unknown component " + name, "E_COMPONENT");
            // Main-file components never capture the selected experiment's
            // additional declarations, even when instantiated there.
            return {found->second, &top};
        }
        const string local = name.substr(dot + 1);
        const auto& names = file->library->definitions;
        auto found = names.find(local);
        if (found == names.end()) {
            string message = "unknown component " + file->prefix + local + " in " +
                             design.component_imports.at(file->prefix.substr(0, file->prefix.size()-1));
            // For a library of thousands of cells, show a case mismatch
            // or neighboring spellings. Never select a substitute.
            for (const auto& [key,_] : names) {
                auto same = [](unsigned char a, unsigned char b) { return std::tolower(a) == std::tolower(b); };
                if (std::equal(key.begin(), key.end(), local.begin(), local.end(), same))
                    fail(call.source, message + ". Names are case-sensitive. Found " + key, "E_COMPONENT");
            }
            if (!names.empty()) {
                auto first = names.lower_bound(local);
                for (int i = 0; i < 2 && first != names.begin(); ++i) --first;
                message += ". Nearby names ";
                size_t n = 0;
                for (auto it = first; it != names.end() && n < 4; ++it, ++n)
                    message += (n ? ", " : "") + it->first;
            }
            fail(call.source, message, "E_COMPONENT");
        }
        return {&found->second, file};
    }

    void arguments(Scope& parent, Scope& child, const Component& def, const Call& call,
                   const string& path, Occurrence& instance) try {
        Arguments args(call.source, path, call.args);
        for (auto& port : def.ports) {
            child.declare(port.text, port.source);
            auto t = terminal(parent, path, port.text, args.need(port.text));
            child.nets.emplace(port.text, t.node);
            instance.terminals.push_back(std::move(t));
        }
        for (auto& p : def.parameters) {
            child.declare(p.name, p.source);
            Slot slot{&p, {}};
            if (auto arg = args.take(p.name))
                slot.supplied = evaluate_in(parent, arg->expr, p.source, child.prefix + p.name);
            child.slots.emplace(p.name, std::move(slot));
        }
        args.finish();
    } catch (const Error& e) {
        if (e.code != "E_BIND" && e.code != "E_FIELD") throw;
        string hint = ". " + instance.type + " at " + def.source.location();
        for (size_t i = 0; i < def.ports.size(); ++i) {
            if (i == 12) { hint += ", ..."; break; }
            hint += (i ? ", " : ". Named pins ") + def.ports[i].text;
        }
        for (size_t i = 0; i < def.parameters.size(); ++i) {
            if (i == 8) { hint += ", ..."; break; }
            hint += (i ? ", " : ". Optional parameters ") + def.parameters[i].name;
        }
        throw Error(e.code, e.what() + hint);
    }

    void component(Scope& parent, Type type, const Call& call,
                   const string& path, Occurrence& instance) {
        instance.definition = type.definition->source;
        Scope child;
        child.prefix = path + ".";
        child.globals = type.globals;
        if (type.globals->wrappers) child.wrapper = type.definition;
        arguments(parent, child, *type.definition, call, path, instance);
        block(child, *type.definition);
    }

    void block(Scope& scope, Body body) {
        for (auto& p : body.params) {
            scope.declare(p.name, p.source);
            scope.slots.emplace(p.name, Slot{&p, {}});
        }
        for (auto& n : body.nets) {
            scope.declare(n.text, n.source);
            auto& c = design.circuit;
            scope.nets.emplace(n.text, c.nodes);
            string path = scope.prefix + n.text;
            design.nodes.emplace(path, c.nodes++);
            c.names.push_back(std::move(path));
        }
        for (auto& group : {&body.analyses, &body.queries})
            for (auto& a : *group) scope.declare(a.name, a.source);
        for (auto& call : body.instances) scope.declare(call.name, call.source);
        if (!scope.wrapper) {
            for (auto& [key, slot] : scope.slots) resolve(scope, key, slot);
        } else {
            ModelLibrary::LocalValues values;
            ModelLibrary::LocalExpressions expressions;
            if (input::statistics::current.ngspice47)
                for (const auto& [key,slot] : scope.slots)
                    scope.file().wrappers->library->check_local(key,slot.declaration->expr.text);
            for (auto& [key,slot] : scope.slots) {
                if (slot.per_use() && !overrides.contains(scope.prefix + key) &&
                    !design.parameters.contains(scope.prefix + key)) {
                    expressions.emplace(key,slot.declaration->expr.text);
                    continue;
                }
                // Like native .param, keep an unused random definition
                // dormant. The expression reader has checked its syntax.
                // An actual device or local card read must still fail.
                const Binding* bound;
                try {
                    bound = &resolve(scope,key,slot);
                } catch (const Error& e) {
                    if (e.code != "E_STOCHASTIC" || input::statistics::current.seed || slot.supplied ||
                        overrides.contains(scope.prefix + key) || design.edit.name == scope.prefix + key) throw;
                    values.emplace(key,std::nullopt);
                    continue;
                }
                const auto& value = bound->value;
                const auto factor = unit(slot.declaration->expr);
                double raw = double(value.wide / factor.wide);
                if ((key == "fingers" || key == "nf") &&
                    (raw < 1 || raw != std::trunc(raw) || raw > std::numeric_limits<int>::max()))
                    fail(slot.declaration->source,scope.prefix + key + " requires a positive integer","E_RANGE");
                if ((key == "fingers" || key == "nf") && design.direction.contains(scope.prefix + key))
                    fail(slot.declaration->source,scope.prefix + key + " is discrete","E_SENSITIVITY");
                values.emplace(key,raw);
            }
            input::statistics::Namespace instance(scope.prefix);
            scope.local = scope.file().wrappers->library->local(scope.wrapper->name,values,expressions);
            if (scope.local && !design.edit.name.empty())
                for (const auto& [key,_] : values)
                    if (design.direction.contains(scope.prefix + key) && scope.local->depends_on(key))
                        fail(scope.wrapper->source,scope.prefix + key + " changes a local model card",
                             "E_SENSITIVITY");
        }
        for (auto& call : body.instances)
            if (model_declaration(call.constructor, call.args)) model(scope, call);
        for (auto& call : body.instances) {
            if (model_declaration(call.constructor, call.args)) continue;
            auto type = resolve_type(scope, call);
            for (int i = 0; i < call.count; ++i) {
                string path = scope.prefix + call.name;
                if (call.array) path += "[" + std::to_string(i) + "]";
                auto& instance = design.occurrences[path];
                instance.type = type.definition ? type.globals->prefix + type.definition->name : call.constructor;
                instance.source = call.source;
                instance.array_count = call.array ? call.count : 0;
                try {
                    if (type.definition) component(scope, type, call, path, instance);
                    else primitive(scope, call, path, instance);
                } catch (const Error& e) {
                    // A missing pin already identifies the call site and
                    // instance. Preserve the enclosing chain for cell errors.
                    const auto at = call.source.location();
                    if (std::string_view(e.what()).starts_with(at + " " + path + " ")) throw;
                    throw Error(e.code, at + " in " + path + " " + e.what());
                }
            }
        }
    }

    // Validate the dependency graph and reject a huge physical expansion
    // before allocating any occurrence. Array elements have separate state.
    // Reusing a subtree must also account for the deepest chain below it.
    // Otherwise declaring shallow copies first can bypass the nesting limit.
    struct Expansion {
        size_t occurrences = 0;
        size_t levels = 0;
    };
    std::map<const Block*, Expansion> counts;
    std::set<const Block*> active;
    Expansion count(const Block& block, Scope& scope) {
        if (auto it = counts.find(&block); it != counts.end()) return it->second;
        active.insert(&block);
        constexpr size_t limit = 1'000'000;
        Expansion total;
        for (auto& c : block.instances) {
            if (c.count < 1 || (!c.array && c.count != 1))
                fail(c.source, "invalid array length for " + c.name, "E_RANGE");
            auto type = resolve_type(scope, c);
            Expansion child;
            if (type.definition) {
                if (active.contains(type.definition))
                    fail(c.source, "recursive component " + c.constructor, "E_COMPONENT");
                constexpr size_t max_levels = 64;
                if (active.size() <= max_levels) child = count(*type.definition, *type.globals);
                if (active.size() + child.levels > max_levels)
                    fail(c.source, "component nesting exceeds 64 levels at " + c.name, "E_COMPONENT");
                total.levels = std::max(total.levels, 1 + child.levels);
            }
            size_t width = 1 + child.occurrences;
            if (width > (limit-total.occurrences) / size_t(c.count))
                fail(c.source, "expanded circuit exceeds one million occurrences", "E_RANGE");
            total.occurrences += width * c.count;
        }
        active.erase(&block);
        counts.emplace(&block, total);
        return total;
    }

    Design run(const Program& p) {
        for (auto& imported : p.imports.components) {
            declare_import(imported.name, imported.source);
            const string prefix = imported.name + ".";
            modules[prefix].prefix = prefix;
            if (!imported.library)
                fail(imported.source, "missing component library " + imported.name, "E_COMPONENT");
            modules[prefix].library = imported.library.get();
            design.component_imports.emplace(imported.name, imported.path);
        }
        for (auto& imported : p.imports.models) {
            declare_import(imported.name, imported.source);
            if (!imported.library)
                fail(imported.source, "missing model library " + imported.name, "E_MODEL");
            libraries.emplace(imported.name, &imported);
            if (imported.cells) {
                auto& file = modules[imported.name + "."];
                file.prefix = imported.name + ".";
                file.library = imported.cells.get();
                file.wrappers = &imported;
                design.component_imports.emplace(imported.name, imported.path);
            }
            Design::Import item{imported.path, imported.section, {}};
            bool root = true;
            imported.library->visit_sources([&](const string& path, const string&) {
                if (!root) item.includes.push_back(path);
                root = false;
            });
            design.model_imports.emplace(imported.name, std::move(item));
        }
        for (auto& def : p.components) {
            if (intrinsic(def.name) || !types.emplace(def.name, &def).second)
                fail(def.source, "duplicate or reserved component " + def.name, "E_DUPLICATE");
            if (!def.analyses.empty() || !def.queries.empty())
                fail(def.source, "move analyses and probes to the experiment");
        }
        count(p.top, top);
        for (auto& imported : p.imports.components)
            block(module(imported.name + "."), imported.library->globals);
        if (p.experiment.empty()) {
            block(top, p.top);
        } else {
            Body shared(p.top), experiment(p.top);
            auto split = [](auto& shared, auto& extra, size_t n) {
                if (n > shared.size()) throw Error("E_BIND", "invalid shared declaration count");
                extra = shared.subspan(n);
                shared = shared.first(n);
            };
            split(shared.params, experiment.params, p.shared_params);
            split(shared.instances, experiment.instances, p.shared_instances);
            split(shared.nets, experiment.nets, p.shared_nets);
            shared.analyses = {};
            shared.queries = {};
            block(top, shared);
            Scope selected = top;
            block(selected, experiment);
        }
        if (!design.edit.name.empty() && !design.parameters.contains(design.edit.name))
            throw Error("E_SENSITIVITY","Unknown checked binding " + design.edit.name +
                        override_hint(design,design.edit.name));
        if (!overrides.empty()) {
            auto& [name, edit] = *overrides.begin();
            fail(edit.second, "unknown quantity override " + name + override_hint(design, name),
                 "E_OVERRIDE");
        }
        auto& c = design.circuit;
        if (c.devices.empty()) throw Error("E_DECK", "no physical devices");
        // Resolve forward references after expansion, with the case-sensitive
        // name of each particular winding, including any array indices.
        for (const auto& [index, names] : couplings) {
            auto& d = c.devices[index];
            for (size_t j = 0; j < names.size(); ++j) {
                auto it = design.devices.find(names[j]);
                if (it == design.devices.end() || c.devices[it->second].kind != Kind::L)
                    throw Error("E_COUPLING", d.origin + " expected a linear inductor named " + names[j]);
                d.windings[j] = it->second;
            }
        }
        if (!couplings.empty()) validate_couplings(c);
        if (has_bipolar) design.bipolar = input::bipolar_terminals(c);
        for (auto& d : c.devices) {
            if (d.kind == Kind::V || d.kind == Kind::L || d.kind == Kind::E || junction_diode(d)) {
                d.branch = c.size();
                c.names.push_back("i(" + d.name + ")");
            }
        }
        if (std::any_of(c.devices.begin(), c.devices.end(), [](const Device& d) { return bool(d.physics); }))
            prepare_physics(c);
        return std::move(design);
    }
};

} // namespace

Quantity Design::lookup(const Name& name) const {
    auto it = parameters.find(name.text);
    if (it != parameters.end()) return it->second.value;
    // Experiment thresholds may refer to a shift before any host edit.
    // Resolve an omitted default without materializing every MOS binding.
    if (name.text.ends_with(".delvto")) {
        auto device = devices.find(name.text.substr(0, name.text.rfind('.')));
        if (device != devices.end()) {
            const auto& d = circuit.devices.at(device->second);
            if (supports_threshold_shift(d)) return {d.delvto, voltage_dim};
        }
    }
    fail(name.source, "unknown quantity " + name.text, "E_PARAM");
}

Design elaborate(const Program& program, const Overrides& set, const string& wrt) {
    return Elaboration(set,wrt).run(program);
}

} // namespace mirch::mi
