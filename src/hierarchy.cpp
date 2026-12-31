#include "hierarchy.hpp"
#include "stitch.hpp"
#include "affine_source.hpp"
#include "conditional.hpp"
#include "parameter_arithmetic.hpp"
#include "passive_input.hpp"
#include "native_measure.hpp"

#include <algorithm>
#include <functional>
#include <bit>
#include <cstdint>
#include <map>
#include <unordered_set>

namespace mirch::input {
namespace {

[[noreturn]] void error(const string& message) {
    fail(message, "E_SUBCKT");
}

View checked_name(View name, bool allow_local = false) {
    auto leaf = name;
    if (allow_local && leaf.starts_with("./")) {
        leaf.remove_prefix(2);
        if (leaf.empty() || leaf=="0")
            error("expected a private node after './', got " + string(name));
    }
    if (leaf.find('.') != View::npos)
        error("'.' is reserved for hierarchy in " + string(name));
    return name;
}

View identifier(Cursor& in) { return checked_name(in.name()); }

// Both X and .subckt start with positional words, then optional params:
// and name=value pairs. Look ahead one token so whitespace around '=' works.
vector<View> words(Cursor& in, bool local_pins = false) {
    vector<View> out;
    while (!in.empty()) {
        auto before = in;
        auto word = checked_name(in.name(),local_pins);
        if (in.eat('=')) {
            in = before;
            break;
        }
        if (lower(word) == "params:") {
            if (in.empty()) error("expected assignments after params:");
            break;
        }
        out.push_back(word);
    }
    if (local_pins && !out.empty()) checked_name(out.back()); // X target
    return out;
}

struct Parameter {
    Line line;
    View expr;
    bool formal;
    enum { Fresh, Active, Done } state = Fresh;
    double value = 0;
};

struct Definition {
    Definition* enclosing = nullptr;
    Map<Definition*> children;
    Line header;
    string name;
    Map<size_t> ports;
    Map<Parameter> params;
    Functions functions;
    vector<Line> body, models;
    std::unordered_set<string> names;
    size_t leaves = 0;
    bool active = false, conditional = false;

    static void declare(Map<Parameter>& params, Line line, Cursor& in, bool formal) {
        Fields fields(in);
        if (!formal && fields.items.empty()) error("expected .param NAME=VALUE");
        for (auto& [key, expr] : fields.items) {
            if (key.find('.') != string::npos) error("'.' in parameter name " + key);
            if (!params.emplace(key, Parameter{line, expr, formal}).second)
                fail("duplicate parameter " + key, "E_DUPLICATE");
        }
    }
};

struct Scope {
    View path;
    Definition* def;
    vector<string> nets;
    Map<Parameter> params;
    Map<double>& overrides;
    const GlobalScope& global;
    Scope* caller = nullptr;
    bool legacy = false;
    FunctionScope functions = def
        ? FunctionScope{def->functions, [this](View token, int depth) { return eval(token, depth); },
                        caller ? &caller->functions : &global.functions}
        : global.functions;

    std::span<const Line> active_models{};
    bool model_named(const string& name) const {
        for (const auto& line : active_models) {
            Cursor card{line.text};
            card.word();
            if (lower(card.name())==name) return true;
        }
        return caller ? caller->model_named(name) : global.model_named(name);
    }

    string node(View name) const {
        if (!def || name == "0") return string(name);
        // A generator cannot know which .global names the caller will
        // declare. Resolve ./node in this instance even in their presence.
        if (name.starts_with("./")) {
            name.remove_prefix(2);
            if (def->ports.contains(lower(name)))
                error("./" + string(name) + " is a formal port, not a private node");
            return string(path) + string(name);
        }
        auto key = lower(name);
        auto port = def->ports.find(key);
        if (port != def->ports.end()) return nets[port->second];
        if (global.nodes.contains(key)) return string(name);
        return string(path) + string(name);
    }

    bool declared(const string& name) const {
        for (auto p = this; p; p = p->caller)
            if (p->params.contains(name)) return true;
        return global.declared(name);
    }

    double eval(View expr, int depth = 0) {
        if (arithmetic_token(expr, [&](const string& name) { return declared(name); }))
            return expression(expr.substr(1, expr.size() - 2), functions, legacy, depth);
        if (statistics::current.ngspice47 && def) {
            // Direct distribution parameters expand where they are used.
            // In particular, geometry can come from this wrapper's formals.
            auto key = expr.starts_with('{') && expr.ends_with('}') ?
                       expr.substr(1,expr.size()-2) : expr;
            if (is_identifier(key)) {
                auto draw = global.distribution(lower(key));
                if (!draw.empty()) {
                    if (depth >= 128) fail("cyclic or too deeply nested draw " + string(key),"E_PARAM");
                    return expression(draw,functions,legacy,depth+1);
                }
            }
        }
        if (expr.starts_with('{') && expr.ends_with('}')) {
            auto it = params.find(lower(expr.substr(1, expr.size() - 2)));
            if (it != params.end()) return resolve(it->first, it->second, depth);
            if (caller) return caller->eval(expr, depth);
        }
        // Historical SPICE: quoted ('1e-9 + 2*x'), bare (temp1=parn1)
        // and unquoted arithmetic values, resolved against local formals
        // before the caller and the global binder.
        if (expr.starts_with('\'')) {
            if (expr.size() < 2 || !expr.ends_with('\''))
                fail("unterminated quoted parameter expression '" + string(expr) + "'", "E_PARAM");
            return expression(expr.substr(1, expr.size() - 2), functions, legacy, depth);
        }
        if (expr.starts_with('{') && !expr.ends_with('}'))
            error("expected a complete {name} token '" + string(expr) + "'"); // E_SUBCKT, as before
        if (expr.starts_with('{')) return global.read(expr); // unresolved {name}
        if (is_identifier(expr)) {
            auto it = params.find(lower(expr));
            if (it != params.end()) return resolve(it->first, it->second, depth);
            if (caller) return caller->eval(expr, depth);
        } else if (!is_numeric_shaped(expr)) {
            return expression(expr, functions, legacy, depth);
        }
        return global.read(expr);
    }

    void select(vector<Line>& devices, vector<Line>& models) {
        Branches branches;
        std::unordered_set<string> names;
        models = def->models;
        for (auto line : def->body) {
            line.scope = path;
            if (!branches.active() && line.text.front() != '.') continue;
            line.parse([&](Cursor& in) {
                auto key = lower(in.name());
                if (Branches::directive(key)) {
                    branches.advance(line, key, in, 0, [&](View expr) { return eval(expr); });
                    return;
                }
                if (branches.active()) {
                    if (key == ".param") return Definition::declare(params, line, in, false);
                    if (key == ".model") models.push_back(line);
                    else {
                        if (!names.insert(key).second)
                            fail("duplicate instance " + key, "E_DUPLICATE");
                        devices.push_back(line);
                    }
                }
                in.text = {};
            });
        }
        branches.finish();
    }

    static string format_number(double number) {
        char buf[64];
        auto [end, ec] = std::to_chars(buf, buf + sizeof buf, number);
        if (ec != std::errc()) error("cannot format parameter value");
        return string(buf, end);
    }

    // Evaluate one whole value token in this scope chain, exactly
    // once. Scope::eval already resolves through the lexical chain
    // (local, then caller, then global) for unbound names; a binding
    // failure is propagated, never retried at global scope.
    string resolve_value(View token) { return format_number(eval(token, 0)); }

    void rewrite_fields(Cursor& in, string& out) {
        while (!in.empty()) {
            string key = lower(in.name());
            in.require('=');
            out += " " + key + "=" + resolve_value(in.field_value());
            if (in.eat(',') && in.empty()) fail("trailing comma");
        }
    }

    void rewrite_source(Cursor& in, string& out) {
        // Probe the keyword without consuming it, mirroring the flat
        // reader: plain and dc values are then read with field_value,
        // so function and quoted values work in both contexts.
        string type = in.source_keyword();
        if (type == "pulse" || type == "pwl" || type == "sin" || type == "tone" || type == "mix") {
            in.word();
            in.require('(');
            out += " " + type + "(";
            do {
                out += format_number(eval(in.argument()));
                if (in.eat(')')) break;
                in.eat(',');
                out += ",";
            } while (true);
            out += ")";
            if (!in.empty()) {
                if (lower(in.word()) != "ac") error("only AC may follow a source value");
                out += " ac " + resolve_value(in.field_value());
            }
        } else if (type == "ac") {
            in.word();
            out += " ac " + resolve_value(in.field_value());
        } else {
            if (type == "dc") in.word();
            out += " " + in.dc_value([&](View v) { return resolve_value(v); });
            if (!in.empty()) {
                if (lower(in.word()) != "ac") error("only AC may follow a source value");
                out += " ac " + resolve_value(in.field_value());
            }
        }
    }

    // Rewrite the remainder of a device line after its structural
    // tokens (name, pins, model / branch reference) were consumed.
    // Only value positions are evaluated; structural tokens are
    // preserved verbatim by the caller.
    void rewrite_remainder(char tag, Cursor& in, string& out) {
        in.in_cell = true;
        switch (tag) {
        case 'r': case 'c': case 'l': {
            Cursor probe = in;
            auto first = probe.field_value();
            bool model = tag!='l' && is_identifier(first) && !declared(lower(first)) && !probe.eat('=');
            auto tokens = passive_tokens(in,tag,model);
            if (!tokens.model.empty()) out += " " + string(tokens.model);
            if (!tokens.value.empty()) out += " " + resolve_value(tokens.value);
            if (!in.empty()) rewrite_fields(in, out);
            break;
        }
        case 'v': case 'i': rewrite_source(in, out); break;
        case 'q': case 'j':
            if (positional_area(in)) {
                out += " area=" + resolve_value(in.field_value());
                break;
            }
            [[fallthrough]];
        case 'n': case 't': case 'm': rewrite_fields(in, out); break;
        case 'd':
            if (positional_area(in)) out += " area=" + resolve_value(in.field_value());
            if (!in.empty()) rewrite_fields(in,out);
            break;
        case 'f': case 'h': case 'e': case 'g': case 'k':
            if (!in.empty()) out += " " + resolve_value(in.field_value());
            break;
        case 'y':
            while (!in.empty()) {
                Cursor look = in;
                look.word();
                if (look.eat('=')) { rewrite_fields(in, out); break; }
                out += " " + string(in.word());
            }
            break;
        default:
            if (!in.empty()) { out += " " + string(in.text); in.text = {}; }
            break;
        }
    }

    // Rewrite a .model card structurally: name and type are preserved
    // verbatim; only field values are evaluated in this scope. The
    // same field_value reader the binder uses reads each value, so
    // spaces inside quoted or braced expressions are safe.
    string rewrite_model_line(Cursor& in) {
        string out = string(in.word()); // .model
        auto name = in.name();
        statistics::Site distribution(path, name, 'm');
        out += " " + string(name); // name, verbatim
        out += " " + string(in.word()); // type, verbatim
        bool parens = in.eat('(');
        if (parens) out += "(";
        while (!in.empty() && !(parens && in.text.front() == ')')) {
            string key = lower(in.name());
            in.require('=');
            // The BSIM version is a string, not a value: preserve it.
            out += " " + key + "=" +
                   ((key == "version" || key == "module") ? string(in.field_value()) : resolve_value(in.field_value()));
            if (in.eat(',') && (in.empty() || (parens && in.text.front() == ')')))
                fail("trailing comma");
        }
        if (parens) { in.require(')'); out += ")"; }
        in.finish();
        return out;
    }

    double resolve(const string& name, Parameter& p, int depth, bool defer_stochastic = false) {
        if (p.state == Parameter::Done) return p.value;
        if (p.state == Parameter::Active) fail("cyclic definition of " + name, "E_PARAM");
        if (depth >= 128) fail("parameter nesting exceeds 128", "E_PARAM");
        p.state = Parameter::Active;
        try {
            const bool draw = statistics::per_use(p.expr) &&
                              (overrides.empty() || !overrides.contains(lower(path) + name));
            statistics::Site distribution(path, name, 'p', draw);
            p.value = eval(p.expr, depth + 1);
            if (draw) {
                p.state = Parameter::Fresh;
                return p.value;
            }
        } catch (const Error& e) {
            p.state = Parameter::Fresh;
            if (defer_stochastic && e.code == "E_STOCHASTIC") return 0;
            throw Error(e.code, p.line.origin() + " parameter " + name + " " + e.what());
        }
        finish(name, p);
        return p.value;
    }

    void finish(const string& name, Parameter& p) {
        if (!overrides.empty()) {
            auto match = overrides.extract(lower(path) + name);
            if (match) p.value = match.mapped();
        }
        p.state = Parameter::Done;
    }

    // Replace only whole value tokens. Concatenating a suffix or another
    // reference must not turn invalid syntax into a plausible number.
    // Historical SPICE also writes a bare parameter as a field value
    // (w=w, TOXE=toxn); substitute it when this scope can resolve it
    // and leave anything else for the binder to accept or reject.

};

struct Expansion {
    std::deque<string>& generated;
    vector<Line>& models;
    BehaviorMap& sources;
    Map<Definition*> defs;
    std::deque<Definition> storage;
    vector<Line> result;
    std::unordered_set<string> roots;
    Stitch* stitch=nullptr;

    // Pass one gathers declarations without instantiating library cells.
    // Each definition belongs to its declaring scope. The deque keeps
    // these objects alive at stable addresses for forward references.
    void index(std::span<const Line> raw, bool library = false) {
        Definition* current = nullptr;
        int guarded = 0;
        for (auto& line : raw) line.parse([&](Cursor& in) {
            // File loading has balanced the guards and excluded definitions
            // inside local choices. Defer even duplicate checks in these
            // regions until the call arguments determine which cards exist.
            auto token = guarded && in.text.front() != '.' ? string{} : lower(in.name());
            if (guarded || token == ".if") {
                if (!current) error("unexpected top-level conditional during expansion");
                if (token == ".if") ++guarded;
                if (token == ".endif") --guarded;
                current->conditional = true;
                current->body.push_back(line);
                in.text = {};
            } else if (token == ".subckt") {
                string key = lower(identifier(in));
                auto& declarations = current ? current->children : defs;
                auto& next = storage.emplace_back();
                if (!declarations.emplace(key, &next).second)
                    fail("duplicate .subckt " + key, "E_DUPLICATE");
                next.enclosing = current;
                current = &next;
                current->header = line;
                current->name = key;
                for (auto pin : words(in)) {
                    if (pin == "0") error("ground 0 is implicit, use a named port");
                    auto& ports = current->ports;
                    if (!ports.emplace(lower(pin), ports.size()).second)
                        error("duplicate port " + string(pin));
                }
                Definition::declare(current->params, line, in, true);
            } else if (token == ".ends") {
                if (!current) error("unmatched .ends");
                if (!in.empty() && lower(in.name()) != current->name)
                    error("expected .ends " + current->name);
                // A physical library can contain layout-only filler or tap
                // cells. Defer electrical validation until a call in simulation
                // decks. Checked library indexing remains strict.
                if (library && current->body.empty() && current->models.empty() &&
                    current->params.empty() && current->children.empty())
                    error("empty .subckt " + current->name);
                current = current->enclosing;
            } else if (token == ".model" && current) {
                // Model names may contain dots (e.g. a numbered bin card);
                // only the token is consumed here. Binding qualifies it
                // with the instance path when the definition is emitted.
                in.name();
                current->models.push_back(line);
                in.text = {};
            } else if (token == ".func" && current) {
                declare_function(current->functions, line, in);
            } else if (token == ".param" && current) {
                Definition::declare(current->params, line, in, false);
            } else {
                if (token[0] == '.') error("unexpected " + token);
                if (current) {
                    if (!current->names.insert(token).second)
                        fail("duplicate instance " + token, "E_DUPLICATE");
                    current->body.push_back(line);
                } else if (token[0] == 'x' && !roots.insert(token).second) {
                    fail("duplicate instance " + token, "E_DUPLICATE");
                }
                in.text = {};
            }
        });
        if (current) error(current->header.origin() + " missing .ends for " + current->name);
    }

    Definition& target(vector<View>& args, Definition* owner) {
        if (args.empty()) error("expected Xname nodes... subckt");
        auto name = lower(args.back());
        args.pop_back();
        // Resolve from the declaring scope, never from unrelated callers.
        // Use precisely the same lookup for size preflight and expansion.
        for (;;) {
            auto& declarations = owner ? owner->children : defs;
            auto it = declarations.find(name);
            if (it != declarations.end()) {
                auto& def = *it->second;
                if (def.body.empty())
                    error("empty .subckt " + name + " at " + def.header.origin() +
                          " has no electrical devices");
                if (args.size() != def.ports.size())
                    error(name + " expects " + std::to_string(def.ports.size()) +
                          " ports, received " + std::to_string(args.size()));
                return def;
            }
            if (!owner) error("undefined .subckt " + name);
            owner = owner->enclosing;
        }
    }

    // Reject exponential expansion before touching the allocator. Count
    // physical leaves once per definition. A .parallel body occurs once.
    static constexpr size_t limit = 4'000'000;

    size_t leaves(Definition& def, int depth) {
        if (def.active) error("recursive .subckt " + def.name);
        if (depth > 64) error("X nesting exceeds 64 levels");
        // A conditional subtree depends on this invocation's arguments.
        // Bound repetitions here, then preflight each selected X call.
        // Looking through every arm could reject an inactive recursion.
        if (def.conditional) return 1;
        if (def.leaves) return def.leaves;
        def.active = true;
        for (auto& line : def.body) line.parse([&](Cursor& in) {
            auto name = identifier(in);
            if (name[0] == 'x' || name[0] == 'X') {
                auto args = words(in,true);
                def.leaves += leaves(target(args, &def), depth+1);
            } else ++def.leaves;
            if (def.leaves > limit) too_large();
            in.text = {};
        });
        def.active = false;
        return def.leaves;
    }

    [[noreturn]] static void too_large() {
        error("hierarchy exceeds 4000000 devices. Use .parallel for synchronized replicas");
    }

    void emit(Line line, Scope& parent, int depth) {
        line.scope = parent.path;
        line.parse([&](Cursor& in) {
            auto name = identifier(in);
            char tag = lower(name)[0];
            if (tag != 'x') {
                auto terminal=[&](View pin) {
                    auto node=parent.node(checked_name(pin,depth>0));
                    return stitch ? stitch->terminal(std::move(node),parent.path) : std::move(node);
                };
                if (result.size() >= limit) too_large();
                statistics::Site distribution(parent.path, name, 'd');
                if (affine_source(Cursor{line.text})) {
                    lower_affine(Cursor{line.text}, line.scope,
                        [&](Cursor& pins) { return terminal(pins.name()); },
                        [&](View token) { return parent.format_number(parent.eval(token, 0)); },
                        [&](string text) {
                            if (result.size() >= limit) too_large();
                            line.text = generated.emplace_back(std::move(text));
                            result.push_back(line);
                        });
                    in.text = {};
                    return;
                }
                if (behavioral(tag, in)) {
                    sources.scoped.emplace(result.size(),sources.read(tag,in,
                        terminal,
                        [&](View token) { return parent.eval(token); },parent.declared("pi")));
                    result.push_back(line);
                    return;
                }
                string text(name);
                int pins = View("megts").find(tag) == View::npos ? 2 : 4;
                // Y has a variable list of device references. Resolve
                // those relative to the instance after expanding parameters.
                if (tag == 'y') pins = 0;
                if (tag == 'j') pins = 3;
                if (tag == 'n') pins = descriptor_pins(in);
                if (tag == 'q') {
                    Cursor look = in;
                    for (int i = 0; i < 4; ++i) look.name();
                    pins = bipolar_substrate(look,[&](const string& key) {
                        return parent.model_named(key);
                    }) ? 4 : 3;
                }
                for (int i = 0; i < pins; ++i) {
                    auto pin = in.name();
                    // K names local or descendant winding devices. An identically named
                    // port must never redirect a magnetic reference.
                    if (depth) text += " " + (tag == 'k' ? string(pin) : terminal(pin));
                    else if (tag!='k') {
                        if (stitch) terminal(pin);
                        else checked_name(pin);
                    }
                }
                if (depth) {
                    // Keep voltage-source and model names out of parameter substitution.
                    if (tag == 'w') text += " " + string(in.name());
                    if (tag == 'n' || tag == 'd' || tag == 'm' || tag == 'q' || tag == 'j' || tag == 'f' ||
                        tag == 'h' || tag == 's' || tag == 'w')
                        text += " " + string(in.name());
                    parent.rewrite_remainder(tag, in, text);
                    if (!in.empty())
                        error("unexpected '" + string(in.text) + "'");
                    line.text = generated.emplace_back(std::move(text));
                }
                in.text = {}; // remainder belongs to the generated line
                result.push_back(line);
                return;
            }
            if (depth >= 64) error("X nesting exceeds 64 levels");
            auto args = words(in,depth>0);
            auto& def = target(args, parent.def);
            if (result.size() + leaves(def, depth + 1) > limit) too_large();
            def.active = true;
            View path = generated.emplace_back(string(parent.path) + string(name) + ".");
            // Nested definitions may read the active enclosing parameter
            // environment. Global definitions retain their global fallback.
            Scope child{path, &def, {}, def.params, parent.overrides, parent.global,
                        def.enclosing ? &parent : nullptr, parent.legacy};
            child.nets.reserve(args.size());
            for (auto node : args) child.nets.push_back(parent.node(node));
            if (stitch) stitch->connect(path,def.name,def.ports,child.nets);

            // ngspice 47 redirects even an explicitly connected port to the
            // global of the same name. A different actual can silently put
            // the cell on the wrong supply. Compare resolved parent nets.
            if (parent.legacy && !parent.global.nodes.empty())
                for (const auto& [port, index] : def.ports)
                    if (parent.global.nodes.contains(port) && lower(child.nets[index]) != port)
                        error(string(name) + " connects global port " + port + " to " +
                              child.nets[index] + ". Rename the formal port and its uses for "
                              "a local connection, or pass the global net explicitly");

            // Call arguments use the caller's environment. Defaults and
            // .param aliases start in the callee's environment.
            Fields assignments(in);
            for (auto& [key, expr] : assignments.items) {
                auto p = child.params.find(key);
                if (p == child.params.end() || !p->second.formal)
                    fail(string(path) + " unknown argument " + key, "E_PARAM");
                statistics::Site distribution(path, key);
                p->second.value = parent.eval(expr);
                child.finish(key, p->second);
            }
            vector<Line> selected, cards;
            if (def.conditional) child.select(selected, cards);
            if (statistics::current.ngspice47) for (const auto& [key,_] : child.params)
                if (!parent.global.distribution(key).empty())
                    fail("local parameter " + key + " shadows a per-use distribution. Rename one declaration.",
                         "E_STOCHASTIC");
            validate_functions(child.functions, child.legacy,
                               [&](const string& key) { return child.declared(key); });
            {
                statistics::Binding defer(std::nullopt);
                for (auto& [key, p] : child.params) child.resolve(key, p, 0, true);
            }
            // Each invocation has its own parameter environment. Keep model
            // declarations out of electrical device and replica indices.
            child.active_models = def.conditional ? cards : def.models;
            for (auto card : child.active_models) {
                if (models.size() >= limit) too_large();
                card.scope = child.path;
                card.parse([&](Cursor& cursor) {
                    card.text = generated.emplace_back(child.rewrite_model_line(cursor));
                    cursor.text = {};
                });
                models.push_back(card);
            }
            for (auto& body : def.conditional ? selected : def.body) emit(body, child, depth + 1);
            def.active = false;
        });
    }
};

// A sparse indexed edit splits a synchronized bank into one representative
// and one group per distinct edit. Probe-only indices remain aliases.
// Never infer independence from a subset of pins or from matching voltages.
struct Requests {
    vector<string> edits, probes;
};

Map<Requests> requests(const Map<double>& overrides, const vector<Line>& queries) {
    Map<Requests> result;
    auto collect = [&](View name, bool edit) {
        auto bracket = name.find('[');
        if (bracket == View::npos || bracket > name.find('.')) return;
        auto& r = result[lower(name.substr(0, bracket))];
        (edit ? r.edits : r.probes).push_back(lower(name));
    };
    for (auto& [name, _] : overrides) collect(name, true);
    for (auto& q : queries) {
        if (q.text.find('[') == View::npos) continue;
        q.parse([&](Cursor& in) {
            vector<View> bodies;
            if (lower(Cursor(in).word()) == ".four") bodies = fourier(in).probes;
            else {
                auto request = measurement(in);
                bodies = {request.first,request.target};
            }
            for (auto body : bodies) {
                Cursor probe{body};
                if (probe.empty()) continue;
                auto type = lower(probe.word());
                if (phasor(type) != Metric::Value) type.resize(1);
                if (type != "v" && type != "i" && type != "p") continue;
                probe.require('(');
                collect(probe.name(), false);
                if (type == "v" && probe.eat(',')) collect(probe.name(), false);
            }
        });
    }
    return result;
}

[[noreturn]] void bank_error(const string& msg) {
    fail(msg, "E_PARALLEL");
}

struct Banks {
    Expansion& expansion;
    Scope& root;
    Map<ReplicaAlias>& aliases;
    Map<Requests> selected;
    vector<Group> output;

    void split(const Group& group, Line call, const string& key, const Requests& selection) {
        int total = 0;
        View rails;
        std::unordered_set<string> allowed{"0"};
        group.header.parse([&](Cursor& in) {
            in.word();
            total = count(root.eval(in.field_value()), "replica count");
            rails = in.text;
            while (!in.empty()) allowed.insert(lower(in.name()));
        });
        auto display = Cursor{call.text}.name();
        call.parse([&](Cursor& in) {
            in.name();
            auto actual = words(in);
            if (actual.empty()) bank_error("expected subcircuit name");
            actual.pop_back();
            for (auto pin : actual)
                if (!allowed.contains(lower(pin)))
                    bank_error("indexed copies can only share listed rails and 0. Move " +
                               string(pin) + " inside " + string(display));
            in.text = {};
        });
        auto index = [&](const string& name) {
            size_t end = name.find('.');
            if (end == string::npos || name[end-1] != ']' || end <= key.size()+2)
                bank_error("expected a zero-based index in " + name);
            auto begin = name.data() + key.size()+1, last = name.data() + end-1;
            int i;
            auto [p, ec] = std::from_chars(begin, last, i);
            if (ec != std::errc() || p != last || i < 0 || i >= total ||
                *begin == '-' || (*begin == '0' && last-begin > 1))
                bank_error(name + " needs an index in [0," + std::to_string(total) + ")");
            if (expansion.roots.contains(name.substr(0, end)))
                bank_error(name + " conflicts with an explicit X instance");
            return i;
        };
        // Equality of complete, sorted edit lists is sufficient because the
        // .parallel contract synchronizes copies with identical parameters.
        // Compare the actual bits, including the sign of zero. No hash alone
        // can authorize sharing a trajectory.
        using Edits = vector<std::pair<string, std::uint64_t>>;
        std::map<int, Edits> edited;
        for (auto& name : selection.edits) {
            edited[index(name)].emplace_back(name.substr(name.find('.')),
                                             std::bit_cast<std::uint64_t>(root.overrides.at(name)));
        }
        std::map<Edits, int> first;
        std::map<int, int> representatives, multiplicity;
        auto indexed = [](const string& bank, int i) {
            return bank + "[" + std::to_string(i) + "]";
        };
        for (auto& [i, edits] : edited) {
            std::sort(edits.begin(), edits.end());
            auto [it, fresh] = first.try_emplace(std::move(edits), i);
            representatives[i] = it->second;
            ++multiplicity[it->second];
            if (!fresh) {
                // Each suffix still goes through validation on its first copy.
                string prefix = indexed(key, i);
                for (auto& edit : it->first) root.overrides.erase(prefix + edit.first);
            }
        }
        const int remaining = total - static_cast<int>(edited.size());
        for (const auto& name : selection.probes) {
            auto rep = representatives.find(index(name));
            auto suffix = name.substr(name.find('.'));
            if (rep == representatives.end()) aliases[name] = {key + suffix, remaining};
            else aliases[name] = {indexed(key,rep->second) + suffix, multiplicity.at(rep->second)};
        }
        auto emit = [&](Line line, int copies) {
            Line header = group.header;
            header.text = expansion.generated.emplace_back(
                ".parallel " + std::to_string(copies) + string(rails));
            size_t begin = expansion.result.size();
            expansion.emit(line, root, 0);
            output.push_back({header, begin, expansion.result.size()});
        };

        // Copy whole-bank overrides before emit consumes scoped parameters.
        // The more specific spelling wins when targeting the same field.
        vector<std::pair<string, double>> common;
        if (!edited.empty()) {
            string prefix = key + ".";
            for (auto& item : root.overrides)
                if (item.first.starts_with(prefix)) common.push_back(item);
            if (!remaining)
                for (auto& item : common) root.overrides.erase(item.first);
        }
        if (remaining) emit(call, remaining);
        View suffix = call.text.substr(display.data() - call.text.data() + display.size());
        for (auto [i, copies] : multiplicity) {
            string id = indexed(string(display), i);
            for (auto& [name, value] : common)
                root.overrides.try_emplace(lower(id) + name.substr(key.size()), value);
            Line one = call;
            one.text = expansion.generated.emplace_back(id + string(suffix));
            emit(one, copies);
        }
    }

    void place(const vector<Line>& raw, const Group& group) {
        for (size_t i = group.begin; i < group.end && !selected.empty(); ++i) {
            auto key = lower(Cursor{raw[i].text}.name());
            if (key[0] != 'x') continue;
            auto match = selected.find(key);
            if (match == selected.end()) continue;
            if (group.end != group.begin + 1)
                bank_error(group.header.origin() + " wrap the entire bank in one X call before indexing " + key);
            try {
                split(group, raw[i], key, match->second);
            } catch (const Error& e) {
                throw Error(e.code, group.header.origin() + " " + key + " " + e.what());
            }
            return;
        }
        size_t begin = expansion.result.size();
        for (size_t i = group.begin; i < group.end; ++i)
            expansion.emit(raw[i], root, 0);
        output.push_back({group.header, begin, expansion.result.size()});
    }
};

} // namespace

void check_library_scalar(View value, const FunctionScope& globals) {
    if ((value.starts_with('{') && value.ends_with('}')) ||
        (value.starts_with('\'') && value.ends_with('\'')))
        value = value.substr(1,value.size()-2);
    syntax_check(value,false,globals);
}

void check_library_card(Cursor& in, const FunctionScope& globals) {
    in.name();
    in.name();
    Fields args(in,in.eat('('));
    for (const auto& [key,token] : args.items)
        if (key != "version" && key != "module") check_library_scalar(token,globals);
}

void index_library(std::span<const Line> definitions, const FunctionScope& globals) {
    if (definitions.empty()) return;
    std::deque<string> generated;
    vector<Line> models;
    BehaviorMap sources;
    Expansion index{generated,models,sources,{},{},{},{}};
    index.index(definitions,true);
    // This is a declaration pass. No dummy instances, parameter values,
    // model engines or topology are needed to validate an unused cell.
    auto expression = [&](View value) { check_library_scalar(value, globals); };
    auto fields = [&](Cursor& in) {
        Fields args(in);
        for (const auto& [_,token] : args.items) expression(token);
    };
    for (const auto& def : index.storage) {
        for (const auto& [name,p] : def.params) {
            try {
                expression(p.expr);
            } catch (const Error& e) {
                throw Error(e.code,p.line.origin() + " parameter " + name + " " + e.what() + p.line.file->parent);
            }
        }
        std::unordered_set<string> cards;
        for (const auto& line : def.models) line.parse([&](Cursor& in) {
            in.word();
            auto header = in;
            auto name = lower(header.name());
            if (!cards.insert(name).second) fail("duplicate model " + name,"E_DUPLICATE");
            check_library_card(in,globals);
        });
        for (const auto& line : def.body) line.parse([&](Cursor& in) {
            auto name = lower(identifier(in));
            if (in.empty()) error("missing instance arguments for " + name);
            char tag = name.front();
            if (affine_source(Cursor{line.text})) {
                lower_affine(Cursor{line.text}, {},
                    [](Cursor& pins) { return string(checked_name(pins.name(),true)); },
                    [&](View token) { expression(token); return string{}; },
                    [](string) {}, true);
                in.text = {};
                return;
            }
            if (behavioral(tag,in)) return check_behavior(tag,in);
            switch (tag) {
            case 'x':
                if (words(in,true).empty()) error("missing subcircuit name for " + name);
                fields(in);
                break;
            case 'm': case 'd': case 'q': {
                int pins = name.front() == 'm' ? 4 : name.front() == 'q' ? 3 : 2;
                for (int i = 0; i < pins; ++i) in.name();
                in.name(); // model or fourth terminal
                if (tag=='d' && positional_area(in)) expression(in.field_value());
                if (tag=='q') {
                    // No model binding in an unused definition. A final
                    // numeric token can itself be a structural name.
                    if (bipolar_substrate(in,[](const string&) { return true; })) in.name();
                    if (positional_area(in)) { expression(in.field_value()); break; }
                }
                fields(in);
                break;
            }
            case 'r': case 'c': case 'l': {
                in.name();
                in.name();
                if (in.empty()) error("missing value for " + name);
                auto tokens = passive_tokens(in,tag);
                if (!tokens.value.empty()) expression(tokens.value);
                if (!tokens.model.empty() && is_numeric_shaped(tokens.model))
                    error("unexpected second value for " + name);
                fields(in);
                break;
            }
            case 'v': case 'i': {
                in.name();
                in.name();
                auto wave = in.source_keyword();
                if (wave == "pulse" || wave == "pwl" || wave == "sin" || wave == "tone" || wave == "mix") {
                    in.name();
                    in.require('(');
                    size_t count = 0;
                    do {
                        ++count;
                        expression(in.argument());
                        if (in.eat(')')) break;
                        in.eat(',');
                    } while (true);
                    if ((wave == "sin" && (count < 3 || count > 6)) ||
                        (wave == "pulse" && (count < 2 || count > 7)) ||
                        (wave == "pwl" && (count < 4 || count % 2)) ||
                        (wave == "tone" && count != 4) || (wave == "mix" && count != 6))
                        error("wrong argument count for " + wave + " in " + name);
                } else if (wave != "ac") {
                    if (wave == "dc") in.name();
                    in.dc_value(expression);
                }
                if (!in.empty()) {
                    if (lower(in.name()) != "ac") error("expected AC after " + name);
                    expression(in.field_value());
                }
                break;
            }
            case 'y': case 't': {
                if (tag == 'y') {
                    if (words(in).empty()) error("missing thermal case arguments for " + name);
                } else {
                    for (int i = 0; i < 4; ++i) in.name();
                }
                Fields args(in);
                expression(args.take(tag == 'y' ? "rth" : "z0",true));
                auto other = args.take(tag == 'y' ? "cth" : "td",tag == 't');
                if (!other.empty()) expression(other);
                args.finish();
                break;
            }
            case 'n': {
                int pins = descriptor_pins(in);
                for (int i = 0; i <= pins; ++i) in.name();
                fields(in);
                break;
            }
            case 'k': case 'e': case 'g': case 'f': case 'h': case 'j':
            case 's': case 'w': {
                int count = tag == 'k' ? 2 : tag == 's' ? 5 :
                            tag == 'f' || tag == 'h' ? 3 : 4;
                for (int i = 0; i < count; ++i) in.name();
                if (tag == 's' || tag == 'w') {
                    if (in.empty()) break;
                    auto state = lower(in.name());
                    if (state != "on" && state != "off") error("invalid initial state for " + name);
                } else if (tag=='j' && !positional_area(in)) {
                    Fields args(in);
                    auto area = args.take("area");
                    if (!area.empty()) expression(area);
                    args.finish();
                } else {
                    expression(in.field_value());
                }
                break;
            }
            default: error("unsupported device " + name);
            }
        });
    }
}

vector<Line> expand(const vector<Line>& raw, std::deque<string>& generated,
                    Map<double>& overrides, const GlobalScope& parameters,
                    vector<Group>& groups, const vector<Line>& queries, Map<ReplicaAlias>& aliases,
                    vector<Line>& models, BehaviorMap& sources, bool legacy, const vector<Line>& stitches) {
    Expansion expansion{generated, models, sources, {}, {}, {}, {}};
    expansion.index(raw);
    Stitch plan(stitches,expansion.roots,parameters.nodes);
    if (!stitches.empty()) expansion.stitch=&plan;
    Scope root{{}, nullptr, {}, {}, overrides, parameters, nullptr, legacy};
    Banks banks{expansion, root, aliases, {}, {}};
    if (!groups.empty()) banks.selected = requests(overrides, queries);
    int nesting = 0;
    size_t group = 0;
    for (size_t i = 0; i < raw.size(); ++i) {
        if (group < groups.size() && i == groups[group].begin) {
            banks.place(raw, groups[group]);
            i = groups[group++].end - 1;
            continue;
        }
        auto token = lower(Cursor{raw[i].text}.name());
        if (token == ".subckt") ++nesting;
        else if (token == ".ends") --nesting;
        else if (!nesting) expansion.emit(raw[i], root, 0);
    }
    if (expansion.stitch) {
        for (auto line:plan.instances(generated)) expansion.emit(line,root,0);
        plan.finish();
    }
    groups = std::move(banks.output);
    if (expansion.result.empty()) error("no devices outside .subckt definitions");
    return std::move(expansion.result);
}

} // namespace mirch::input
