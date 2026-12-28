#include "hierarchy.hpp"
#include "affine_source.hpp"
#include "parameter_arithmetic.hpp"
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

View identifier(Cursor& in) {
    auto name = in.name();
    if (name.find('.') != View::npos)
        error("'.' is reserved for hierarchy in " + string(name));
    return name;
}

// Both X and .subckt start with positional words, then optional params:
// and name=value pairs. Look ahead one token so whitespace around '=' works.
vector<View> words(Cursor& in) {
    vector<View> out;
    while (!in.empty()) {
        auto before = in;
        auto word = identifier(in);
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
    vector<Line> body, models;
    std::unordered_set<string> names;
    size_t leaves = 0;
    bool active = false;

    void declare(Line line, Cursor& in, bool formal) {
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
    const GlobalParameters& global;
    Scope* caller = nullptr;

    string node(View name) const {
        if (!def || name == "0") return string(name);
        auto port = def->ports.find(lower(name));
        if (port != def->ports.end()) return nets[port->second];
        return string(path) + string(name);
    }

    double eval(View expr, int depth = 0) {
        if (arithmetic_token(expr, [&](const string& name) {
                for (auto p = this; p; p = p->caller)
                    if (p->params.contains(name)) return true;
                return global.declared(name);
            }))
            return arithmetic(expr, [&](View token) { return eval(token, depth); });
        if (expr.starts_with('{') && expr.ends_with('}')) {
            auto it = params.find(lower(expr.substr(1, expr.size() - 2)));
            if (it != params.end()) return resolve(it->first, it->second, depth);
            if (caller) return caller->eval(expr, depth);
        }
        return global.read(expr);
    }

    double resolve(const string& name, Parameter& p, int depth) {
        if (p.state == Parameter::Done) return p.value;
        if (p.state == Parameter::Active) fail("cyclic definition of " + name, "E_PARAM");
        if (depth >= 128) fail("parameter nesting exceeds 128", "E_PARAM");
        p.state = Parameter::Active;
        try {
            p.value = eval(p.expr, depth + 1);
        } catch (const Error& e) {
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
    void values(string& out, View tail) {
        constexpr View delimiters = " \r\t(),=";
        while (true) {
            auto start = tail.find('{');
            if (start == View::npos) {
                out += tail;
                return;
            }
            auto close = tail.find('}', start + 1);
            if (close == View::npos ||
                (start && delimiters.find(tail[start-1]) == View::npos) ||
                (close+1 < tail.size() && delimiters.find(tail[close+1]) == View::npos))
                error("expected a complete {name} token near " + string(tail));
            out += tail.substr(0, start);
            // The shortest round-trippable decimal retains all binary64 bits.
            char buf[64];
            auto [end, ec] = std::to_chars(buf, buf + sizeof buf, eval(tail.substr(start, close-start+1)));
            if (ec != std::errc()) error("cannot format parameter value");
            out.append(buf, end);
            tail.remove_prefix(close + 1);
        }
    }
};

struct Expansion {
    std::deque<string>& generated;
    vector<Line>& models;
    BehaviorMap& sources;
    Map<Definition*> defs;
    std::deque<Definition> storage;
    vector<Line> result;
    std::unordered_set<string> roots;

    // Pass one gathers declarations without instantiating library cells.
    // Each definition belongs to its declaring scope. The deque keeps
    // these objects alive at stable addresses for forward references.
    void index(const vector<Line>& raw) {
        Definition* current = nullptr;
        for (auto& line : raw) line.parse([&](Cursor& in) {
            auto token = lower(in.name());
            if (token == ".subckt") {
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
                current->declare(line, in, true);
            } else if (token == ".ends") {
                if (!current) error("unmatched .ends");
                if (!in.empty() && lower(in.name()) != current->name)
                    error("expected .ends " + current->name);
                if (current->body.empty()) error("empty .subckt " + current->name);
                current = current->enclosing;
            } else if (token == ".model" && current) {
                identifier(in); // keep '.' reserved for generated instance paths
                current->models.push_back(line);
                in.text = {};
            } else if (token == ".param" && current) {
                current->declare(line, in, false);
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
        if (def.leaves) return def.leaves;
        def.active = true;
        for (auto& line : def.body) line.parse([&](Cursor& in) {
            auto name = identifier(in);
            if (name[0] == 'x' || name[0] == 'X') {
                auto args = words(in);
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
                if (affine_source(Cursor{line.text})) {
                    lower_affine(Cursor{line.text}, line.scope,
                        [&](Cursor& pins) { return parent.node(identifier(pins)); },
                        [&](View token) {
                            string text;
                            parent.values(text, token);
                            return text;
                        },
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
                        [&](View pin) {
                            if (pin.find('.') != View::npos) error("'.' is reserved for hierarchy in " + string(pin));
                            return parent.node(pin);
                        },
                        [&](View token) { return parent.eval(token); }));
                    result.push_back(line);
                    return;
                }
                string text(name);
                int pins = View("megts").find(tag) == View::npos ? 2 : 4;
                // Y has a variable list of device references. Resolve
                // those relative to the instance after expanding parameters.
                if (tag == 'y') pins = 0;
                if (tag == 'j') pins = 3;
                if (tag == 'q') {
                    // Q c b e [substrate] model [area=...]. The model
                    // token can include a bin suffix and remains unscoped.
                    Cursor look = in;
                    for (int i = 0; i < 4; ++i) look.name();
                    pins = 3;
                    if (!look.empty()) {
                        look.name();
                        if (!look.eat('=')) pins = 4;
                    }
                }
                for (int i = 0; i < pins; ++i) {
                    auto pin = tag == 'k' ? in.name() : identifier(in);
                    // K names local or descendant winding devices. An identically named
                    // port must never redirect a magnetic reference.
                    if (depth) text += " " + (tag == 'k' ? string(pin) : parent.node(pin));
                }
                if (depth) {
                    // Keep voltage-source and model names out of parameter substitution.
                    if (tag == 'w') text += " " + string(in.name());
                    if (tag == 'd' || tag == 'm' || tag == 'q' || tag == 'j' || tag == 'f' ||
                        tag == 'h' || tag == 's' || tag == 'w')
                        text += " " + string(in.name());
                    parent.values(text, in.text);
                    line.text = generated.emplace_back(std::move(text));
                }
                in.text = {};
                result.push_back(line);
                return;
            }
            if (depth >= 64) error("X nesting exceeds 64 levels");
            auto args = words(in);
            auto& def = target(args, parent.def);
            if (!depth && result.size() + leaves(def, 1) > limit) too_large();
            View path = generated.emplace_back(string(parent.path) + string(name) + ".");
            // Nested definitions may read the active enclosing parameter
            // environment. Global definitions retain their global fallback.
            Scope child{path, &def, {}, def.params, parent.overrides, parent.global,
                        def.enclosing ? &parent : nullptr};
            child.nets.reserve(args.size());
            for (auto node : args) child.nets.push_back(parent.node(node));

            // Call arguments use the caller's environment. Defaults and
            // .param aliases start in the callee's environment.
            Fields assignments(in);
            for (auto& [key, expr] : assignments.items) {
                auto p = child.params.find(key);
                if (p == child.params.end() || !p->second.formal)
                    fail(string(path) + " unknown argument " + key, "E_PARAM");
                p->second.value = parent.eval(expr);
                child.finish(key, p->second);
            }
            for (auto& [key, p] : child.params) child.resolve(key, p, 0);
            // Each invocation has its own parameter environment. Keep model
            // declarations out of electrical device and replica indices.
            for (auto card : def.models) {
                if (models.size() >= limit) too_large();
                card.scope = child.path;
                card.parse([&](Cursor& cursor) {
                    string text;
                    child.values(text, cursor.text);
                    card.text = generated.emplace_back(std::move(text));
                    cursor.text = {};
                });
                models.push_back(card);
            }
            for (auto& body : def.body) emit(body, child, depth + 1);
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
            auto request = measurement(in);
            for (auto body : {request.first, request.target}) {
                Cursor probe{body};
                if (probe.empty()) continue;
                auto type = lower(probe.word());
                if (type != "v" && type != "i") continue;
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
            total = count(root.eval(in.word()), "replica count");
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

vector<Line> expand(const vector<Line>& raw, std::deque<string>& generated,
                    Map<double>& overrides, const GlobalParameters& parameters,
                    vector<Group>& groups, const vector<Line>& queries, Map<ReplicaAlias>& aliases,
                    vector<Line>& models, BehaviorMap& sources) {
    Expansion expansion{generated, models, sources, {}, {}, {}, {}};
    expansion.index(raw);
    Scope root{{}, nullptr, {}, {}, overrides, parameters};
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
    groups = std::move(banks.output);
    if (expansion.result.empty()) error("no devices outside .subckt definitions");
    return std::move(expansion.result);
}

} // namespace mirch::input
