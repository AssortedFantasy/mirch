#include "error.hpp"
#include "mi_ast.hpp"
#include "model_library.hpp"
#include "mi_spice.hpp"
#include "deck_source.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string_view>
#include <tuple>

namespace mirch::mi {
namespace {
using View = std::string_view;
using Kind = Expr::Kind;

bool letter(char c) { return c == '_' || ('a' <= c && c <= 'z') || ('A' <= c && c <= 'Z'); }
bool digit(char c) { return '0' <= c && c <= '9'; }

struct Token {
    enum Type { Word, Number, Quoted, Symbol, End } type;
    View text;
    size_t line, column;
};

[[noreturn]] void syntax(const SourceSpan& at, const string& message) {
    throw Error("E_SYNTAX", at.location() + " " + message);
}

// Quoted paths and units may contain UTF-8. Keep each scalar intact in
// diagnostics too, even where the grammar only permits ASCII identifiers.
size_t utf8_width(View text) {
    unsigned char first = text.front();
    if (first < 0x80) return 1;
    if (first < 0xc2 || first > 0xf4) return 0;
    size_t n = first < 0xe0 ? 2 : first < 0xf0 ? 3 : 4;
    if (text.size() < n) return 0;
    for (size_t i = 1; i < n; ++i)
        if ((text[i] & 0xc0) != 0x80) return 0;
    // Exclude overlong encodings, surrogates and values above U+10FFFF.
    unsigned char second = text[1];
    if ((first == 0xe0 && second < 0xa0) || (first == 0xed && second >= 0xa0) ||
        (first == 0xf0 && second < 0x90) || (first == 0xf4 && second >= 0x90)) return 0;
    return n;
}

vector<Token> tokenize(const string& path, View text, size_t line) {
    vector<Token> tokens;
    size_t bol = 0;
    int depth = 0;
    auto width = [&](size_t i) {
        size_t n = utf8_width(text.substr(i));
        if (!n) syntax({path,line,i-bol+1}, "invalid UTF-8 sequence");
        return n;
    };
    for (size_t i = 0; i < text.size();) {
        size_t start = i;
        auto emit = [&](Token::Type kind) {
            tokens.push_back({kind, text.substr(start, i-start), line, start-bol+1});
        };
        const char c = text[i++];
        if (c == ' ' || c == '\t' || c == '\r') continue;
        if (c == '\n') {
            if (!depth) emit(Token::Symbol);
            ++line;
            bol = i;
        } else if (c == '#' || (c == '/' && i < text.size() && text[i] == '/')) {
            while (i < text.size() && text[i] != '\n') ++i;
        } else if (c == '"') {
            // Literal paths and foreign model keys only. Preserve whitespace,
            // comment characters and backslashes verbatim.
            while (i < text.size() && text[i] != '"') {
                if (static_cast<unsigned char>(text[i]) < 32)
                    syntax({path,line,start-bol+1}, "expected a single-line quoted name");
                i += width(i);
            }
            if (i == text.size()) syntax({path,line,start-bol+1}, "missing closing quote");
            ++i;
            emit(Token::Quoted);
        } else if (letter(c)) {
            while (i < text.size() && (letter(text[i]) || digit(text[i]))) ++i;
            emit(Token::Word);
        } else if (digit(c) || (c == '.' && i < text.size() && digit(text[i]))) {
            while (i < text.size() && digit(text[i])) ++i;
            if (c != '.' && i < text.size() && text[i] == '.') {
                ++i;
                while (i < text.size() && digit(text[i])) ++i;
            }
            if (i < text.size() && (text[i] == 'e' || text[i] == 'E')) {
                ++i;
                if (i < text.size() && (text[i] == '-' || text[i] == '+')) ++i;
                while (i < text.size() && digit(text[i])) ++i;
            }
            if (i < text.size() && text[i] == '[') {
                while (i < text.size() && text[i] != ']' && text[i] != '\n') i += width(i);
                if (i == text.size() || text[i] != ']')
                    syntax({path,line,start-bol+1}, "expected ']' after compound unit");
                ++i;
            } else {
                while (i < text.size() && (letter(text[i]) || static_cast<unsigned char>(text[i]) >= 128))
                    i += width(i);
            }
            emit(Token::Number);
        } else {
            if (c == '(') ++depth;
            if (c == ')' && depth > 0) --depth;
            if (static_cast<unsigned char>(c) < 32 || c == 127)
                syntax({path,line,start-bol+1}, "unexpected control character");
            if (View("(){}[]=;,.+-*/^").find(c) == View::npos)
                syntax({path,line,start-bol+1}, "unexpected character '" + string(text.substr(start,width(start))) + "'");
            emit(Token::Symbol);
        }
    }
    tokens.push_back({Token::End, {}, line, text.size()-bol+1});
    return tokens;
}

const std::set<string> analyses = {"tran", "op", "ac", "hb"};
const std::set<string> observations = {
    "at","min","max","integral","crossings","nth","real","imag","mag","phase",
    "elapsed","delivered","settled"
};

int precedence(View op) {
    if (op == "+" || op == "-") return 1;
    if (op == "*" || op == "/") return 2;
    if (op == "^") return 4;
    return 0;
}

struct Reader {
    enum class Context { Main, Library, Component, Experiment };
    string path;
    vector<Token> tokens;
    size_t pos = 0;
    Program program;
    std::map<string, Experiment> experiments;

    Reader(const string& file, View text, size_t line = 1)
        : path(file), tokens(tokenize(file, text, line)) {}

    Token peek() const { return tokens[pos]; }
    SourceSpan here() const { return {path, peek().line, peek().column}; }

    [[noreturn]] void error(const string& message) const {
        string found = peek().type == Token::End ? "end of file" :
                       peek().text == "\n" ? "end of line" : "'" + string(peek().text) + "'";
        syntax(here(), message + ", found " + found);
    }
    bool take(View token) {
        if (peek().text != token) return false;
        ++pos;
        return true;
    }
    void expect(View token) {
        if (!take(token)) error("expected '" + string(token) + "'");
    }
    Name name() {
        if (peek().type != Token::Word) error("expected an identifier");
        Name result{string(peek().text),here()};
        ++pos;
        return result;
    }
    int index() {
        auto token = peek();
        int value;
        if (token.type != Token::Number) error("expected an integer index");
        const auto end = token.text.data() + token.text.size();
        auto [ptr, ec] = std::from_chars(token.text.data(), end, value);
        if (ec != std::errc() || ptr != end || (token.text.size() > 1 && token.text.front() == '0'))
            error("expected a nonnegative integer without leading zeros");
        ++pos;
        expect("]");
        return value;
    }
    string quoted() {
        auto t = peek();
        if (t.type != Token::Quoted) error("expected a quoted name");
        if (t.text.size() == 2) error("empty quoted name");
        ++pos;
        return string(t.text.substr(1, t.text.size()-2));
    }
    void qualified_name(Expr& e) {
        e.text = name().text;
        // Punctuation inside a foreign card name is opaque to the circuit
        // path grammar. Only a single namespace may precede that key.
        if (peek().text == "[" && tokens[pos+1].type == Token::Quoted) {
            ++pos;
            auto at = here();
            string key = quoted();
            if (key.find_first_of(" =(),{}'") != string::npos)
                syntax(at, "expected one native model name");
            e.kind = Kind::ModelRef;
            e.text += "." + key;
            expect("]");
            return;
        }
        for (;;) {
            if (take("[")) e.text += "[" + std::to_string(index()) + "]";
            else if (take(".")) e.text += "." + name().text;
            else return;
        }
    }
    vector<Arg> arguments(int depth, int& height) {
        vector<Arg> out;
        if (take(")")) return out;
        std::set<string> keys;
        for (;;) {
            auto at = here();
            int child = 0;
            auto arg = expression(depth+1, 1, &child);
            string key;
            if (take("=")) {
                if (arg.kind != Kind::Name) syntax(at, "argument name required before '='");
                key = std::move(arg.text);
                if (!keys.insert(key).second)
                    throw Error("E_DUPLICATE", at.location() + " repeated argument " + key);
                auto begin = pos;
                arg = expression(depth+1, 1, &child);
                // In an unquoted bin name the final ".7" is lexically a
                // decimal. Report the intended key before the comma check.
                if (key == "model" && peek().type == Token::Number && peek().text.starts_with('.') &&
                    pos > begin+2 && tokens[begin].type == Token::Word && tokens[begin+1].text == ".") {
                    string bin;
                    for (size_t i = begin+2; i <= pos; ++i) bin += tokens[i].text;
                    syntax(here(), "quote the foreign card name as " +
                                   string(tokens[begin].text) + "[\"" + bin + "\"]");
                }
            } else if (!keys.empty()) syntax(at, "place positional arguments before named ones");
            height = std::max(height, child + 1);
            out.push_back({std::move(key),std::move(arg),std::move(at)});
            if (take(")")) return out;
            expect(",");
            if (take(")")) return out;
        }
    }
    Expr expression(int depth = 0, int minimum = 1, int* result_height = nullptr) {
        if (depth > 96) error("expression nesting exceeds 96 levels");
        int height = 1;
        Expr left;
        left.source = here();
        if (peek().type == Token::Number) {
            left.kind = Kind::Literal;
            left.text = peek().text;
            ++pos;
        } else if (peek().type == Token::Word) {
            qualified_name(left);
            if (left.kind == Kind::Name && take("(")) {
                left.kind = Kind::Call;
                left.args = arguments(depth, height);
            }
        } else if (take("(")) {
            left = expression(depth+1, 1, &height);
            expect(")");
        } else if (peek().text == "+" || peek().text == "-") {
            left.kind = Kind::Unary;
            left.text = peek().text;
            ++pos;
            auto at = here();
            left.args.push_back({{},expression(depth+1, 3, &height),at});
            ++height;
        } else error("expected a quantity, signal or name");

        // Parentheses can concatenate many left-associative chains without
        // increasing parser recursion. Bound the completed tree as well.
        for (;;) {
            if (height > 512) error("split long expressions into parameter bindings");
            auto at = here();
            if (take(".")) {
                Expr member{Kind::Member,name().text,at,{}};
                member.args.push_back({{},std::move(left),at});
                left = std::move(member);
                ++height;
                continue;
            }
            int p = precedence(peek().text);
            if (p < minimum) {
                if (result_height) *result_height = height;
                return left;
            }
            Expr op{Kind::Binary,string(peek().text),at,{}};
            ++pos;
            op.args.push_back({{},std::move(left),at});
            int right = 0;
            op.args.push_back({{},expression(depth+1, p + (op.text != "^"), &right),at});
            height = 1 + std::max(height, right);
            left = std::move(op);
        }
    }

    Param declaration() {
        auto id = name();
        expect("=");
        return {id.text,expression(),id.source};
    }

    void component() {
        auto id = name();
        if (analyses.contains(id.text) || observations.contains(id.text))
            syntax(id.source, "'" + id.text + "' is reserved for experiments");
        auto& cell = program.components.emplace_back();
        cell.name = id.text;
        cell.source = id.source;
        expect("(");
        if (peek().text != ";" && peek().text != ")") {
            do cell.ports.push_back(name()); while (take(","));
        }
        if (take(";")) {
            do cell.parameters.push_back(declaration()); while (take(","));
        }
        expect(")");
        expect("{");
        block(cell, Context::Component);
    }

    [[noreturn]] void misplaced(const SourceSpan& at) const {
        throw Error("E_LIBRARY", at.location() +
                    " component libraries can declare only components, parameters, cards and imports."
                    " Move the circuit and experiments to the caller");
    }

    void statement(Block& body, Context context) {
        if (context == Context::Library && peek().text == "net") misplaced(here());
        if (take("net")) {
            do body.nets.push_back(name()); while (take(","));
            return;
        }
        if (take("param")) {
            body.params.push_back(declaration());
            return;
        }
        auto id = name();
        bool array = take("[");
        int count = array ? index() : 1;
        if (!count) syntax(id.source, "array size must be positive");
        expect("=");
        auto value = expression();
        const bool call = value.kind == Kind::Call;
        if (context == Context::Library && (!call || !model_declaration(value.text, value.args)))
            misplaced(id.source);
        const bool analysis = call && analyses.contains(value.text);
        // Qualified constructors take named arguments. The existing DC
        // probes trajectory.v(...) and trajectory.i(...) take positional
        // arguments, even if a library exports a cell named v or i.
        const bool probe = (value.text.ends_with(".v") || value.text.ends_with(".i") || value.text.ends_with(".p")) &&
                           !value.args.empty() && value.args.front().key.empty();
        // Keep existing same-named components legal. Their first argument
        // cannot be an observation of a trajectory.
        const bool reduction = (value.text == "avg" || value.text == "rms" ||
                                value.text == "pp" || value.text == "deriv" ||
                                value.text == "db" || value.text == "unwrapped") &&
            !value.args.empty() && value.args.front().key.empty() &&
            value.args.front().expr.kind == Kind::Call &&
            (value.args.front().expr.text.ends_with(".v") || value.args.front().expr.text.ends_with(".i") ||
             value.args.front().expr.text.ends_with(".p"));
        if (call && !analysis && !observations.contains(value.text) && !probe && !reduction) {
            body.instances.push_back({id.text,count,value.text,std::move(value.args),id.source,array});
        } else {
            if (array) syntax(id.source, "only circuit instances can be arrays");
            if (context == Context::Component)
                syntax(id.source, "use a component instance or 'param' in a component body");
            auto& entries = analysis ? body.analyses : body.queries;
            entries.push_back({id.text,std::move(value),id.source});
        }
    }

    void library_import(bool components) {
        auto alias = name();
        expect("from");
        auto at = here();
        std::filesystem::path file = quoted();
        if (file.is_relative()) {
            if (path == "-")
                throw Error("E_INCLUDE", at.location() + " use an absolute library path on stdin for '" +
                            file.string() + "'. For relative paths, save the deck and pass its filename.");
            file = std::filesystem::path(path).parent_path() / file;
        }
        // Preserve lexical paths for symlink replacement and nested includes.
        string resolved = file.string();
        if (components && peek().text != "section" && peek().text != "units" &&
            peek().text != "scale" && !take("spice")) {
            for (const auto& previous : program.imports.components)
                if (alias.text == previous.name)
                    throw Error("E_DUPLICATE", alias.source.location() + " repeated component namespace " +
                                alias.text + ", first declared at " + previous.source.location());
            program.imports.components.push_back({alias.text, resolved, alias.source, {}});
            return;
        }
        string section;
        if (take("section")) {
            section = peek().type == Token::Quoted ? quoted() : name().text;
            if (section.empty()) syntax(at, "expected a nonempty model library section");
            for (char& c : section) if ('A' <= c && c <= 'Z') c += 'a' - 'A';
        }
        for (auto& previous : program.imports.models) {
            if (alias.text == previous.name || (resolved == previous.path && section == previous.section))
                throw Error("E_DUPLICATE", alias.source.location() + " repeated model " +
                            (alias.text == previous.name ? "namespace " + alias.text : "path " + resolved) +
                            ", first declared at " + previous.source.location());
        }
        auto& item = program.imports.models.emplace_back(
            ModelImport{alias.text, resolved, alias.source, {}, section, section, components, !components && take("strict")});
        if (!components) return;
        auto unit = [&] {
            auto token = peek();
            if (token.type != Token::Number) error("expected a unit such as 1um or 1");
            auto q = parse_quantity(token.text);
            if (!(q.value > 0)) error("expected a positive scale");
            ++pos;
            return string(token.text);
        };
        if (take("units")) {
            expect("(");
            do {
                auto key = name();
                expect("=");
                if (!item.units.emplace(input::lower(key.text), unit()).second)
                    throw Error("E_DUPLICATE", key.source.location() + " repeated unit " + key.text);
            } while (take(","));
            expect(")");
        }
        if (take("scale")) {
            item.scale = unit();
            require(parse_quantity(item.scale), length_dim, "SPICE geometry scale");
        }
    }

    void block(Block& body, Context context) {
        const bool top = context == Context::Main || context == Context::Library;
        for (;;) {
            while (take("\n") || take(";")) {}
            if (top && peek().type == Token::End) return;
            if (!top && take("}")) return;
            if (peek().type == Token::End) error("expected '}'");
            if ((peek().text == "models" || peek().text == "components") && tokens[pos+1].type == Token::Word) {
                if (!top) error("declare libraries at file scope");
                bool components = peek().text == "components";
                ++pos;
                library_import(components);
            } else if (top && take("component")) {
                component();
            } else if (top && take("experiment")) {
                if (context == Context::Library) misplaced(here());
                auto id = name();
                auto [it, fresh] = experiments.try_emplace(id.text);
                if (!fresh) throw Error("E_DUPLICATE", id.source.location() + " repeated experiment " + id.text);
                it->second.source = id.source;
                expect("{");
                block(it->second, Context::Experiment);
            } else {
                statement(body,context);
            }
            if (peek().type != Token::End && peek().text != "\n" && peek().text != ";" && peek().text != "}")
                error("expected a line break between statements");
        }
    }

    void declarations(Context context) {
        auto& top = program.top;
        block(top,context);
        if (!experiments.empty() && (!top.analyses.empty() || !top.queries.empty()))
            throw Error("E_EXPERIMENT", path + " move top-level analyses and observations into an experiment");
    }

    Program read(string selected, Context context = Context::Main) {
        declarations(context);
        auto& top = program.top;
        program.shared_params = top.params.size();
        program.shared_instances = top.instances.size();
        program.shared_nets = top.nets.size();
        if (experiments.empty()) {
            if (!selected.empty()) throw Error("E_EXPERIMENT", path + " has no named experiments");
        } else {
            if (selected.empty() && experiments.size() == 1) selected = experiments.begin()->first;
            auto choice = experiments.find(selected);
            if (choice == experiments.end()) {
                string names;
                for (auto& [name,_] : experiments) names += " " + name;
                throw Error("E_EXPERIMENT", path + " select --experiment from" + names);
            }
            program.experiment = selected;
            auto append = [](auto& dst, auto& src) {
                dst.insert(dst.end(),std::make_move_iterator(src.begin()),std::make_move_iterator(src.end()));
            };
            auto& extra = choice->second;
            append(top.params,extra.params);
            append(top.nets,extra.nets);
            append(top.instances,extra.instances);
            top.analyses = std::move(extra.analyses);
            top.queries = std::move(extra.queries);
        }
        return std::move(program);
    }
};

string read_library(const string& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) throw Error("E_IO", "cannot open " + path);
    string contents;
    std::array<char, 16384> chunk;
    while (input.read(chunk.data(), chunk.size()) || input.gcount())
        contents.append(chunk.data(), input.gcount());
    if (input.bad() || !input.eof()) throw Error("E_IO", "cannot read " + path);
    return contents;
}

// Keep lexical declarations separate from physical occurrences. Importing
// the same file twice creates two independent sets of editable defaults.
// Each source is read once, and only its declarations can be reused.
struct Libraries {
    Imports& imports;
    const Imports& previous;
    bool frozen;
    std::map<string, std::shared_ptr<const ComponentLibrary>> sources;
    std::set<string> active;

    std::shared_ptr<const ComponentLibrary> open(const ComponentImport& item) {
        if (frozen) {
            size_t i = imports.components.size();
            auto& old = previous.components;
            if (i >= old.size() || old[i].path != item.path ||
                old[i].name != item.name || !old[i].library)
                throw Error("E_SNAPSHOT", "missing frozen library " + item.path);
            return old[i].library;
        }
        auto& file = sources[item.path];
        if (file) return file;
        auto contents = read_library(item.path);
        for (const auto& old : previous.components)
            if (old.path == item.path && old.library && old.library->contents == contents)
                return file = old.library;
        auto unit = Reader(item.path, contents).read({}, Reader::Context::Library);
        auto result = std::make_shared<ComponentLibrary>();
        result->contents = std::move(contents);
        result->globals = std::move(unit.top);
        result->declarations = std::move(unit.imports);
        for (auto& def : unit.components) {
            auto name = def.name;
            if (intrinsic(name) || !result->definitions.try_emplace(name, std::move(def)).second)
                throw Error("E_DUPLICATE", def.source.location() + " duplicate or reserved component " + name);
        }
        return file = std::move(result);
    }

    void load(ComponentImport item, const string& prefix) {
        item.name = prefix + item.name;
        const string next = item.name + ".";
        const string where = item.source.location() + " importing components " + item.name + " ";
        auto [identity, fresh] = active.insert(item.path);
        if (!fresh)
            throw Error("E_INCLUDE", where + "recursive import of " + item.path);
        if (active.size() - 1 > 32 || imports.components.size() >= 1024)
            throw Error("E_INCLUDE", where + "component imports exceed 32 levels or 1024 files");
        try {
            item.library = open(item);
            const auto& declarations = item.library->declarations;
            imports.components.push_back(std::move(item));
            for (auto model : declarations.models) {
                model.name = next + model.name;
                imports.models.push_back(std::move(model));
            }
            for (const auto& child : declarations.components) load(child, next);
        } catch (const Error& e) {
            throw Error(e.code, where + e.what());
        }
        active.erase(identity);
    }
};

Program read_sources(const string& path, View contents, const string& experiment,
                     const Imports& previous, bool frozen) {
    auto program = Reader(path, contents).read(experiment);
    if (!program.imports.components.empty()) {
        Libraries loader{program.imports, previous, frozen, {}, {path}};
        vector<ComponentImport> pending;
        pending.swap(program.imports.components);
        for (auto& item : pending) loader.load(std::move(item), {});
    }
    if (frozen && program.imports.components.size() != previous.components.size())
        throw Error("E_SNAPSHOT", path + " changed component imports since capture");
    return program;
}

// A model namespace owns its section selector only when the declaration
// itself names a section. Instance parameters called "section" remain
// ordinary checked quantities in every other namespace.
void select_sections(Program& program, const Overrides& set) {
    for (const auto& edit : set) {
        const auto& [target, value] = edit;
        if (!target.ends_with(".section")) continue;
        for (auto& item : program.imports.models) if (target == item.name + ".section") {
            auto fail = [&](const string& message) {
                throw Error("E_OVERRIDE", item.source.location() + " " + target + " " + message);
            };
            if (item.section.empty()) fail("requires an explicit section in the models declaration");
            if (value.empty() || value.find_first_of(" \t\n\r=,()\"'") != string::npos ||
                value.find('\0') != string::npos)
                fail("expected one nonempty library section name");
            for (const auto& earlier : program.section_edits)
                if (target == earlier.first) fail("duplicate override");
            item.section = value;
            for (char& c : item.section) if ('A' <= c && c <= 'Z') c += 'a' - 'A';
            program.section_edits.push_back(edit);
            break;
        }
    }
    if (program.section_edits.empty()) return;
    // Check the final assignment, allowing two imports to swap sections.
    std::set<std::tuple<string,string,string>> selected;
    for (const auto& item : program.imports.models)
        if (!selected.emplace(item.name.substr(0, item.name.rfind('.')+1), item.path, item.section).second)
            throw Error("E_DUPLICATE", item.source.location() + " repeated model path " +
                        item.path + " section " + item.section);
}
} // namespace

// Ordinary products and sums have exact checked partials. Use them
// only after the native expression evaluator has accepted the value.
// Never return a partial derivative of an unsupported function.
Partials spice_partials(const Expr& e, const ScalarLookup& lookup) {
    Reader reader(e.source.file, e.text, e.source.line);
    Expr root = reader.expression();
    if (reader.peek().type != Token::End)
        throw Error("E_SENSITIVITY", "unsupported SPICE derivative " + e.text);
    auto convert = [&](auto& self, Expr& expr) -> void {
        if (expr.kind == Kind::Literal) {
            char number[64];
            auto [end, ec] = std::to_chars(number, number + sizeof number, input::literal(expr.text, false));
            if (ec != std::errc()) throw Error("E_NUMBER", "cannot format " + expr.text);
            expr.text.assign(number,end);
        } else if (expr.kind == Kind::Name) expr.text = input::lower(expr.text);
        else if (expr.kind == Kind::Unary || (expr.kind == Kind::Binary && expr.text != "^"))
            for (auto& arg : expr.args) self(self, arg.expr);
        else throw Error("E_SENSITIVITY", "unsupported SPICE derivative " + e.text);
    };
    convert(convert,root);
    Partials result;
    evaluate(root,[&](const Name& n){ return Quantity{lookup(n.text),scalar_dim}; },&result);
    return result;
}

bool Imports::unchanged() const {
    try {
        std::set<const ComponentLibrary*> seen;
        for (const auto& item : components)
            if (seen.insert(item.library.get()).second &&
                item.library->contents != read_library(item.path)) return false;
    } catch (const Error&) {
        return false;
    }
    std::set<const ModelLibrary*> seen;
    for (const auto& item : models)
        if (seen.insert(item.library.get()).second && !item.library->unchanged()) return false;
    return true;
}

void Imports::visit_sources(const InputVisitor& visit) const {
    for (const auto& item : components) visit(item.path, item.library->contents);
    for (const auto& item : models) item.library->visit_sources(visit);
}

Program parse_live_program(const string& path, std::string_view contents, const string& experiment,
                           const Imports& previous, const Overrides& set) {
    auto program = read_sources(path, contents, experiment, previous, false);
    select_sections(program, set);
    std::map<std::tuple<string,string,bool,bool>, std::shared_ptr<const ModelLibrary>> loaded;
    for (auto& item : program.imports.models) {
        auto& shared = loaded[{item.path, item.section, item.wrappers, item.strict}];
        if (shared) {
            item.library = shared;
            continue;
        }
        // The namespace and declaration location belong to the new program.
        // Only the immutable library and its own source records are shared.
        auto old = std::find_if(previous.models.begin(), previous.models.end(), [&](const ModelImport& m) {
            return m.path == item.path && m.section == item.section && m.wrappers == item.wrappers &&
                   m.strict == item.strict;
        });
        if (old != previous.models.end() && old->library && old->library->same_sample() &&
            old->library->unchanged()) {
            shared = old->library;
        } else {
            try {
                shared = std::make_shared<const ModelLibrary>(item.path, item.section,
                    item.wrappers ? ModelLibrary::Mode::Components :
                    item.strict ? ModelLibrary::Mode::Models : ModelLibrary::Mode::Mixed);
            } catch (const Error& e) {
                throw Error(e.code, item.source.location() + (item.wrappers ? " importing components " :
                            " importing models ") + item.name + " " + e.what());
            }
        }
        item.library = shared;
    }
    for (auto& item : program.imports.models) if (item.wrappers) index_wrappers(item);
    return program;
}

Program parse_program(const string& path, std::string_view contents, const string& experiment,
                      const Imports* captured, const Overrides& set) {
    if (!captured) return parse_live_program(path, contents, experiment, {}, set);
    auto program = read_sources(path, contents, experiment, *captured, true);
    select_sections(program, set);
    const auto& models = captured->models;
    if (models.size() != program.imports.models.size())
        throw Error("E_SNAPSHOT", path + " changed model imports since capture");
    for (size_t i = 0; i < program.imports.models.size(); ++i) {
        auto& item = program.imports.models[i];
        const auto& old = models[i];
        if (!old.library || old.name != item.name || old.path != item.path ||
            old.declared_section != item.declared_section || old.wrappers != item.wrappers ||
            old.strict != item.strict)
            throw Error("E_SNAPSHOT", item.source.location() + " changed model import " + item.name);
        // Two namespaces can swap sections of the same path. Reuse the
        // exact section and its own includes if either captured it.
        auto match = std::find_if(models.begin(), models.end(), [&](const ModelImport& m) {
            return m.path == item.path && m.section == item.section && m.wrappers == item.wrappers &&
                   m.strict == item.strict && m.library;
        });
        if (match != models.end() && match->library->same_sample()) {
            item.library = match->library;
            continue;
        }
        try {
            // A new seed needs new values, but the bytes still belong to
            // the selected section, which may have its own include tree.
            const auto& source = match != models.end() ? *match : old;
            item.library = std::make_shared<const ModelLibrary>(*source.library, item.section);
        } catch (const Error& e) {
            throw Error(e.code, item.source.location() + " selecting " + item.name + ".section=" +
                        item.section + " " + e.what());
        }
    }
    for (auto& item : program.imports.models) if (item.wrappers) index_wrappers(item);
    return program;
}

static string read_root(const string& path) {
    if (path != "-") return read_library(path);
    string text{std::istreambuf_iterator<char>(std::cin), {}};
    if (std::cin.bad()) throw Error("E_IO", "cannot read stdin");
    return text;
}

Outline read_outline(const string& path) {
    const auto text = read_root(path);
    Reader reader(path, text);
    reader.declarations(Reader::Context::Main);
    auto& p = reader.program;
    return {std::move(p.top), std::move(p.components), std::move(p.imports), std::move(reader.experiments)};
}

Program read_program(const string& path, const string& experiment,
                     const vector<string>& asks, const InputVisitor& visit, const Overrides& set) {
    auto text = read_root(path);
    auto program = parse_program(path, text, experiment, nullptr, set);
    if (visit) {
        visit(path,text);
        program.imports.visit_sources(visit);
    }
    append_asks(program, asks);
    return program;
}

void append_asks(Program& program, const vector<string>& asks) {
    if (asks.empty()) return;
    vector<Param> extra;
    // A command-line observation has its own source location and no access
    // to the declaration grammar. It cannot add a device or change the run.
    for (size_t i = 0; i < asks.size(); ++i) {
        Reader question("--ask", asks[i], i+1);
        auto query = question.declaration();
        if (question.peek().type != Token::End)
            question.error("expected just one result = expression per --ask");
        extra.push_back(std::move(query));
    }
    auto& queries = program.top.queries;
    queries.insert(queries.end(), std::make_move_iterator(extra.begin()), std::make_move_iterator(extra.end()));
}

} // namespace mirch::mi
