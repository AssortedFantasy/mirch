#include "mi_ast.hpp"
#include "model_library.hpp"

#include <charconv>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string_view>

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

vector<Token> tokenize(const string& path, View text, size_t line) {
    vector<Token> tokens;
    size_t bol = 0;
    int depth = 0;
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
                ++i;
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
                auto end = text.find_first_of("]\n", i);
                if (end == View::npos || text[end] != ']')
                    syntax({path,line,start-bol+1}, "expected ']' after compound unit");
                i = end+1;
            } else {
                while (i < text.size() && (letter(text[i]) || static_cast<unsigned char>(text[i]) >= 128)) ++i;
            }
            emit(Token::Number);
        } else {
            if (c == '(') ++depth;
            if (c == ')' && depth > 0) --depth;
            if (View("(){}[]=;,.+-*/^").find(c) == View::npos)
                syntax({path,line,start-bol+1}, "unexpected character '" + string(1,c) + "'");
            emit(Token::Symbol);
        }
    }
    tokens.push_back({Token::End, {}, line, text.size()-bol+1});
    return tokens;
}

const std::set<string> analyses = {"tran", "op", "ac"};
const std::set<string> observations = {
    "at","min","max","integral","crossings","nth","real","imag","mag","phase",
    "elapsed","delivered"
};

int precedence(View op) {
    if (op == "+" || op == "-") return 1;
    if (op == "*" || op == "/") return 2;
    if (op == "^") return 4;
    return 0;
}

struct Reader {
    string path;
    vector<Token> tokens;
    size_t pos = 0;
    Program program;
    std::map<string, Block> experiments;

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
        block(cell, false, true);
    }

    void statement(Block& body, bool component) {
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
        const bool analysis = call && analyses.contains(value.text);
        if (call && !analysis && !observations.contains(value.text) && value.text.find('.') == string::npos) {
            body.instances.push_back({id.text,count,value.text,std::move(value.args),id.source,array});
        } else {
            if (array) syntax(id.source, "only circuit instances can be arrays");
            if (component) syntax(id.source, "use a component instance or 'param' in a component body");
            auto& entries = analysis ? body.analyses : body.queries;
            entries.push_back({id.text,std::move(value),id.source});
        }
    }

    void model_import() {
        auto alias = name();
        expect("from");
        auto at = here();
        std::filesystem::path file = quoted();
        if (file.is_relative()) {
            if (path == "-")
                throw Error("E_INCLUDE", at.location() + " use an absolute model library path on stdin");
            file = std::filesystem::path(path).parent_path() / file;
        }
        // Preserve lexical paths for symlink replacement and nested includes.
        string resolved = file.string();
        string section;
        if (take("section")) {
            section = peek().type == Token::Quoted ? quoted() : name().text;
            if (section.empty()) syntax(at, "expected a nonempty model library section");
            for (char& c : section) if ('A' <= c && c <= 'Z') c += 'a' - 'A';
        }
        for (auto& previous : program.models) {
            if (alias.text == previous.name || (resolved == previous.path && section == previous.section))
                throw Error("E_DUPLICATE", alias.source.location() + " repeated model " +
                            (alias.text == previous.name ? "namespace " + alias.text : "path " + resolved) +
                            ", first declared at " + previous.source.location());
        }
        program.models.push_back({alias.text, resolved, alias.source, {}, section, section});
    }

    void block(Block& body, bool top, bool in_component = false) {
        for (;;) {
            while (take("\n") || take(";")) {}
            if (top && peek().type == Token::End) return;
            if (!top && take("}")) return;
            if (peek().type == Token::End) error("expected '}'");
            if (peek().text == "models" && tokens[pos+1].type == Token::Word) {
                if (!top) error("declare model libraries at file scope");
                ++pos;
                model_import();
            } else if (top && take("component")) {
                component();
            } else if (top && take("experiment")) {
                auto id = name();
                auto [it, fresh] = experiments.try_emplace(id.text);
                if (!fresh) throw Error("E_DUPLICATE", id.source.location() + " repeated experiment " + id.text);
                expect("{");
                block(it->second,false);
            } else {
                statement(body,in_component);
            }
            if (peek().type != Token::End && peek().text != "\n" && peek().text != ";" && peek().text != "}")
                error("expected a line break between statements");
        }
    }

    Program read(string selected) {
        auto& top = program.top;
        block(top,true);
        program.shared_params = top.params.size();
        program.shared_instances = top.instances.size();
        program.shared_nets = top.nets.size();
        if (experiments.empty()) {
            if (!selected.empty()) throw Error("E_EXPERIMENT", path + " has no named experiments");
        } else {
            if (!top.analyses.empty() || !top.queries.empty())
                throw Error("E_EXPERIMENT", path + " move top-level analyses and observations into an experiment");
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

// A model namespace owns its section selector only when the declaration
// itself names a section. Instance parameters called "section" remain
// ordinary checked quantities in every other namespace.
void select_sections(Program& program, const Overrides& set) {
    for (const auto& edit : set) {
        const auto& [target, value] = edit;
        if (!target.ends_with(".section")) continue;
        for (auto& item : program.models) if (target == item.name + ".section") {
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
    std::set<std::pair<string, string>> selected;
    for (const auto& item : program.models)
        if (!selected.emplace(item.path, item.section).second)
            throw Error("E_DUPLICATE", item.source.location() + " repeated model path " +
                        item.path + " section " + item.section);
}
} // namespace

Program parse_live_program(const string& path, std::string_view contents, const string& experiment,
                           const vector<ModelImport>& previous, const Overrides& set) {
    auto program = Reader(path, contents).read(experiment);
    select_sections(program, set);
    for (auto& item : program.models) {
        // The namespace and declaration location belong to the new program.
        // Only the immutable library and its own source records are shared.
        auto old = std::find_if(previous.begin(), previous.end(), [&](const ModelImport& m) {
            return m.path == item.path && m.section == item.section;
        });
        if (old != previous.end() && old->library && old->library->unchanged()) {
            item.library = old->library;
            continue;
        }
        try {
            item.library = std::make_shared<const ModelLibrary>(item.path, item.section);
        } catch (const Error& e) {
            throw Error(e.code, item.source.location() + " importing models " + item.name + " " + e.what());
        }
    }
    return program;
}

Program parse_program(const string& path, std::string_view contents, const string& experiment,
                      const vector<ModelImport>* captured, const Overrides& set) {
    if (!captured) return parse_live_program(path, contents, experiment, {}, set);
    auto program = Reader(path, contents).read(experiment);
    select_sections(program, set);
    if (captured->size() != program.models.size())
        throw Error("E_SNAPSHOT", path + " changed model imports since capture");
    for (size_t i = 0; i < program.models.size(); ++i) {
        auto& item = program.models[i];
        const auto& old = captured->at(i);
        if (!old.library || old.name != item.name || old.path != item.path ||
            old.declared_section != item.declared_section)
            throw Error("E_SNAPSHOT", item.source.location() + " changed model import " + item.name);
        // Two namespaces can swap sections of the same path. Reuse the
        // exact section and its own includes if either captured it.
        auto match = std::find_if(captured->begin(), captured->end(), [&](const ModelImport& m) {
            return m.path == item.path && m.section == item.section && m.library;
        });
        if (match != captured->end()) {
            item.library = match->library;
            continue;
        }
        try {
            item.library = std::make_shared<const ModelLibrary>(*old.library, item.section);
        } catch (const Error& e) {
            throw Error(e.code, item.source.location() + " selecting " + item.name + ".section=" +
                        item.section + " " + e.what());
        }
    }
    return program;
}

Program read_program(const string& path, const string& experiment,
                     const vector<string>& asks, const InputVisitor& visit, const Overrides& set) {
    std::ifstream file;
    if (path != "-") {
        file.open(path);
        if (!file) throw Error("E_IO", "cannot open " + path);
    }
    std::istream& input = path == "-" ? std::cin : file;
    string text{std::istreambuf_iterator<char>(input), {}};
    if (input.bad()) throw Error("E_IO", "cannot read " + path);
    auto program = parse_program(path, text, experiment, nullptr, set);
    if (visit) {
        visit(path,text);
        for (const auto& item : program.models) item.library->visit_sources(visit);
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
