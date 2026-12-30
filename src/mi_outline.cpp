#include "error.hpp"
#include "cli.hpp"
#include "mi_ast.hpp"

#include <iostream>

namespace mirch {
namespace {

// Walk declarations, never an elaborated circuit. A missing import is often
// precisely why someone needs to see the interface first.
void describe(const mi::Outline& root, const string& path, bool machine) {
    auto& out = std::cout;
    auto names = [&](const auto& entries) {
        bool next = false;
        for (const auto& item : entries) {
            if (next) out << (machine ? "," : ", ");
            auto print = [&](const string& name) { out << (machine ? json(name) : name); };
            if constexpr (requires { item.text; }) print(item.text);
            else print(item.name);
            next = true;
        }
    };
    bool first = true;
    auto separate = [&] {
        if (!first) out << ',';
        first = false;
    };
    if (machine) {
        out << "{\"path\":" << json(path) << ",\"parameters\":[";
        names(root.shared.params);
        out << "],\"experiments\":[";
    } else {
        out << path << "  (declarations only)\n";
        if (!root.shared.params.empty()) {
            out << "  parameters  ";
            names(root.shared.params);
            out << '\n';
        }
    }
    auto experiment = [&](const string& name, const mi::SourceSpan& source, const mi::Block& body) {
        if (machine) {
            separate();
            out << "{\"name\":" << (name.empty() ? "null" : json(name))
                << ",\"source\":" << json(source.location()) << ",\"parameters\":[";
            if (!name.empty()) names(body.params);
            out << "],\"analyses\":[";
            bool comma = false;
            for (const auto& analysis : body.analyses) {
                if (comma) out << ',';
                out << "{\"name\":" << json(analysis.name) << ",\"kind\":" << json(analysis.expr.text) << '}';
                comma = true;
            }
            out << "],\"observations\":[";
            names(body.queries);
            out << "]}";
        } else {
            out << "  " << source.line << "  " << (name.empty() ? "top level" : "--experiment " + name);
            for (const auto& a : body.analyses) out << "  " << a.name << " = " << a.expr.text;
            out << '\n';
            if (!name.empty() && !body.params.empty()) {
                out << "      parameters  ";
                names(body.params);
                out << '\n';
            }
            if (!body.queries.empty()) {
                out << "      observe  ";
                names(body.queries);
                out << '\n';
            }
        }
    };
    for (const auto& [name, body] : root.experiments) experiment(name, body.source, body);
    const auto& top = root.shared;
    if (!top.analyses.empty() || !top.queries.empty())
        experiment({}, (top.analyses.empty() ? top.queries : top.analyses).front().source, top);

    first = true;
    if (machine) out << "],\"components\":[";
    for (const auto& c : root.components) {
        if (machine) {
            separate();
            out << "{\"name\":" << json(c.name) << ",\"source\":" << json(c.source.location()) << ",\"pins\":[";
            names(c.ports);
            out << "],\"parameters\":[";
            names(c.parameters);
            out << "]}";
        } else {
            out << "  " << c.source.line << "  component " << c.name << '(';
            names(c.ports);
            if (!c.parameters.empty()) {
                out << "; ";
                names(c.parameters);
            }
            out << ")\n";
        }
    }
    first = true;
    if (machine) out << "],\"imports\":[";
    auto library = [&](const string& kind, const auto& item, const string& section) {
        if (machine) {
            separate();
            out << "{\"kind\":" << json(kind) << ",\"name\":" << json(item.name)
                << ",\"source\":" << json(item.source.location()) << ",\"path\":" << json(item.path);
            if (!section.empty()) out << ",\"section\":" << json(section);
            out << '}';
        } else {
            out << "  " << item.source.line << "  " << kind << ' ' << item.name << " from " << json(item.path);
            if (!section.empty()) out << " section " << json(section);
            out << '\n';
        }
    };
    for (const auto& c : root.imports.components) library("components", c, {});
    for (const auto& m : root.imports.models) library(m.wrappers ? "components" : "models", m, m.section);
    if (machine) out << "]}\n";
}

} // namespace

int outline_cli(int argc, char** argv) {
    string path;
    bool machine = false, text = false;
    for (int i=1; i<argc; ++i) {
        string arg = argv[i];
        if (arg == "--mi") continue;
        if (!machine && !text && arg == "--json") machine = true;
        else if (!machine && !text && arg == "--text") text = true;
        else if (path.empty() && (arg == "-" || !arg.starts_with('-'))) path = arg;
        else {
            std::cerr << "E_OPTION Unexpected " << arg << ". See mirch outline --help.\n";
            return 2;
        }
    }
    if (path.empty()) {
        std::cerr << "E_OPTION Expected a .mi path. See mirch outline --help.\n";
        return 2;
    }
    try {
        describe(mi::read_outline(path), path, machine);
    } catch (const Error& e) {
        std::cerr << e.code << ' ' << e.what() << '\n';
        if (machine)
            std::cout << "{\"path\":" << json(path) << R"(,"solve":"not_run","status":"invalid","error":)"
                      << json_error(e) << "}\n";
        return 2;
    }
    return std::cout.flush() ? 0 : 1;
}

} // namespace mirch
