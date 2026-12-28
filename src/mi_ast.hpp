#pragma once
#include "input_files.hpp"

#include "quantity.hpp"

#include <functional>
#include <memory>
#include <map>

namespace mirch { class ModelLibrary; }

namespace mirch::mi {

struct SourceSpan {
    string file;
    size_t line = 1, column = 1;
    string location() const {
        return file + ":" + std::to_string(line) + ":" + std::to_string(column);
    }
};

struct Name {
    string text;
    SourceSpan source;
};

struct Arg;
struct Expr {
    enum class Kind { Name, Literal, Call, Unary, Binary, Member, ModelRef, Spice };
    Kind kind = Kind::Name;
    // Dotted name/path, model namespace + "." + literal foreign key,
    // exact literal, callee (e.g. step.v), operator,
    // or member suffix (e.g. first, with base expression as args[0]).
    string text;
    SourceSpan source;
    vector<Arg> args;
};
struct Arg {
    string key; // empty for positional arguments
    Expr expr;
    SourceSpan source;
};
struct Param {
    string name;
    Expr expr;
    SourceSpan source;
};
struct Call {
    string name;
    int count = 1;
    string constructor;
    vector<Arg> args;
    SourceSpan source;
    bool array = false; // Distinguish a one-element array from a scalar
};
struct Block {
    vector<Param> params;
    vector<Name> nets;
    vector<Call> instances;
    vector<Param> analyses, queries;
};
struct Component : Block {
    string name;
    vector<Name> ports;
    vector<Param> parameters; // public defaults declared in the signature
    SourceSpan source;
};
bool intrinsic(const string& type);
bool model_declaration(const string& type, const vector<Arg>& args);
struct ComponentLibrary;
struct ComponentImport {
    string name, path;
    SourceSpan source;
    std::shared_ptr<const ComponentLibrary> library;
};
struct ModelImport {
    string name, path; // explicit namespace and path relative to the declaring file
    SourceSpan source;
    std::shared_ptr<const ModelLibrary> library;
    string section, declared_section; // effective selection and frozen declaration
    bool wrappers = false, strict = false;
    std::map<string,string> units{};
    string scale = "1m";
    std::shared_ptr<const ComponentLibrary> cells{};
};
struct Imports {
    vector<ModelImport> models;
    vector<ComponentImport> components;

    bool unchanged() const;
    void visit_sources(const InputVisitor&) const;
};
// Independent of the importing alias and of all effective model sections,
// parameter edits and physical state. Index once per distinct source.
struct ComponentLibrary {
    string contents;
    std::map<string, Component> definitions;
    Block globals;
    Imports declarations;
};
struct Program {
    vector<Component> components;
    Block top; // selected experiment, including shared top-level params
    string experiment;
    // Prefixes visible to component definitions, excluding experiment locals.
    size_t shared_params = 0, shared_instances = 0, shared_nets = 0;
    Imports imports;
    Overrides section_edits; // only edits consumed by declared model imports
};

// The root alone, before choosing an experiment or opening an import.
struct Experiment : Block { SourceSpan source; };
struct Outline {
    Block shared;
    vector<Component> components;
    Imports imports;
    std::map<string, Experiment> experiments;
};
Outline read_outline(const string& path);

using Lookup = std::function<Quantity(const Name&)>;
using Partials = vector<std::pair<string,long double>>;
Quantity evaluate(const Expr&, const Lookup& lookup, Partials* partials = nullptr);
// Parse a live replacement, checking the full import tree against disk
// before sharing an immutable library at the same lexical path.
Program parse_live_program(const string& path, std::string_view contents, const string& experiment,
                           const Imports& previous, const Overrides& set = {});
// A frozen session can select another experiment from the same source
// bytes without resolving its library paths on disk again.
Program parse_program(const string& path, std::string_view contents, const string& experiment = {},
                      const Imports* captured = nullptr, const Overrides& set = {});
void append_asks(Program&, const vector<string>& asks);
Program read_program(const string& path, const string& experiment = {},
                     const vector<string>& asks = {}, const InputVisitor& visit = {},
                     const Overrides& set = {});
} // namespace mirch::mi
