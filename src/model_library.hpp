#pragma once
#include "input_files.hpp"

#include "device.hpp"
#include <map>
#include <optional>
#include <string_view>

namespace mirch::input { struct Line; }

namespace mirch {

// A resolved, immutable native model card. The path and line identify the
// definition (including a selected bin), distinct from an instance's source.
// The model owns its data even after its originating library is released.
struct ModelCard {
    Kind kind;
    Model model;
    string path;
    int line;
    string origin; // definition location and include chain
};

// The default C++ view reads only model declarations. A mixed view also
// indexes subcircuits, without exposing their private models or executing
// a circuit. Components explicitly exposes those definitions to the binder.
class ModelLibrary {
    struct Data;
    std::unique_ptr<const Data> data;
    explicit ModelLibrary(std::unique_ptr<const Data>);
public:
    enum class Mode { Models, Mixed, Components };
    explicit ModelLibrary(const string& path, const string& section = {}, Mode = Mode::Models);
    // Borrowed definitions retain the actual included file and line.
    const vector<input::Line>& definitions() const;
    double constant(const string& name) const;
    bool defines_function(const string& name) const;
    void check_local(const string& name, std::string_view expr) const;
    // Device expressions use the occurrence's arguments. A library
    // function normally resolves free names in its defining environment.
    // In ngspice47 mode its body expands in the occurrence instead.
    double scalar(std::string_view expression,
                  const std::function<double(const string&)>& lookup, int depth = 0) const;
    // An unsampled parameter still shadows a global with the same name.
    using LocalValues = std::map<string,std::optional<double>>;
    using LocalExpressions = std::map<string,std::string_view>;
    std::shared_ptr<const ModelLibrary> local(const string& cell, const LocalValues& parameters,
                                              const LocalExpressions& expressions) const;
    bool contains(const string& name) const;
    bool depends_on(const string& parameter) const;
    // Select within a captured tree, without consulting live files.
    ModelLibrary(const ModelLibrary& snapshot, const string& section);
    ~ModelLibrary();
    void visit_sources(const InputVisitor&) const;
    bool same_sample() const;
    bool unchanged() const; // byte check of every file, including nested includes
    int level(const string& name) const;
    ModelCard resolve(const string& name, double w = 0, double l = 0) const;
};

} // namespace mirch
