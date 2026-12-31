#pragma once
#include "circuit.hpp"
#include "bipolar_input.hpp"
#include "mi_ast.hpp"
#include "experiment_links.hpp"

#include <map>
#include <optional>

namespace mirch::mi {

// The key in Design is the physical path. Solver indices may be renumbered
// between experiments and are never reused as an occurrence's identity.
struct Terminal {
    string name;     // local name at this boundary
    string net;      // connected name in the caller, before alias resolution
    int node;        // index in the lowered circuit, -1 is ground
    SourceSpan source;
};

struct Occurrence {
    string type;
    SourceSpan source; // instance declaration
    std::optional<SourceSpan> definition; // component or device model declaration
    vector<Terminal> terminals;
    string model; // qualified model name for devices that use one
    int array_count = 0; // declared extent, zero for a scalar
};

struct Binding {
    Quantity value;
    SourceSpan declaration;
    SourceSpan source; // effective assignment, possibly on the command line
    vector<string> dependencies; // direct dependencies by physical path
    bool overridden = false;
};

struct Design {
    Circuit circuit;
    std::map<string, int> nodes, devices; // qualified paths, including terminal aliases
    std::map<string, Occurrence> occurrences;
    std::map<string, Binding> parameters; // parameters and explicit device properties
    struct Import {
        string path, section;
        vector<string> includes; // paths read by the selected section, in order
    };
    std::map<string, Import> model_imports;
    std::map<string, string> component_imports;
    std::map<string, SourceSpan> initial;  // explicit initial conditions by device path
    vector<input::BipolarGroup> bipolar;
    vector<size_t> passives; // keep nominal R/C values across experiment changes
    ExperimentLinks links;
    CheckedEdit edit;
    std::map<string,long double> direction; // sparse d(binding)/d(edit)

    Quantity lookup(const Name&) const;
};

// Bind the circuit. The experiment binder selects the analysis and probes
// separately, against these same physical identities.
Design elaborate(const Program&, const Overrides& = {}, const string& wrt = {});

} // namespace mirch::mi
