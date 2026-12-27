#pragma once
#include "types.hpp"
#include <map>

namespace mirch {

// In a checked experiment an observation or an initial state may read a
// resolved device field by name. Keep these sparse links separate from
// the circuit equations. Derivatives are in SI per unit of the field.
enum class ExperimentUse { State, Threshold, Sample, From, To, Frequency, Control };
struct ExperimentLink {
    string field, target, role;
    ExperimentUse use;
    long double derivative;
};
using ExperimentLinks = vector<ExperimentLink>;

// An explicit checked override can change several device properties. Keep
// every structural path, including stationary terms, for coverage checks.
struct CheckedEdit {
    string name, unit;
    double nominal = 0;
    std::map<string,long double> fields;
};

} // namespace mirch
