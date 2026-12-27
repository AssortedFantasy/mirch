#pragma once

#include "mirch.hpp"
#include <variant>

namespace mirch {

// Indices refer to the primitive results of this experiment. No solver
// coordinates survive here, so a reduction can renumber the unknowns.
struct Elapsed { size_t launch, arrival; };
struct Delivered { size_t charge; double volts; };
struct Derived {
    string name, probe;
    std::variant<Elapsed, Delivered> operation;
    string unit() const;
};
using DerivedPlan = vector<Derived>;

// Terminal reporting step. The appended descriptors are labels for the
// derived results, never requests to be sent to a solver.
void append_derived(const DerivedPlan&, Circuit&, Results&);

} // namespace mirch
