#pragma once

#include "circuit.hpp"
#include "result.hpp"

namespace mirch {

// Terminal reporting step. The appended descriptors are labels for the
// derived results, never requests to be sent to a solver.
void append_derived(const DerivedPlan&, Circuit&, Results&);

} // namespace mirch
