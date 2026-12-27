#pragma once
#include "mi_elaborate.hpp"

namespace mirch::mi {
bool derived_observation(const Expr&);
DerivedPlan bind_derived(const Program&, const Design&, const vector<Query>&, Analysis);
} // namespace mirch::mi
