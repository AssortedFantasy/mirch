#pragma once
#include "analysis.hpp"

namespace mirch {
inline constexpr int max_startup_states = 24;

// Return an optional, observation-independent check on an accepted state.
// A discrepancy is a solve failure, never a substitute sample.
Sample nonlinear_regeneration(const Circuit&);
Sample regeneration_check(const Circuit&, Stats&);
} // namespace mirch
