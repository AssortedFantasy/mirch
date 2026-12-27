#pragma once
#include "circuit.hpp"
#include "stats.hpp"

namespace mirch {
// Replace the temporary voltage constraints in a private circuit copy
// by their departing current ramps. Keep the original unknown ordering.
Vec prebias_start(Circuit&, Stats&);
}
