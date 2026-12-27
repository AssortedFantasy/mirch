#pragma once

#include "circuit.hpp"
#include "result.hpp"
#include "stats.hpp"

namespace mirch {
// Return false for unsupported networks or unresolved timing.
bool line_periodic(const Circuit&, Results&, Stats&);
}
