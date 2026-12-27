#pragma once

#include "mirch.hpp"

namespace mirch {
// Return false for unsupported networks or unresolved timing.
bool line_periodic(const Circuit&, Results&, Stats&);
}
