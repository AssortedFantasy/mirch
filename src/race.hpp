#pragma once

#include "circuit.hpp"
#include "result.hpp"
#include "stats.hpp"

namespace mirch {
// More restrictive eligibility for automatic routing of static CMOS.
bool logic_auto(const Circuit&, Results&, Stats&);
bool logic_reuse(const Circuit&, Results&, Stats&, bool automatic = false);

// Compare requested crossings by zero-based index into Circuit::queries.
// Close times trigger up to two extra solves with tighter upstream error
// controls. This numerical sensitivity check cannot certify an ordering.
bool logic(const Circuit&, Results&, Stats&, const vector<std::pair<int,int>>& pairs);
} // namespace mirch
