#pragma once

#include "circuit.hpp"
#include "result.hpp"

namespace mirch {

// A nonempty method identifies a differential query answered directly
// from both terminal laws. All electrical regions still need validation.
void regional_traces(const Circuit&, const vector<int>& candidates, Results&, vector<string>& methods);

}
