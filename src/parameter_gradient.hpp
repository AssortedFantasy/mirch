#pragma once

#include "frontend.hpp"

namespace mirch {
// A native parameter can enter arbitrary expressions, models, signals and
// measurements. Differentiate complete rebindings of the frozen input.
bool parameter_gradient(const InputSpec&, BoundCase&, const string& id, bool human, bool explain, bool no_geometry,
                        const string& elaboration, const string* stream_record);
}
