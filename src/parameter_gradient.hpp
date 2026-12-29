#pragma once

#include "frontend.hpp"

namespace mirch {
struct Sensitivity;
// A native parameter can enter arbitrary expressions, models, signals and
// measurements. Differentiate complete rebindings of the frozen input.
// With result, return the scalar column in memory without a CLI report.
// An empty edit identifies a centered rebind instead of a device projection.
bool parameter_gradient(const InputSpec&, BoundCase&, const string& id, bool human, bool explain, bool no_geometry,
                        const string& elaboration, const string* stream_record, Sensitivity* result = nullptr);
}
