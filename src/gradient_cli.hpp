#pragma once

#include "sensitivity.hpp"
#include "derived.hpp"

namespace mirch {
// Compose derived quantities after all physical and experiment
// contributions have been collected in a common parameter basis.
void complete_gradients(Circuit&, Sensitivity&);
bool report_gradients(const Circuit&, const Sensitivity&, const string& id,
                      bool human = false, bool widths_only = false, bool geometry = false,
                      const string& elaboration = {}, const string* stream_record = nullptr,
                      bool native_parameter = false);
} // namespace mirch
