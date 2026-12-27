#pragma once

#include "sensitivity.hpp"
#include "derived.hpp"

namespace mirch {
// Compose derived quantities after all physical and experiment
// contributions have been collected in a common parameter basis.
void complete_gradients(Circuit&, const DerivedPlan&, Sensitivity&);
bool report_gradients(const Circuit&, const Sensitivity&, const string& id,
                      bool human = false, bool widths_only = false, bool geometry = false,
                      const string& elaboration = {});
} // namespace mirch
