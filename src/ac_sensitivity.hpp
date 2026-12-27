#pragma once

#include "sensitivity.hpp"

namespace mirch {

Sensitivity ac_sensitivity(const Circuit& c, bool compact_geometry = false,
                           const ExperimentLinks* links = nullptr,
                           const CheckedEdit* edit = nullptr);

} // namespace mirch
