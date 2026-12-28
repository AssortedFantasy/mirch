#pragma once

#include "sensitivity.hpp"

namespace mirch {

struct AcGradientGrid {
    Vec hz;
    vector<Sensitivity> points;
    std::optional<Error> failure;
    long long newton = 0, reverse_solves = 0, reverse_factors = 0;
};

AcGradientGrid ac_gradient_grid(Circuit&, std::optional<bool> geometry, const ExperimentLinks*,
                                 const CheckedEdit*, bool delvto);
bool report_ac_gradients(Circuit&, std::optional<bool> geometry, const ExperimentLinks*,
                         const CheckedEdit*, bool delvto, bool checked, const string& id,
                         bool human, bool explain, const string& elaboration, const string* record,
                         bool native_parameter = false);

} // namespace mirch
