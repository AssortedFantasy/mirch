#pragma once

#include "sensitivity.hpp"

#include <memory>

namespace mirch {

// Optional independent excitation and real linear observations of the
// interleaved phasors. The rows correspond to c.queries in order.
struct AcFunctional {
    Vec rhs;
    vector<Vec> rows;
};

struct AcSensitivityCache;
struct AcSensitivityCacheDeleter {
    void operator()(AcSensitivityCache*) const;
};
using AcSensitivityCachePtr = std::unique_ptr<AcSensitivityCache, AcSensitivityCacheDeleter>;

Sensitivity ac_functional_sensitivity(const Circuit&, AcSensitivityCachePtr&,
                                      bool compact_geometry, const AcFunctional&);

Sensitivity ac_sensitivity(const Circuit& c, std::optional<bool> compact_geometry = {},
                           const ExperimentLinks* links = nullptr,
                           const CheckedEdit* edit = nullptr, bool delvto = false);

Sensitivity ac_sensitivity_cached(const Circuit& c, AcSensitivityCachePtr& cache,
                                  std::optional<bool> compact_geometry = {},
                                  const ExperimentLinks* links = nullptr,
                                  const CheckedEdit* edit = nullptr, bool delvto = false);

} // namespace mirch
