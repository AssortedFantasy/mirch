#pragma once

#include "sensitivity.hpp"

#include <memory>

namespace mirch {

struct AcSensitivityCache;
struct AcSensitivityCacheDeleter {
    void operator()(AcSensitivityCache*) const;
};
using AcSensitivityCachePtr = std::unique_ptr<AcSensitivityCache, AcSensitivityCacheDeleter>;

Sensitivity ac_sensitivity(const Circuit& c, bool compact_geometry = false,
                           const ExperimentLinks* links = nullptr,
                           const CheckedEdit* edit = nullptr, bool delvto = false);

Sensitivity ac_sensitivity_cached(const Circuit& c, AcSensitivityCachePtr& cache,
                                  bool compact_geometry = false,
                                  const ExperimentLinks* links = nullptr,
                                  const CheckedEdit* edit = nullptr, bool delvto = false);

} // namespace mirch
