#pragma once

#include "analysis.hpp"

namespace mirch {
class Meter;

// The meter and trace share accepted, dense-output and right-limit samples.
// For constrained branch integrals BDF also uses terminal charge differences.
Results bdf(const Circuit&, Meter&, const Sample&, const Sample& jump, Stats&);
} // namespace mirch
