#pragma once

#include "analysis.hpp"

namespace mirch {
class Meter;
struct TransientProfile;

// The meter and trace share accepted, dense-output and right-limit samples.
// For constrained branch integrals BDF also uses terminal charge differences.
Results bdf(const Circuit&, Meter&, const Sample&, const Sample& jump, Stats&, TransientProfile*, class MosSamples&, class Switches* = nullptr);
} // namespace mirch
