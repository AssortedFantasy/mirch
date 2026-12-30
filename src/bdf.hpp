#pragma once

#include "analysis.hpp"

namespace mirch {
class Meter;
struct TransientProfile;

// Shared eligibility for auto selection and the corrected BDF5 stencil.
bool pulsed_mos_rectifier(const Circuit&);
bool pwm_rectifier(const Circuit&);

// The meter and trace share accepted, dense-output and right-limit samples.
// For constrained branch integrals BDF also uses terminal charge differences.
Results bdf(const Circuit&, Meter&, const Sample&, const Sample& jump, Stats&, TransientProfile*, class MosSamples&, class Switches* = nullptr);
} // namespace mirch
