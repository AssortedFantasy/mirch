#pragma once

#include "analysis.hpp"

namespace mirch {
class Meter;
struct TransientProfile;

// Shared eligibility for auto selection and the corrected BDF5 stencil.
bool pulsed_mos_rectifier(const Circuit&, bool dispatch = false);
bool pwm_rectifier(const Circuit&);
bool driven_channels(const Circuit&);

// Keep only nominal step endpoints and the next scheduled corner. A
// perturbed solve may reject a proposal and resume adaptive stepping.
struct BdfGrid {
    vector<std::pair<double,double>> steps;
    bool record = true;
    size_t matched = 0;
};

// The meter and trace share accepted, dense-output and right-limit samples.
// For constrained branch integrals BDF also uses terminal charge differences.
Results bdf(const Circuit&, Meter&, const Sample&, const Sample& jump, Stats&, TransientProfile*, class MosSamples&,
            class Switches* = nullptr, BdfGrid* = nullptr);
} // namespace mirch
