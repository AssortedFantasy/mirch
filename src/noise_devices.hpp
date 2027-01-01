#pragma once

#include "noise.hpp"

namespace mirch {
// Form intrinsic sources at the same DC point as the AC Jacobian. A device
// with coincident terminals can have no observable current branches.
vector<CurrentNoise> device_noise(const Device&, const Vec&, const struct DCNodes*,
                                  double temp_c, double first_hz, string& law, JunctionShot);
double spreading_conductance(const Device&, const Vec&, const DCNodes*);
} // namespace mirch
