#pragma once

#include "system.hpp"
#include "noise.hpp"

namespace mirch {
void noise_contour(const Circuit&,const System&,const Device&,const vector<Query>&,NoiseReport&,Stats&);
}
