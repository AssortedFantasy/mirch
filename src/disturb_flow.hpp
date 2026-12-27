#pragma once
#include "analysis.hpp"

namespace mirch {
bool disturb_flow(const Circuit&, const Sample&, double threshold, Stats&);
}
