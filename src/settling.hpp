#pragma once
#include "mirch.hpp"

namespace mirch {

// A prepared waveform can answer a settling request if it can bound
// every subinterval ending at q.to. Its amplitude scale must include
// cancelling contributions. Pass infinity for a nonperiodic signal.
bool settle_suffix(const Query& q, Result& out, long double scale, double period,
                   const std::function<bool(const Query&, Result&)>& measure);

} // namespace mirch
