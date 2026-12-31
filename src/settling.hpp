#pragma once
#include "query.hpp"
#include "result.hpp"
#include <functional>

namespace mirch {

// A prepared waveform can answer a settling request if it can bound
// every subinterval ending at q.to. Its amplitude scale must include
// cancelling contributions. Pass infinity for a nonperiodic signal.
// A strictly monotone law may also supply its analytic entry time.
bool settle_suffix(const Query& q, Result& out, long double scale, double period,
                   const std::function<bool(const Query&, Result&)>& measure,
                   double monotone_entry = infinity);

} // namespace mirch
