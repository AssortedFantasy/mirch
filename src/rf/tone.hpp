#pragma once

#include <cmath>

namespace mirch::rf {
// Strict equality in the deck's parsed units. A near miss on a high-Q
// resonator is a different experiment, even when the text looks similar.
inline int tone_order(double hz, double fundamental, int order) {
    if (!(fundamental > 0)) return 0;
    double k = std::round(hz/fundamental);
    return k >= 1 && k <= order && hz == k*fundamental ? int(k) : 0;
}
} // namespace mirch::rf
