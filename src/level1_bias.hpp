#pragma once

#include "mirch.hpp"
#include <cmath>

namespace mirch {

struct Level1Bias {
    double vds, over, body_factor, threshold;
};

// N-channel coordinates. The active source changes on reversal.
inline Level1Bias level1_bias(const Device& d, const Vec& x) {
    const auto [drain, gate, source, body] = d.pin;
    const auto& m = d.model;
    const double sign = d.kind == Kind::NMOS ? 1 : -1;
    const double v = sign * (get(x, drain) - get(x, source));
    const double vs = get(x, v < 0 ? drain : source);
    double over = sign * (get(x, gate) - vs - m.vto);
    double body_factor = 0, shift = 0;
    if (m.gamma != 0) {
        const double vsb = sign * (vs - get(x, body));
        const double root = std::sqrt(m.phi);
        if (vsb >= 0) {
            const double r = std::sqrt(m.phi + vsb);
            shift = m.gamma * vsb / (root + r);
            body_factor = m.gamma / (2 * r);
        } else {
            // Tangent continuation into forward bias, clipped where the
            // extrapolated square root vanishes. No bulk junction current.
            shift = m.gamma * std::max(-root, vsb / (2 * root));
            if (vsb > -2 * m.phi) body_factor = m.gamma / (2 * root);
        }
    }
    return {v, over - shift, body_factor, sign*m.vto + shift};
}

} // namespace mirch
