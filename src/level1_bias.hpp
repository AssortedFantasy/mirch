#pragma once

#include "dc.hpp"
#include <algorithm>
#include <cmath>

namespace mirch {

struct Level1Bias {
    double vds, over, body_factor, threshold;
};

// N-channel coordinates. The active source changes on reversal.
inline Level1Bias level1_bias(const Device& d, const Vec& x, const DCNodes* wide = nullptr,
                              const Vec* tail = nullptr) {
    const auto [drain, gate, source, body] = d.pin;
    const auto& m = d.model;
    const double sign = d.kind == Kind::NMOS ? 1 : -1;
    auto drop = [&](int a, int b) {
        if (tail) {
            auto v = [&](int i){ return detail::DoubleDouble(get(x,i),get(*tail,i)); };
            return double(v(a)-v(b));
        }
        return wide ? wide->drop(a,b) : get(x,a)-get(x,b);
    };
    const double v = sign * drop(drain,source);
    const int active = v < 0 ? drain : source;
    double over = sign * (drop(gate,active) - m.vto);
    double body_factor = 0, shift = 0;
    if (m.gamma != 0) {
        const double vsb = sign * drop(active,body);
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

struct Level1Channel {
    double current, gm, gds;
};

// Current in card orientation. The slopes refer to the active source.
inline Level1Channel level1_channel(const Device& d, Level1Bias bias) {
    const auto& m = d.model;
    const double sign = d.kind == Kind::NMOS ? 1 : -1;
    const double v = bias.vds, over = bias.over;
    const double dir = v < 0 ? -1 : 1;
    const double vd = std::abs(v);

    double i = 0, gm = 0, gds = 0;
    if (over > 0) {
        const double beta = m.kp * (d.w / d.l);
        const double channel = std::min(vd, over);
        const double unmodulated = beta * channel * (over - 0.5 * channel);
        const double modulation = 1 + m.lambda * vd;
        i = unmodulated * modulation;
        gm = beta * channel * modulation;
        gds = beta * (over - channel) * modulation + m.lambda * unmodulated;
    }
    return {sign * dir * i, gm, gds};
}

// Replace just the Level 1 conduction term of a binary64 stamp.
// Use the same two-word channel law at DC handoff and in BDF Newton.
// The Jacobian stays at the leading word. Its product with the tail
// must not count this correction twice in the Newton right hand side.
inline void refine_channel(const Device& d, const Vec& x, const Vec& tail,
                           Vec& flow, Vec& currents, Vec* correction = nullptr) {
    double old = level1_channel(d,level1_bias(d,x)).current;
    double next = level1_channel(d,level1_bias(d,x,nullptr,&tail)).current;
    if (old==next) return;
    auto update = [&](int pin, double delta) {
        if (pin<0) return;
        flow[pin] += delta;
        currents[pin] += std::abs(next)-std::abs(old);
        if (correction) (*correction)[pin] += delta;
    };
    update(d.pin[0],next-old);
    update(d.pin[2],old-next);
}

} // namespace mirch
