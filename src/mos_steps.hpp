#pragma once

#include "mos_probe.hpp"
#include "probe.hpp"
#include "transient_feedback.hpp"
#include <algorithm>
#include <cmath>

namespace mirch {

inline MosSamples::MosSamples(const Circuit& c) {
    for (const auto& q : c.queries) if (q.device_current >= 0) {
        const auto& d = c.devices.at(q.device_current);
        if (mos_drain(d)) ports.try_emplace(&d);
    }
    if (!empty()) stage.resize(c.size());
}

inline void MosSamples::start(const Circuit& c, const Vec& x) {
    for (auto& [d,p] : ports) {
        p.previous = mos_point(c,*d,x);
        p.left = p.previous.f;
    }
}

// Never subtract two nearly equal large terminal charges to resolve a
// sub-ulp ramp. For a linear capacitor the tangent integral is exact.
// For nonlinear Q only take it when it agrees to subtraction roundoff.
inline MosPoint::Pins mos_delta(const MosPoint& base, const MosPoint& point, const Vec& delta) {
    MosPoint::Pins change{};
    for (const auto* rows : {&base.dq,&point.dq})
        for (auto [i,j,v] : *rows) change[i] += .5*v*get(delta,j);
    for (int k=0; k<4; ++k) {
        double raw = point.q[k]-base.q[k];
        double floor = 64*std::numeric_limits<double>::epsilon()*
                       (std::abs(point.q[k])+std::abs(base.q[k]));
        if (std::abs(raw-change[k]) > floor) change[k] = raw;
    }
    return change;
}

// Observe the two accepted SDIRK stages without adding an electrical
// node or a branch constraint. Keep F and Q separate until evaluating
// dQ/dt with exactly the stage weights used in the Newton equations.
inline bool MosSamples::step(const Circuit& c, const Vec& x, const Vec& first,
                             const Vec& last, double h, bool restart) {
    using sdirk::gamma;
    bool jump = false;
    for (size_t j=0; j<x.size(); ++j) stage[j] = x[j]+first[j];
    for (auto& [d,p] : ports) p.middle = mos_point(c,*d,stage);
    for (size_t j=0; j<x.size(); ++j) stage[j] = x[j]+last[j];
    for (auto& [d,p] : ports) {
        p.next = mos_point(c,*d,stage);
        auto a = mos_delta(p.previous,p.middle,first);
        auto b = mos_delta(p.previous,p.next,last);
        for (int k=0; k<4; ++k) {
            double rate1 = a[k]/(gamma*h);
            double rate2 = (b[k]-sdirk::ratio*a[k])/(gamma*h);
            p.end[k] = p.next.f[k] + rate2;
            p.mean[k] = std::lerp(p.middle.f[k],p.next.f[k],gamma) + b[k]/h;
            // A slope break changes displacement, not the arriving
            // sample. Extrapolate its departing rate from both stages.
            if (restart) {
                double right = p.previous.f[k]+(rate1-gamma*rate2)/(1-gamma);
                jump |= right != p.left[k];
                p.left[k] = right;
            }
        }
    }
    return jump;
}

inline void MosSamples::commit() {
    for (auto& [d,p] : ports) {
        p.previous = std::move(p.next);
        p.left = p.end;
    }
}

} // namespace mirch
