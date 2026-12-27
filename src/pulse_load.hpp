#pragma once

#include "device.hpp"
#include "pulse_wave.hpp"

namespace mirch::pulse {

// A measurement is D*u plus a sum of weighted drops w*(x-u), where each
// x solves tau dx/dt = u-x. Store the weighted IC residual independently
// to allow cancelling gains and retain a pure homogeneous decay.
struct Pole {
    Real tau, weight, initial;
};

// Scalar response after identical forcing cancels, including zero IC.
bool free_decay(Real tau, Real initial, const Query&, Result&);

struct Signal {
    Real direct = 0;
    vector<Pole> poles;

    void add(Real tau, Real weight, Real initial);
    void collect();
    bool measure(const Pulse& drive, const Device& v, const Options& opt,
                 const Query& q, Result& result, bool& spectrum) const;
};

} // namespace mirch::pulse
