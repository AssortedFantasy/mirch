#pragma once

#include "ac_ports.hpp"

namespace mirch {

// One circuit, one frequency. Keep the ordinary solution unless the probe
// can lose its signal in a bridge or notch cancellation.
class AcNull {
    struct Forests;
    std::shared_ptr<Forests> sums;
    const Circuit& c;
    double limit = -1;
    Phasor small(int, int, Phasor);
public:
    static constexpr int max_nodes = 12, max_edges = 9, max_dc_edges = 12;
    static constexpr double relative_limit = 1e-8;
    explicit AcNull(const Circuit& c) : c(c) {}
    // Empty unless the correction applies. One slot per device (log R,
    // log C or AC drive amplitude), followed by the log frequency slope.
    vector<Phasor> gradient(int p, int n, Phasor v) const;
    Phasor voltage(int p, int n, Phasor v) {
        if (p == n || c.nodes > max_nodes || p >= c.nodes || n >= c.nodes || p < -1 || n < -1)
            return v;
        return small(p,n,v);
    }
};

} // namespace mirch
