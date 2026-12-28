#pragma once

#include "circuit.hpp"

namespace mirch::detail {

// dJ/dx starts the transpose solve. Keep the weights on the measured
// device's terminal currents too. At fixed x those currents can still
// change with the design, even on grounded or shorted output pins.
struct DcOutput {
    const Device* device = nullptr;
    std::array<double,4> terminal{};
    double direct(const Device* d, size_t pin) const {
        return d == device && pin < terminal.size() ? terminal[pin] : 0;
    }
};
DcOutput dc_output(const Circuit&, const Query&, const Vec&, double, Vec& rhs);

} // namespace mirch::detail
