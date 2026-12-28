#pragma once

#include "circuit.hpp"
#include "system.hpp"

namespace mirch {

void event_stamp(const Circuit&, const Device&, const Vec&, System&);

// A capacitance matrix need not be symmetric. Keep the equation row
// separate from the two voltages controlling its displacement current.
struct EventCharge {
    struct Flow {
        int row, p, m;
        double slope;
        const Device* device;
    };
    vector<Flow> flows;
    struct Terminal {
        const Device* device;
        int row;
        double value, scale;
    };
    vector<Terminal> terminals;
    const Vec& left;

    EventCharge(const Circuit&, const Vec&);
    void verify(const Circuit&, const Vec&) const;
};

} // namespace mirch
