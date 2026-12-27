#pragma once
#include "device.hpp"
#include "system.hpp"
#include <map>

namespace mirch {

// Derivatives of the given-state initialization, before the independent
// slope unknowns are dropped. Capacitor currents include imposed source
// slopes and are in the same order as the capacitors in Circuit::devices.
struct InitialTangent {
    int size = 0;
    Entries jacobian;
    Vec capacitor_currents;
    // The sensitivity caller lists imposed voltages that can change.
    // Initialization returns the actual row of each independent constraint.
    std::map<const Device*,int> moving;
};

} // namespace mirch
