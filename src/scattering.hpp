#pragma once

#include "ac_ports.hpp"

namespace mirch {

struct WavePort {
    int p, n;
    double ohms;
};

// Prepared AC circuit. One row-major S matrix per frequency, indexed by
// receiving port then incident port. Positive real power references only.
vector<vector<Phasor>> scattering(Circuit&, const vector<WavePort>&, const Vec& hz, Stats&,
                                  bool generic = false);
int ports_cli(int argc, char** argv, string library);

} // namespace mirch
