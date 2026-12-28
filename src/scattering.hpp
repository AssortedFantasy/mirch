#pragma once

#include "touchstone.hpp"

namespace mirch {

struct WavePort {
    int p, n;
    double ohms;
};

// Terminal pairs follow the original Touchstone port order. Nodes after
// c.nodes are new AC-only junctions, numbered consecutively from c.nodes.
struct WaveNetwork {
    Touchstone data;
    vector<std::pair<int,int>> pins;
    Vec delays; // optional one-way delay in seconds at each port
};

// Prepared AC circuit. One row-major S matrix per frequency, indexed by
// receiving port then incident port. Positive real power references only.
vector<vector<Phasor>> scattering(Circuit&, const vector<WavePort>&, const Vec& hz, Stats&,
                                  bool generic = false, const vector<WaveNetwork>& networks = {});
int ports_cli(int argc, char** argv, string library);

} // namespace mirch
