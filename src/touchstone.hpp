#pragma once

#include "ac_ports.hpp"

namespace mirch {
// Each sample is a full S matrix in receiver-major order. Port numbering
// follows ohms. No deck text, file names or node labels enter the output.
string touchstone(const Vec& ohms, const Vec& hz, const vector<vector<Phasor>>& samples);
} // namespace mirch
