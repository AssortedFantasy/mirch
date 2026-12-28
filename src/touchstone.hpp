#pragma once

#include "ac_ports.hpp"

#include <iosfwd>

namespace mirch {
// Each sample is a full S matrix in receiver-major order. Port numbering
// follows ohms. No deck text, file names or node labels enter the output.
string touchstone(const Vec& ohms, const Vec& hz, const vector<vector<Phasor>>& samples);

// Passive, single-ended power waves with frequency-independent references.
// Matrix and port order are the same as for touchstone() above.
struct Touchstone {
    Vec ohms, hz;
    vector<vector<Phasor>> samples;
    // Interpolate complex S in Hz, optionally after removing a known
    // one-way delay per terminal. Restore delay at the requested frequency.
    vector<Phasor> at(double frequency, const Vec& delays = {}) const;
    static constexpr double gain_tolerance = 1e-12;
};

// The .sNp extension gives the port count for files without [Version].
// Reject the entire file if any sample fails the coherent power test.
Touchstone read_touchstone(std::istream&, const string& path);
} // namespace mirch
