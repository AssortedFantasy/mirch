#pragma once

#include "ac_ports.hpp"

#include <iosfwd>
#include <optional>

namespace mirch {
// Each sample is a full S matrix in receiver-major order. Port numbering
// follows ohms. No deck text, file names or node labels enter the output.
string touchstone(const Vec& ohms, const Vec& hz, const vector<vector<Phasor>>& samples);

// Single-ended power waves with frequency-independent references.
// Matrix and port order are the same as for touchstone() above.
struct Touchstone {
    Vec ohms, hz;
    vector<vector<Phasor>> samples;
    // Interpolate complex S in Hz, optionally after removing a known
    // one-way delay per terminal. Restore delay at the requested frequency.
    vector<Phasor> at(double frequency, const Vec& delays = {}) const;
    static constexpr double gain_tolerance = 1e-12;
    std::optional<double> allowed_excess = gain_tolerance; // nullopt for active networks
    size_t samples_over_default = 0;
};

// The .sNp extension gives the port count for files without [Version].
// Test all samples, including frequencies outside the requested sweep.
Touchstone read_touchstone(std::istream&, const string& path,
                           std::optional<double> allowed_excess = Touchstone::gain_tolerance);
} // namespace mirch
