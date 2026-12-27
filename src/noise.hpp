#pragma once

#include "mirch.hpp"
#include <optional>

namespace mirch {

// Each source is one independent random process. Branches within a process
// share its phase, so their transfers add BEFORE taking the squared modulus.
struct NoiseBranch {
    int positive, negative;  // current flows from positive to negative
    std::complex<double> weight = 1.;
};
struct CurrentNoise {
    string name;
    vector<NoiseBranch> branches;
    std::function<double(double)> psd;  // Hz -> one-sided A^2/Hz
};
struct NoiseRequest {
    string input;                  // name of independent voltage or current drive
    Vec hz;                        // strictly increasing, default circuit AC frequency
    vector<Query> observations;    // voltage differences / branch currents, default deck probes
    std::optional<double> resistor_kelvin;
    vector<string> mute_resistors;
    vector<CurrentNoise> injections;
    bool contributors = false;
    bool sampled_only = false;
    // Called at bias once per semiconductor. Empty means missing noise law.
    std::function<vector<CurrentNoise>(const Device&, const Vec&)> model;
    bool case_sensitive_names = false;
    string key(const string&) const;
};
struct NoisePoint {
    std::complex<double> gain;       // per unit of reference input
    double output_psd = 0;
    std::optional<double> input_psd; // absent at zero or numerically unresolved gain
    bool uncertain_gain = false;
    Vec source_psd;                  // output power per Hz in source order, on request
};
struct NoiseTrace {
    string name, unit;
    vector<NoisePoint> points;
    string output_integration, input_integration;
    std::optional<double> output_rms, input_rms; // band only, input requires gain everywhere
};
struct NoiseReport {
    string input, input_unit;
    double resistor_kelvin;
    Vec hz;
    vector<string> sources;
    vector<NoiseTrace> traces;
};

NoiseReport noise_sweep(const Circuit&, const NoiseRequest&, Stats&);
int noise_cli(int argc, char** argv); // argv[0] is --noise
} // namespace mirch
