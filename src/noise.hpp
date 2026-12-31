#pragma once

#include "circuit.hpp"
#include "stability.hpp"
#include "stats.hpp"
#include <complex>
#include <functional>
#include <optional>

namespace mirch {

// Each source is one independent random process. Branches within a process
// share its phase, so their transfers add BEFORE taking the squared modulus.
struct NoiseBranch {
    int positive, negative;  // current flows from positive to negative
    std::complex<double> weight = 1.;
    // Optional frequency-dependent replacement, e.g. induced gate noise.
    std::function<std::complex<double>(double)> weight_hz{};
};
// A time-varying signed modulation of a stationary 1/|f|^exponent
// process. A DC spectrum alone cannot specify its phase on reversal.
struct NoiseModulation {
    double polarity, exponent;
};
struct CurrentNoise {
    string name;
    vector<NoiseBranch> branches;
    std::function<double(double)> psd;  // Hz -> one-sided A^2/Hz
    std::optional<NoiseModulation> modulation{};
    // Relative polarity of a frozen compact fluctuation on bias reversal.
    // Applies only across bias points. A single-bias PSD is unchanged.
    double frozen_orientation = 1;
};
// Auto selects bidirectional shot noise for ideal n=1 Shockley diodes.
enum class JunctionShot { Auto, Bidirectional, Net };
struct NoiseRequest {
    string input;                  // name of independent voltage or current drive
    Vec hz;                        // strictly increasing, default circuit AC frequency
    vector<Query> observations;    // voltage differences / branch currents, default deck probes
    std::optional<double> resistor_kelvin;
    vector<string> mute_resistors;
    vector<CurrentNoise> injections;
    bool contributors = false;
    bool sampled_only = false;
    JunctionShot junction_shot = JunctionShot::Auto;
    // Optional override for built-in laws. An empty result is an error.
    std::function<vector<CurrentNoise>(const Device&, const Vec&)> model;
    bool case_sensitive_names = false;
    // Ordered pairs of selected observations. Sxy = E[X conjugate(Y)].
    vector<std::pair<string,string>> cross;
    std::optional<double> reference_hz; // band RMS scaled to a tone at this frequency
    string source_resistor; // for 290 K noise figure, series V or parallel I
    string key(const string&) const;
};
struct NoiseFigure {
    double factor, db;
};
struct NoisePoint {
    std::complex<double> gain;       // per unit of reference input
    double output_psd = 0;
    std::optional<double> input_psd; // absent at zero or numerically unresolved gain
    bool uncertain_gain = false;
    Vec source_psd;                  // output power per Hz in source order, on request
    std::optional<NoiseFigure> figure; // requires a source resistor and resolved gain
};
struct NoiseTrace {
    string name, unit;
    vector<NoisePoint> points;
    string output_integration, input_integration;
    std::optional<double> output_rms, input_rms; // band only, input requires gain everywhere
    double reference_gain = 0; // magnitude, in output units per input unit
    std::optional<double> reference_input_rms;
    string reference_status;
};
struct NoiseCross {
    size_t first, second;   // indices of traces in the same report
    vector<std::complex<double>> psd;
    Vec difference_psd;     // same-unit outputs only, computed before squaring
};
struct NoiseReport {
    string input, input_unit;
    double resistor_kelvin;
    // Local TEMP/DTEMP overrides to the ambient noise temperature above.
    vector<std::pair<string,double>> local_kelvin;
    Vec hz;
    vector<string> sources;
    vector<string> laws;
    double device_kelvin = 0;
    vector<std::pair<string,double>> local_device_kelvin;
    vector<NoiseTrace> traces;
    vector<NoiseCross> cross;
    std::optional<double> reference_hz;
    string source_resistor;
    double source_resistance_ohm = 0;
    static constexpr double noise_reference_kelvin = 290;
    Stability stability;
};

NoiseReport noise_sweep(const Circuit&, const NoiseRequest&, Stats&);
// RMS of V_first(t) - V_second(t + lag) at thermal equilibrium. A null
// result means unbounded white noise with ideal instantaneous sampling.
// A positive aperture averages both samples over equal rectangular windows.
struct NoiseDifference { Query first, second; double lag; };
vector<std::optional<double>> noise_differences(const Circuit&,double kelvin,
                                                const vector<NoiseDifference>&,Stats&,
                                                double aperture=0);
int noise_cli(int argc, char** argv, string& module); // argv[0] is --noise
} // namespace mirch
