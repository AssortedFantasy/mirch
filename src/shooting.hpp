#pragma once

#include "analysis.hpp"
#include "commutation.hpp"
#include <complex>
#include <optional>

namespace mirch {

// Restart at the left boundary of a periodic orbit. The Newton iterate
// supplies x and Q(x), including private device unknowns.
using StageObserver = std::function<void(double,const Vec&,const Vec&)>;
using TickObserver = std::function<void(double,CommutationTape&&)>;
void shooting_stages(const Circuit&, const Vec&, const Sample&, const Sample&, const StageObserver&, Stats&, const Vec& grid, const TickObserver&, double strobe);

void shooting_warmup(const Circuit&, const Sample&, Stats&);

struct Shooting {
    double period = 0, warmup = 0;
    int phase = -1;
    double level = 0;
    // Driven voltage response, or (phase >= 0 and noise) autonomous
    // phase fluctuations at frequency Hz offset from the carrier.
    int source = -1, probe = -1;
    double frequency = 0;
    int sidebands = 0;
    // Driven voltage noise may observe a single endpoint instead of
    // integrating the demodulated voltage. Phase zero is the cycle end.
    std::optional<double> sample_at;
    double strobe() const { return sample_at ? (*sample_at==0 ? period : *sample_at) : 0.; }
    bool noise = false, crossing_noise = false, frozen_compact = false;
};
struct OrbitPoint {
    double time;
    Vec first, end;
    CommutationTape local;
};
struct PeriodicNoise {
    string name, law;
    vector<std::complex<double>> amplitudes;
    double psd, exponent;
    double coherent_bound = 0;
    bool compact = false;
};
struct Orbit {
    double period = 0, residual = 0, correction = 0;
    double warmup = 0, seed_age = 0; // age of the last crossing in estimated periods
    string warmup_method;
    double pulse_restart = 0; // seconds of the carrier tail used to reseed
    double sine_restart = 0; // temporary shooting section in seconds
    int iterations = 0, projections = 0, continuations = 0;
    bool matrix_free = false;
    int krylov_products = 0;
    double krylov_residual = 0;
    Stats stats;
    Vec start, min, max, mean;
    vector<OrbitPoint> steps;
    bool allow_ticks=false;
    size_t local_steps=0;
    vector<std::complex<double>> gains;
    double output_psd = 0;
    vector<PeriodicNoise> contributors;
    int noise_refinements = 0;
    double neutral_right = 0, neutral_left = 0, edge_slope = 0;
    int contracting_power = 0;
};

Orbit shoot(Circuit, const Shooting&);
class BoundCase;
void stream_pss(BoundCase&, const vector<string>& args, bool& solving, const string& prefix);
int shooting_cli(int argc, char** argv, string& module);
} // namespace mirch
