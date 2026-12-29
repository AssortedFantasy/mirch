#pragma once

#include "error.hpp"
#include "types.hpp"

namespace mirch {

enum class TranMethod { Auto, Sdirk2, Bdf, Trap };
inline const char* method_name(TranMethod m) {
    switch (m) {
    case TranMethod::Auto: return "auto";
    case TranMethod::Sdirk2: return "sdirk2";
    case TranMethod::Bdf: return "bdf";
    case TranMethod::Trap: return "trap";
    }
    return "";
}
inline bool parse_method(const string& name, TranMethod& out) {
    for (auto m : {TranMethod::Auto, TranMethod::Sdirk2, TranMethod::Bdf, TranMethod::Trap})
        if (name == method_name(m)) { out = m; return true; }
    return false;
}

enum class Analysis { Op, Tran, AC, HB, DC, TF };
inline const char* analysis_name(Analysis analysis) {
    constexpr const char* names[] = {"op","tran","ac","hb","dc","tf"};
    return names[int(analysis)];
}
// Empty for scalar AC. A band stores its endpoints and spacing, independent
// of the current scalar frequency used while evaluating the grid.
struct AcBand {
    enum Scale { Lin, Dec, Oct } scale = Lin;
    int n = 0, count = 0;
    double start = 0, stop = 0;
    static AcBand make(const string& scale, double n, double start, double stop);
    const char* name() const;
    Vec frequencies() const;
};

struct Options {
    Analysis analysis = Analysis::Op;
    double stop = 0, maxstep = infinity, rtol = 1e-5, atol = 1e-8;
    double freq = 0; // Hz, current point
    AcBand band;
    bool given = false;
    int maxsteps = 1000000;
    double tstep = 0, tstart = 0; // positional .tran nominal step and first saved time
    double temp_c = 27;
    double freq2 = 0;
    int harmonics = 1, harmonics2 = 0, samples = 0;
    TranMethod method = TranMethod::Auto;
    int tf_source = -1; // index in Circuit::devices, stable through private-node setup
    bool projected() const { return method == TranMethod::Bdf || method == TranMethod::Trap; }
};
enum class Metric { Value, Rise, Fall, Min, Max, Integral, Real, Imag, Mag, Phase, Settled,
                    Avg, Rms, PeakToPeak, Deriv, Cross, Find, Decibels, UnwrappedPhase,
                    Gain, Resistance, Conductance, Fourier };
struct Query {
    string name, probe;
    int index = -1, negative = -1; // x[index] - x[negative] for solved quantities, -1 for ground
    bool current = false;
    Metric metric = Metric::Value;
    double at = 0, from = 0, to = 0, level = 0;
    int count = 1;
    int k = 0, l = 0; // harmonic indices
    bool thermal = false; // private junction temperature rise, in K
    double lower = -infinity, upper = infinity; // settling band, in probe units
    int device_current = -1; // for i() without an unknown, index into Circuit::devices
    int current_copies = 1; // divide a synchronized stamp to observe one indexed copy
    int when = -1; // preceding primitive trigger for FIND/DERIV at a crossing
    bool power = false; // total electrical power entering device_current, watts
    // On an AC band, metric selects a real projection of each phasor.
    // A second operator can ask for a single observation of that curve.
    Metric band = Metric::Value;
    bool frequency_crossing() const {
        return band == Metric::Rise || band == Metric::Fall || band == Metric::Cross;
    }
    double fundamental = 0; // .four frequency in Hz, k is highest harmonic
    // The measured waveform keeps its own units even for time and energy results.
    const char* signal_unit() const { return power ? "W" : current ? "A" : thermal ? "K" : "V"; }
    bool area() const { return metric == Metric::Integral || metric == Metric::Avg; }
    bool crossing() const { return metric == Metric::Rise || metric == Metric::Fall || metric == Metric::Cross; }
    bool point() const { return metric == Metric::Value || (metric == Metric::Deriv && when < 0); }
};

inline double read(const Vec& x, const Query& q) {
    if (q.device_current >= 0) throw Error("E_PROBE", q.probe + " requires the device law.");
    return get(x,q.index) - get(x,q.negative);
}
string unit(const Query& q);
string projection_unit(const Query& q);

} // namespace mirch
