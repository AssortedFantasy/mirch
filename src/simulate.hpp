#pragma once

#include "circuit.hpp"
#include "result.hpp"
#include "stats.hpp"
#include <functional>
#include <map>

namespace mirch {

// Overrides for experiments. Ordinary callers state what they want to
// observe in the circuit and leave the solver choice open.
enum class Strategy { Auto, Generic, Fold, Feed, Logic, Memory, Extract, StageCharge };

struct TransientProfile;
struct Stability;
struct Request {
    Strategy strategy = Strategy::Auto;
    bool reuse = false;
    string trace;
    vector<int> trace_probes; // primitive observation indices, empty for all unknowns
    double trace_from = 0, trace_to = infinity;
    unsigned trace_points = 0; // optional uniform grid on a continuous RC trajectory
    vector<std::pair<int,int>> races; // indices in this circuit's primitive queries
    TransientProfile* profile = nullptr;
    Stability* stability = nullptr; // optional AC verdict at the solved bias
    // In-process alternative to a file. Each callback borrows one
    // physical row, excluding time, in the same order as the CSV fields.
    std::function<void(double,const Vec&)> trace_sink;
    struct BdfGrid* bdf_grid = nullptr; // optional step proposals for parameter stencils
    bool tracing() const { return !trace.empty() || bool(trace_sink); }
    bool specialized() const { return strategy != Strategy::Auto && strategy != Strategy::Generic; }
};

// A rank, an extremum and a sample can have different evidence even when
// asked together. Preserve the method per answer when combining regions.
struct RunStats : Stats {
    std::map<string,int> regions;
    vector<string> measured_by;
    int largest = 0;
};

bool has_line(const Circuit&);
Results integrate(const Circuit&, const Request&, Stats&, bool delayed, bool generic);
Results simulate(const Circuit&, const Request&, RunStats&);
using Evaluate = std::function<Results(const Circuit&, Stats&)>;
bool independent(const Circuit&, const Evaluate&, Results&, RunStats&);

} // namespace mirch
