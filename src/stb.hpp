#pragma once

#include "ac_ports.hpp"
#include "stability.hpp"

#include <optional>

namespace mirch {
class BoundCase;
struct StbRequest {
    // Device indices. Two probes must point in the same direction around the loop.
    vector<int> probes;
    bool common = false;
    Vec hz;
    vector<string> fields;
};

struct LoopPoint {
    double hz;
    Phasor ratio;
    bool resolved;
};
struct Crossing {
    double hz, margin;
    string direction;
};
struct LoopReport {
    vector<LoopPoint> points;
    vector<Crossing> unity, phase;
    bool phase_unresolved = false;
    string polarity = "unknown", dc_status = "ok", dc_error;
    std::optional<double> dc;
    Stability stability;
    Stats stats;
    long long evaluations = 0, gradient_factors = 0, gradient_solves = 0;
    Vec gradient;
    string gradient_method;
};

LoopReport stb(const Circuit&, const StbRequest&);
int stb_cli(int argc, char** argv, string& module);
void stream_stb(BoundCase&, const vector<string>& args, bool& solving, const string& prefix);
} // namespace mirch
