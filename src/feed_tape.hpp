#pragma once

#include "circuit.hpp"
#include "result.hpp"
#include "stats.hpp"
#include <algorithm>
#include <cmath>

namespace mirch {

// Classical RK4 stage voltages at k, k+1/2, k+1/2 and k+1 respectively.
// y[3] is the fourth trial point. The accepted endpoint is at(k+1).y[0].
struct FeedStep {
    double y[4];
    double slope;                     // dV/dt at y[0], V/s
};

// Points before first and after the last active interval have a constant
// extension. For a query exactly at the stop we return final directly.
struct FeedWave {
    int first = 0;
    vector<FeedStep> steps;
    double initial = 0, final = 0, final_slope = 0, charge = 0;
    int end() const { return first + static_cast<int>(steps.size()); }
    FeedStep at(int k) const {
        if (k >= first && k < end()) return steps[k-first];
        double y = k < first ? initial : final;
        return {{y,y,y,y}, k == end() ? final_slope : 0};
    }
};

struct FeedGrid {
    double start, ramp_end, stop, h, rail, margin;
    int ramps;
    bool rising;
    bool operator==(const FeedGrid&) const = default;
    double time(int k) const {
        if (k < ramps) return std::lerp(start,ramp_end,double(k)/ramps);
        return std::min(stop,ramp_end + (k-ramps)*h);
    }
};

struct FeedGateTape {
    int in, out;                       // pins in the caller's Circuit
    int parent;                        // index in gates, -1 for input PWL
    FeedWave wave;
};

struct FeedTape {
    FeedGrid grid;
    int source, supply;                // driving input and rail pin indices
    FeedWave input;                    // linear ramp starting at grid.start
    vector<FeedGateTape> gates;         // topological, one pair per output
};

// Returns false for unsupported topology, waveform or measurements. Voltage
// samples after grid.start use cubic Hermite interpolation with endpoint
// slopes clipped to [0,3] times the secant slope. Each gate's charge is the
// signed integral entering the positive rail over its own active intervals.
bool feed_tape(const Circuit&, Results&, Stats&, FeedTape&);

// Caller-owned alternative to the small per-thread CLI cache. Up to four
// independent grid schedules, each with at most records_per_grid entries.
// A cache must be accessed serially. It owns all saved data.
class FeedCache {
    struct Data;
    std::unique_ptr<Data> data;
public:
    explicit FeedCache(size_t records_per_grid = 32768);
    ~FeedCache();
    bool solve(const Circuit&, Results&, Stats&);
};
} // namespace mirch
