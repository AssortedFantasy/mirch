#pragma once
#include "circuit.hpp"
#include "result.hpp"
#include "stability.hpp"
#include "stats.hpp"
#include <iosfwd>
#include <optional>

namespace mirch {
class BoundCase;

struct AcPoint {
    double value;
    string method;
    long long newton;
    Results results;
};

struct BandObservation {
    string status;
    double value = 0, hz = 0, lo = 0, hi = 0;
    int count = 0;
};

struct AcSeries {
    vector<AcPoint> points;
    Stability stability;
    std::optional<Error> failure;
    double failed_value = 0;
    int linearizations = 0;
    vector<BandObservation> observations; // indexed like queries, empty if no reductions
};

// Evaluate one bound design in order. Stop at the first failed frequency.
AcSeries ac_sweep(Circuit&, Stats&, bool generic);
AcBand requested_band(const BoundCase&, const vector<string>& args, const Overrides&);
void write_ac_axis(const AcBand&, std::ostream&);
bool report_ac_sweep(const Circuit&, const AcSeries&, const Stats&, double elapsed,
                     const string& id, const string& mode, const string& record, bool human);
} // namespace mirch
