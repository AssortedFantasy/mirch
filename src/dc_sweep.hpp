#pragma once

#include "circuit.hpp"
#include "result.hpp"
#include "stats.hpp"
#include <optional>

namespace mirch {

// A failed point terminates the requested path. Keep the preceding points,
// their seed provenance and diagnostics. Never reuse a partial solution.
struct DCPoint {
    double value, outer_value;
    const char* seed;
    long long newton, shunts;
    int substeps;
    string method;
    vector<int> floating;
    Results results;
};

struct DCSeries {
    vector<DCPoint> points;
    std::optional<Error> failure;
};

class BoundCase;

// A stream can borrow an operating point for a single grid request.
class DCOverride {
    Circuit* active = nullptr;
public:
    DCOverride(BoundCase&, const Overrides&, const vector<string>& args);
    DCOverride(const DCOverride&) = delete;
    ~DCOverride();
    explicit operator bool() const { return active != nullptr; }
};

Circuit dc_network(const Circuit&);
DCSeries dc_sweep(const Circuit&, Stats&);
bool report_sweep(const Circuit&, const DCSeries&, const Stats&, double elapsed,
                  const string& id, const string& mode, const string& record, bool human);

} // namespace mirch
