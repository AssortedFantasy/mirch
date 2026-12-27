#pragma once

#include "types.hpp"
#include <array>

namespace mirch {

struct Result {
    string unit;
    double value = 0;
    string status = "ok";
    // Interpolation interval or count of segments contributing to an
    // integral. A difference or elapsed time can have two sampled inputs.
    struct Sampling { double begin = -1, end = -1; int segments = 0; };
    std::array<Sampling,2> sampling{};
    // Last sample needed to confirm a crossing or settlement (or both
    // elapsed inputs), in seconds. Negative when the evidence is unavailable.
    double confirmed_at = -1;
    int jump_quadratures = 0; // trapezoids replaced by complete SDIRK intervals
    double extremum_at = -1; // winning time in s on a sampled trajectory
};
using Results = vector<Result>; // in query order

} // namespace mirch
