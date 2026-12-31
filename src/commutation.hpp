#pragma once
#include "analysis.hpp"

namespace mirch {
// Durations are local. There is no representable absolute clock between
// the endpoints of a tick. An empty first stage denotes backward Euler.
struct CommutationStep {
    double h;
    Vec first, end;
};
using CommutationTape = vector<CommutationStep>;
constexpr size_t commutation_limit=8000000; // unknown-step pairs
bool commutation_tick(const Circuit&, const Vec& start, double t, double end,
                      Stats&, Vec& finish, Vec& unresolved,
                      const Vec* start_tail = nullptr, Vec* end_tail = nullptr,
                      CommutationTape* tape = nullptr);
}
