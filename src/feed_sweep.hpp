#pragma once

#include "circuit.hpp"
#include "stats.hpp"
#include <optional>
#include <span>

namespace mirch {

// Effective widths in metres and one grounded load in farads. The output
// pin must identify a leaf inverter. Each point starts from the same deck.
struct FeedSize {
    double wn, wp, cap;
};

// Row-major in point order, then Circuit::queries order. An empty value
// denotes a missing event. False means the fast family does not apply, with
// results and stats unmodified. Invalid sizes throw Error("E_SIZE", ...).
using FeedTable = vector<std::optional<double>>;
bool feed_sweep(const Circuit&, int output, std::span<const FeedSize> points,
                FeedTable& table, Stats& stats);

} // namespace mirch
