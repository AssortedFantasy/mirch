#pragma once

#include "circuit.hpp"
#include "result.hpp"
#include "stats.hpp"
#include "logic/arc.hpp"

namespace mirch::directed {

// Retain the uncompressed accepted arcs on selected voltage nodes only.
// No partial waveform escapes if the specialized solver declines a deck.
bool capture(const Circuit&, const vector<int>& nodes, vector<Waveform>&, Results&, Stats&);
} // namespace mirch::directed
