#pragma once

#include "circuit.hpp"
#include "deck_source.hpp"
#include <functional>

namespace mirch::input {
void parse_cascades(const vector<Line>& raw, Circuit& c, Map<double>& overrides,
                    const std::function<double(View)>& value,
                    const std::function<int(View)>& node);
} // namespace mirch::input
