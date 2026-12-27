#pragma once

#include "deck_source.hpp"

namespace mirch::input {
void parse_bipolar(Model&, Fields&, const std::function<double(View)>& value);
void expand_bipolar(Circuit&);
} // namespace mirch::input
