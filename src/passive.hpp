#pragma once
#include "circuit.hpp"
#include "result.hpp"
#include "stats.hpp"

namespace mirch {
bool passive_radau(const Circuit&, Results&, Stats&);
}
