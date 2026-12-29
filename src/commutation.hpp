#pragma once
#include "analysis.hpp"

namespace mirch {
bool commutation_tick(const Circuit&, const Vec& start, double t, double end,
                      Stats&, Vec& finish, Vec& unresolved,
                      const Vec* start_tail = nullptr, Vec* end_tail = nullptr);
}
