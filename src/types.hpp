#pragma once

#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace mirch {

using std::string;
using std::vector;
using Vec = vector<double>;
constexpr double infinity = std::numeric_limits<double>::infinity();
using Overrides = vector<std::pair<string,string>>;

inline double get(const Vec& x, int index) { return index < 0 ? 0 : x[index]; }

} // namespace mirch
