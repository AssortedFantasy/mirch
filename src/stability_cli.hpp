#pragma once

#include "cli.hpp"
#include "stability.hpp"
#include <ostream>

namespace mirch {
inline void write_stability(std::ostream& out,const Stability& s) {
    out << R"(,"stability":{"scope":"all_finite_modes","status":)" << json(s.status)
        << R"(,"method":)" << json(s.method) << R"(,"equilibrium":)" << json(s.equilibrium);
    if (!s.reason.empty()) out << R"(,"reason":)" << json(s.reason);
    if (s.finite_modes>=0) out << R"(,"finite_modes":)" << s.finite_modes;
    if (s.growing_modes>=0) out << R"(,"growing_modes":)" << s.growing_modes;
    out << '}';
}
} // namespace mirch
