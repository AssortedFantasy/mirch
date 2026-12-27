#pragma once

#include <cstddef>
#include <string>
#include <variant>
#include <vector>

namespace mirch {

// Indices refer to the primitive results of this experiment. No solver
// coordinates survive here, so a reduction can renumber the unknowns.
struct Elapsed { std::size_t launch, arrival; };
struct Delivered { std::size_t charge; double volts; };
struct Derived {
    std::string name, probe;
    std::variant<Elapsed, Delivered> operation;
    std::string unit() const;
};
using DerivedPlan = std::vector<Derived>;

} // namespace mirch
