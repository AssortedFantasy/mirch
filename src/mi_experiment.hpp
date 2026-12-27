#pragma once
#include "mi_elaborate.hpp"

namespace mirch::mi {

// Bind one trajectory and its observations to an elaborated design. No
// simulation takes place here. Failed bindings leave the design unchanged.
void bind_experiment(const Program&, Design&);

} // namespace mirch::mi
