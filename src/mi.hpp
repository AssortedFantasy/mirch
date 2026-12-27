#pragma once

#include "mi_elaborate.hpp"

namespace mirch::mi {

// Temporary questions and controls are restored even after a failed binding.
// Callers provide exclusive access to the parsed program during binding.
Design bind_program(Program&, const Overrides& set = {}, const vector<string>& asks = {}, const string& wrt = {});

// Select the experiment before resolving physical paths and overrides.
Design load(const string& path, const Overrides& set = {}, const string& experiment = {},
            const vector<string>& asks = {}, const string& wrt = {});

} // namespace mirch::mi
