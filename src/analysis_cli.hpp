#pragma once

#include "frontend.hpp"

namespace mirch {

// Stream rows operate on the session binding. Only accept analysis options
// here, never new deck paths, model libraries or alternate output formats.
void stream_ports(BoundCase&, const vector<string>& args, bool generic, bool& solving,
                  const string& prefix);
void stream_bias(BoundCase&, const vector<string>& args, bool& solving, const string& prefix);
bool stream_noise(BoundCase&, const vector<string>& args, bool& solving, const string& prefix);

} // namespace mirch
