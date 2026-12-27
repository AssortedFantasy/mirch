#pragma once
#include "deck_source.hpp"

namespace mirch::input {

struct Group {
    Line header;
    size_t begin, end;
};

// Expand X calls after include loading. Views into generated stay alive through
// device parsing. Groups are rewritten to cover the retained devices. Aliases
// map a probed synchronized copy to its representative's node.
vector<Line> expand(const vector<Line>& raw, std::deque<string>& generated,
                    Map<double>& overrides, const std::function<double(View)>& value,
                    vector<Group>& groups, const vector<Line>& queries, Map<string>& aliases);

} // namespace mirch::input
