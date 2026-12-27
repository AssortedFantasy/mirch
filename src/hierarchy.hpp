#pragma once
#include "deck_source.hpp"
#include <functional>

namespace mirch::input {

struct Group {
    Line header;
    size_t begin, end;
};

// A synchronized group shares node voltages and sums physical currents.
// Retain its exact size even for the index chosen as the representative.
struct ReplicaAlias {
    string name;
    int copies;
};

// Expand X calls after include loading. Views into generated stay alive through
// device parsing. Groups are rewritten to cover the retained devices. Aliases
// map a probed synchronized copy to its representative's node or device.
vector<Line> expand(const vector<Line>& raw, std::deque<string>& generated,
                    Map<double>& overrides, const std::function<double(View)>& value,
                    vector<Group>& groups, const vector<Line>& queries, Map<ReplicaAlias>& aliases,
                    vector<Line>& models);

} // namespace mirch::input
