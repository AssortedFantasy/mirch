#pragma once
#include "deck_source.hpp"
#include "behavior.hpp"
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

struct FunctionScope;
struct GlobalParameters {
    std::function<double(View)> read;
    std::function<bool(const string&)> declared;
    const FunctionScope& functions;
};

// Check declaration scopes without expanding or executing any instance.
void index_library(const vector<Line>& definitions, const FunctionScope& globals);

// Expand X calls after include loading. Views into generated stay alive through
// device parsing. Groups are rewritten to cover the retained devices. Aliases
// map a probed synchronized copy to its representative's node or device.
vector<Line> expand(const vector<Line>& raw, std::deque<string>& generated,
                    Map<double>& overrides, const GlobalParameters& parameters,
                    vector<Group>& groups, const vector<Line>& queries, Map<ReplicaAlias>& aliases,
                    vector<Line>& models, BehaviorMap& sources, bool legacy);

} // namespace mirch::input
