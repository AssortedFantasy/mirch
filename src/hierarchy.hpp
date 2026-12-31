#pragma once
#include "deck_source.hpp"
#include "behavior.hpp"
#include <functional>
#include <span>
#include <unordered_set>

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
struct GlobalScope {
    std::function<double(View)> read;
    std::function<bool(const string&)> declared;
    std::function<View(const string&)> distribution;
    const FunctionScope& functions;
    const std::unordered_set<string>& nodes;
};

// Check declaration scopes without expanding or executing any instance.
void check_library_scalar(View value, const FunctionScope& globals);
void check_library_card(Cursor& after_keyword, const FunctionScope& globals);
void index_library(std::span<const Line> definitions, const FunctionScope& globals);

// Expand X calls after include loading. Views into generated stay alive through
// device parsing. Groups are rewritten to cover the retained devices. Aliases
// map a probed synchronized copy to its representative's node or device.
vector<Line> expand(const vector<Line>& raw, std::deque<string>& generated,
                    Map<double>& overrides, const GlobalScope& parameters,
                    vector<Group>& groups, const vector<Line>& queries, Map<ReplicaAlias>& aliases,
                    vector<Line>& models, BehaviorMap& sources, bool legacy, const vector<Line>& stitches);

} // namespace mirch::input
