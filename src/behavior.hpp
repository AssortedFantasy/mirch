#pragma once

#include "deck_source.hpp"
#include "physics_models.hpp"
#include <optional>

namespace mirch::input {

// Bind parameter values and qualify controls in their lexical scope.
// Allocate node numbers later, in the ordinary device placement order.
struct Behavior {
    vector<string> pins;
    vector<std::pair<int,string>> currents;
    std::shared_ptr<PhysicsDeviceData> data;
    std::optional<double> ic{};
};
struct BehaviorMap {
    std::unordered_map<size_t, Behavior> scoped;
    Map<std::shared_ptr<const PhysicsModel>> laws;
    bool branch_charge = false;

    Behavior read(char tag, Cursor& after_name, const std::function<string(View)>& node,
                  const std::function<double(View)>& value, bool pi_declared);
};

bool behavioral(char tag, Cursor after_name);
void check_behavior(char tag, Cursor& after_name);

} // namespace mirch::input
