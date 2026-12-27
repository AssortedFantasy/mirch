#pragma once
#include "stamp.hpp"
#include "deck_source.hpp"
#include <functional>

namespace mirch::input {

// The descriptor owns the list of supported parameters, including their
// numeric types. Validate every card here even if no device instantiates it.
inline void parse_osdi(Model& model, Fields& fields, const std::function<double(View)>& value, Kind kind) {
    auto params = std::make_shared<vector<std::pair<string,double>>>();
    params->reserve(fields.items.size());
    for (auto& [key, token] : fields.items) {
        if (token.empty()) continue;
        params->emplace_back(key, value(token));
        token = {};
    }
    model.osdi_params = std::move(params);
    validate_osdi(model, kind);
}

} // namespace mirch::input
