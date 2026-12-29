#pragma once

#include "cli.hpp"
#include "frontend.hpp"
#include "session.hpp"
#include <iomanip>
#include <sstream>

namespace mirch {

// Freeze exactly the bytes that define the axes. The host can schedule,
// prune or replay points by sending ordinary rows against this snapshot.
inline string step_plan(Session& session, const string& id, const InputSpec& input) {
    if (input.path.empty() || input.path == "-" || input.path.ends_with(".mi") ||
        input.typed || !input.experiment.empty())
        throw Error("E_OPTION", "--step-plan requires an explicit SPICE deck path.");
    const auto& axes = session.parameter_deck(input.path, input.legacy).step_axes();
    if (axes.empty()) throw Error("E_STEP_PLAN", "No .step declarations. Use 'mirch run DECK'.");
    std::ostringstream out;
    out << std::setprecision(17) << "{\"case\":" << json(id)
        << ",\"status\":\"ok\",\"solve\":\"not_run\",\"axes\":[";
    for (size_t i=0; i<axes.size(); ++i) {
        const auto& axis = axes[i];
        if (i) out << ',';
        out << "{\"name\":" << json(axis.name)
            << ",\"kind\":\"" << (axis.temperature ? "temp" : "param")
            << "\",\"values\":[";
        for (size_t j=0; j<axis.values.size(); ++j) {
            if (j) out << ',';
            out << axis.values[j];
        }
        out << "]}";
    }
    return out.str() + "]}\n";
}

} // namespace mirch
