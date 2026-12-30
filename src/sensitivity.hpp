#pragma once
#include <optional>

#include "circuit.hpp"
#include "result.hpp"
#include "stats.hpp"
#include "experiment_links.hpp"

namespace mirch {
struct Sensitivity {
    vector<string> parameters;
    Vec nominal;
    vector<string> numerical_geometry;
    std::map<string,string> refused_geometry;
    void remove_refused();

    Results values;
    vector<Vec> gradients; // [query][parameter], SI derivative, empty for undefined events
    Vec freq_gradients;    // [query], SI derivative d(value)/d(freq) for AC, NaN if undefined
    // With direct checked field references, gradients follows their
    // experiment expressions. Keep the original physical partials too.
    vector<Vec> fixed_gradients;
    ExperimentLinks links;
    bool checked = false;
    CheckedEdit edit;
    // Absolute stencil discrepancies can add when a shared edit makes
    // nominally large compact-device contributions cancel.
    vector<long double> compact_error;
    long double fractional_gain = 0;
    void check_projection(size_t result, const string& observation) const;
    Stats forward, reverse;
    size_t records = 0;
    size_t line_runs = 0; // nominal and all perturbations for exact PWL line solves
};

// Default to available geometry. An explicit true requires every requested
// compact stencil and false skips them. Named edits always require all paths.
Sensitivity sensitivity(const Circuit&, bool directed = false, std::optional<bool> compact_geometry = {},
                        const ExperimentLinks* links = nullptr, const CheckedEdit* edit = nullptr,
                        bool delvto = false);
} // namespace mirch
