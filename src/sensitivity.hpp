#pragma once

#include "circuit.hpp"
#include "result.hpp"
#include "stats.hpp"
#include "experiment_links.hpp"

namespace mirch {
struct Sensitivity {
    vector<string> parameters;
    Vec nominal;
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
};

Sensitivity sensitivity(const Circuit&, bool directed = false, bool compact_geometry = false,
                        const ExperimentLinks* links = nullptr, const CheckedEdit* edit = nullptr,
                        bool delvto = false);
} // namespace mirch
