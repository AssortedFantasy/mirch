#pragma once

#include "error.hpp"
#include "simulate.hpp"

#include <iosfwd>

namespace mirch {
namespace mi { struct Design; }
string json(const string&);
string json_error(const Error&);
bool json_requested(int argc, char** argv);
void cli_error(const Error&, bool machine, bool solving = false,
               const string& prefix = {}, const string& id = {});
void write_results(std::ostream&, const Circuit&, const Results&, const vector<string>& methods = {});
void write_dc_axis(const Circuit&, std::ostream&);
void write_dc_stats(const Circuit&, std::ostream&, const Stats&);
int outline_cli(int argc, char** argv);
void inspect_prebias(const Circuit&, std::ostream&, const Stats* = nullptr);
string engineering(double x, const string& unit, int digits = 7);
// Start an object with analysis controls and observations. Caller closes it.
void inspect_experiment(const Circuit&, std::ostream&, const mi::Design*);
void record_model_bindings(const Circuit&, std::ostream&);
void report_model_compatibility(const Circuit&, std::ostream&, bool human);
void inspect(const Circuit&, std::ostream&, const mi::Design*, const string& record = {},
             const string& id = {}, bool experiment_only = false, const string& item = {});
bool describe_binding(const mi::Design&, const string&);
void show(const Circuit&, const Results&, const RunStats&, double elapsed, const vector<string>& asks, bool typed);
void explain(const Circuit&, const RunStats&, const Request&, std::ostream&);
void describe_item(const Circuit&, const string&, bool typed);
} // namespace mirch
