#pragma once

#include "frontend.hpp"
#include "simulate.hpp"

namespace mirch {

// Collect just the fingerprints while the parser owns the exact input bytes.
// Construct one per request, and publish only after an entire binding succeeds.
class RunRecord {
    vector<string> files;
public:
    void observe(InputSpec&);
    string inputs() const;
    string encode(const InputSpec&, const BoundCase&, const Request&, const string& module,
                  const vector<string>& race_names,
                  const vector<string>& analysis = {}) const;
};

#ifdef MIRCH_OSDI
string load_recorded_modules(const vector<string>& paths);
string load_recorded_module(const string& path, const string& expected = {});
#endif
} // namespace mirch
