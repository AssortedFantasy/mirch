#pragma once
#include "input_files.hpp"

#include "circuit.hpp"

namespace mirch {

// Observe the actual (possibly overridden) value before the binder discards
// its environment. This also works for indirect and unpatchable inputs.
struct ParameterProbe {
    string name;
    double value = 0;
};

struct StepAxis {
    string name;
    bool temperature;
    vector<double> values;
};

struct ParamSite {
    size_t index;
    string suffix;
};

// Read once, retain source buffers and re-elaborate them under new overrides.
// A batch must verify unchanged() before using a retained deck for a new case.
class PreparedDeck {
    struct Data;
    std::unique_ptr<Data> data;
public:
    explicit PreparedDeck(const string& path, bool legacy = false);
    ~PreparedDeck();
    void visit_sources(const InputVisitor&) const;
    bool unchanged() const;
    bool conditional() const;
    const vector<StepAxis>& step_axes() const;
    void ask(const vector<string>& bodies); // append measurement bodies before the first bind
    // Each bind invalidates the previous Circuit, including on error.
    // Extra requests belong to just this binding, after the permanent queries.
    Circuit& bind(const Overrides&, const vector<string>& extra = {}, ParameterProbe* = nullptr);
    // Replace only this binding's extra queries. On false no queries
    // change and the caller must rebind with the requested observations.
    bool replace_requests(const vector<string>& extra);
    // True after a successful bind only if direct device-field substitutions
    // cannot change bin selection or require replica scaling.
    bool patchable() const;
    // The exclusive literal parameter supplying .ac freq, or empty.
    const string& frequency_parameter() const;
    // Complete, unshadowed direct uses in the last binding, or nullptr if
    // any use requires elaboration. The returned pointer expires at bind().
    const vector<ParamSite>* sites(const string& lower_name) const;
    int device_index(const string& name) const; // -1 if absent or unbound
};

double parse_literal(const string& value, bool legacy);

} // namespace mirch
