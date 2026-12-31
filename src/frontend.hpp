#pragma once
#include "mi.hpp"
#include "prepared.hpp"

#include <cstdint>
#include <unordered_map>

namespace mirch {
class Session;

// One requested binding. Keep solver strategy and tool-specific controls
// outside this value. Copy shared stream options before adding a row.
struct InputSpec {
    string path, experiment;
    bool typed = false, legacy = false;
    InputVisitor visit; // optional source inspection during binding
    Overrides overrides;
    vector<string> asks;
    std::optional<std::uint64_t> seed;

    string sampling;
    void set_sampling(std::string_view);
    void set_seed(std::string_view);

    // Consume a common option at i (including its operand), or return false.
    bool option(int argc, char** argv, int& i);
    void argument(const string&); // path, then name=value
};

// Owns its design unless borrowing a Session binding. In that case
// both case and references expire on the next request or discard.
class BoundCase {
    Session* session_;
    bool legacy_;
    std::unique_ptr<mi::Design> owned_;
    mi::Design* design_ = nullptr;
    Circuit native_;
    // Native parameter differentiation needs a frozen source after the
    // nominal circuit has been prepared and recorded.
    std::unique_ptr<PreparedDeck> retained_;
    PreparedDeck* rebind_ = nullptr;
    ParameterProbe parameter_;
    Circuit* borrowed_ = nullptr;
    // Native decks do not carry name maps after binding. Build them only
    // on demand, so long watch lists and per-device edits stay linear.
    mutable std::unordered_map<string,int> nodes_, devices_;
public:
    explicit BoundCase(const InputSpec&, Session* = nullptr, const string& wrt = {});
    Circuit& circuit();
    const Circuit& circuit() const;
    PreparedDeck* parameter_deck() const { return rebind_; }
    const ParameterProbe& parameter() const { return parameter_; }
    bool typed() const { return design_ != nullptr; }
    const mi::Design* design() const { return design_; }

    // Explicit preparation permits analysis-specific validation first.
    void prepare_models();
    void require_primitive(const string& tool) const;
    // Restrict a single-output analysis to its explicitly requested probe.
    void select_one(const string& tool, const std::optional<string>& name);

    // Indices refer to the unreduced circuit. Resolve terminal aliases in
    // checked designs. Absent names throw, including in the native dialect.
    string key(const string& name) const;
    int node(const string& name) const; // ground = -1
    int device(const string& name) const;
    int observation(const string& name) const;
    double quantity(const string& literal, mi::Dimension, std::string_view label) const;
};
} // namespace mirch
