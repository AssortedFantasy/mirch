#pragma once
#include "deck_source.hpp"
#include "query.hpp"

namespace mirch::input {

inline Metric reduction(View mode) {
    if (mode == "min") return Metric::Min;
    if (mode == "max") return Metric::Max;
    if (mode == "integ" || mode == "integral") return Metric::Integral;
    if (mode == "avg") return Metric::Avg;
    if (mode == "rms") return Metric::Rms;
    if (mode == "pp") return Metric::PeakToPeak;
    if (mode == "deriv") return Metric::Deriv;
    return Metric::Value;
}

inline bool analysis_name(View name) {
    return name == "tran" || name == "ac" || name == "dc" || name == "op" || name == "hb";
}

// Split only the outer grammar. The hierarchy pass must see both probes
// before it folds indexed banks, including an otherwise unobserved trigger.
struct Measurement {
    View name, first, target;
    string mode, analysis;
};

inline Measurement measurement(Cursor& in) {
    const bool request = in.word() == "--ask";
    in.empty(); // Skip whitespace before the result name or probe.
    auto body = in.text;
    Measurement m{};
    m.name = in.name();
    if (request && in.eat('(')) {
        // An unnamed probe starts with a call. Keep its full spelling
        // (including time or reduction) as a stable result key on edits.
        m.name = m.first = body.substr(0, body.find_last_not_of(" \t") + 1);
        in.text = {};
        return m;
    }
    auto analysis = lower(m.name);
    if (analysis_name(analysis)) {
        // 'tran' remains a legal result name in '.measure tran v(n) ...'.
        Cursor look = in;
        auto next = lower(look.word());
        if (!((next == "v" || next == "i" || next == "p") && look.eat('(')) && next != "trig") {
            m.analysis = analysis;
            m.name = in.name();
        }
    }
    Cursor probe = in;
    auto mode = lower(probe.word());
    if (mode != "trig" && mode != "find" && mode != "when" && reduction(mode) == Metric::Value) {
        m.first = std::exchange(in.text, {});
        return m;
    }
    m.mode = mode;
    m.first = probe.text;
    in.text = {};
    if (mode != "trig" && mode != "find" && mode != "deriv") return m;

    // 'targ' and 'when' are also legal node and device names.
    auto end = probe.text.find(')');
    if (end == View::npos) fail("expected ')' after measurement probe");
    Cursor fields{probe.text.substr(end + 1)};
    while (!fields.empty()) {
        size_t size = probe.text.size() - fields.text.size();
        if (lower(fields.word()) == (mode == "trig" ? "targ" : "when")) {
            if (fields.empty()) fail("expected a crossing probe", "E_MEASURE");
            m.first = probe.text.substr(0, size);
            m.target = fields.text;
            return m;
        }
        if (mode != "trig") break;
        fields.require('=');
        fields.field_value();
        fields.eat(',');
    }
    if (mode == "trig") fail("expected targ and a second crossing after trig", "E_MEASURE");
    return m;
}

} // namespace mirch::input
