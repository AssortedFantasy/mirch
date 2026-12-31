#pragma once
#include "deck_source.hpp"
#include "query.hpp"

namespace mirch::input {

inline Metric phasor(View type) {
    if (type.size() < 2 || (type[0] != 'v' && type[0] != 'i')) return Metric::Value;
    const auto suffix = type.substr(1);
    if (suffix == "db") return Metric::Decibels;
    if (suffix == "m") return Metric::Mag;
    if (suffix == "p") return Metric::Phase;
    if (suffix == "up") return Metric::UnwrappedPhase;
    if (suffix == "r") return Metric::Real;
    if (suffix == "i") return Metric::Imag;
    return Metric::Value;
}

inline bool projection(View type) {
    return type == "db" || type == "mag" || type == "phase" ||
           type == "real" || type == "imag" || type == "unwrapped";
}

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

struct FourierRequest {
    View frequency, order;
    vector<View> probes;
};

// Preserve the actual probe spellings for the indexed-bank prepass.
inline FourierRequest fourier(Cursor& in) {
    in.word();
    FourierRequest request{};
    request.frequency = in.field_value();
    while (!in.empty()) {
        Cursor probe = in;
        auto type = lower(probe.word());
        if (request.order.empty() && request.probes.empty() && !probe.eat('(')) {
            request.order = in.field_value();
            continue;
        }
        auto begin = in.text;
        in.word();
        if (type != "v" && type != "i") fail(".four expects v(node[,ref]) or i(device)", "E_MEASURE");
        in.require('(');
        in.name();
        if (type == "v" && in.eat(',')) in.name();
        in.require(')');
        request.probes.push_back(begin.substr(0,begin.size()-in.text.size()));
        if (in.eat(',') && in.empty()) fail("expected another .four probe", "E_MEASURE");
    }
    if (request.probes.empty()) fail("expected .four FREQ [NHARM] v(out) ...", "E_MEASURE");
    return request;
}

inline Measurement measurement_header(Cursor& in, bool request) {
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
        if (!((next == "v" || next == "i" || next == "p" || phasor(next) != Metric::Value) && look.eat('(')) && next != "trig") {
            m.analysis = analysis;
            m.name = in.name();
        }
    }
    return m;
}

inline Measurement measurement(Cursor& in) {
    const bool request = in.word() == "--ask";
    auto m = measurement_header(in, request);
    if (!m.first.empty()) return m;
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
    if (mode == "find") {
        Cursor look = probe;
        auto type = lower(look.word());
        if (projection(type) && look.eat('('))
            fail("put the AC probe first, e.g. find v(out) " + type +
                 " at=1k or find vdb(out) at=1k");
    }
    Cursor fields{probe.text.substr(end + 1)};
    while (!fields.empty()) {
        size_t size = probe.text.size() - fields.text.size();
        auto field = lower(fields.word());
        if (field == (mode == "trig" ? "targ" : "when")) {
            if (fields.empty()) fail("expected a crossing probe", "E_MEASURE");
            m.first = probe.text.substr(0, size);
            m.target = fields.text;
            return m;
        }
        // A native projection, e.g. FIND v(n) phase WHEN v(n) db=0.
        if (projection(field)) continue;
        if (mode != "trig") break;
        fields.require('=');
        fields.field_value();
        fields.eat(',');
    }
    if (mode == "trig") fail("expected targ and a second crossing after trig", "E_MEASURE");
    return m;
}

} // namespace mirch::input
