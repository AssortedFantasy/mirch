#pragma once
#include "deck_source.hpp"

namespace mirch::input {

// Split only the outer grammar. Each probe, direction, threshold and
// window is bound exactly as it would be on a standalone .measure line.
// The hierarchy pass must see both probes before it folds indexed banks.
struct Measurement {
    View name, first, target;
};

inline Measurement measurement(Cursor& in) {
    in.word();
    View name = in.name();
    Cursor probe = in;
    auto type = probe.word();
    if (type.size() != 4 || lower(type) != "trig")
        return {name, std::exchange(in.text, {}), {}};

    // "targ" is a legal node or device name. Look for the separator
    // only among the fields following the first probe's closing paren.
    auto end = probe.text.find(')');
    if (end == View::npos) fail("expected ')' after trigger probe");
    in.text = probe.text.substr(end + 1);
    while (!in.empty()) {
        size_t size = probe.text.size() - in.text.size();
        if (lower(in.word()) == "targ") {
            if (in.empty()) fail("expected a target crossing after targ", "E_MEASURE");
            return {name, probe.text.substr(0, size), std::exchange(in.text, {})};
        }
        in.require('=');
        in.word();
        in.eat(',');
    }
    fail("expected targ and a second crossing after trig", "E_MEASURE");
}

} // namespace mirch::input
