#pragma once
#include "deck_source.hpp"

namespace mirch::input {

// Both .include and .lib use the spelling at the point of declaration.
// The path is relative to that source, even when another alias reaches it.
inline View reference_path(Cursor& in) {
    if (in.empty()) fail("missing include path", "E_INCLUDE");
    char quote = in.text.front();
    if (quote != '"' && quote != '\'') return in.word();
    in.text.remove_prefix(1);
    auto n = in.text.find(quote);
    if (n == View::npos) fail("unterminated include path", "E_INCLUDE");
    View target = in.text.substr(0, n);
    if (target.empty()) fail("missing include path", "E_INCLUDE");
    in.text.remove_prefix(n+1);
    return target;
}

// Locate the requested section before opening even one nested file. Keep
// the complete source for snapshot comparison and the true line offsets
// for diagnostics. Inactive bodies may belong to other simulator dialects.
inline View select_section(const File& file, const string& wanted, int& number, bool legacy) {
    View tail = file.contents, selected;
    string active;
    size_t start = 0;
    int line = 0;
    bool found = false;
    while (!tail.empty()) {
        View head = physical_line(tail);
        Line here{&file, ++line, head};
        Cursor in{legacy ? legacy_code(head) : head};
        if (in.empty() || in.eat('*')) continue;
        auto error = [&](const string& why) {
            fail(here.origin() + " " + why + file.parent, "E_LIBRARY");
        };
        if (in.text.find('\0') != View::npos) error("embedded null byte");
        string op = in.text.front() == '.' ? lower(in.word()) : "";
        if (op == ".lib") {
            // .lib FILE SECTION inside a section is a reference, not a
            // nested definition. Interpret its arguments only when active.
            if (!active.empty() && continuation(tail, line, legacy)) continue;
            if (in.empty()) error("expected a section name");
            if (in.text.front() != '\'' && in.text.front() != '"') {
                auto name = in.word();
                if (in.empty()) {
                    if (!active.empty()) error("nested section inside " + active);
                    active = lower(name);
                    if (active == wanted) {
                        if (found) error("duplicate section " + wanted);
                        found = true;
                        start = file.contents.size() - tail.size();
                        number = line;
                    }
                    continue;
                }
            }
        } else if (op == ".endl") {
            if (active.empty()) error("unmatched .endl");
            if (!in.empty()) {
                // The GF180 deck ends an unrelated .lib dio with .endl diode.
                // Its label cannot change the extent of our selected body.
                // Still reject a bad close of (or claiming) this selection.
                auto label = lower(in.name());
                if (!in.empty() || (label != active && (active == wanted || label == wanted)))
                    error("expected .endl " + active);
            }
            if (active == wanted)
                selected = View(file.contents).substr(start, head.data() - file.contents.data() - start);
            active.clear();
            continue;
        }
        if (active.empty()) {
            if (op == ".bins")
                error(".bins outside a .lib section. Move the rule inside each section that needs it, before .endl.");
            if (op == ".lib")
                error(".lib FILE SECTION outside a .lib section. Wrap the reference in .lib " + wanted +
                      " ... .endl " + wanted + " or import a flat file without selecting a section.");
            error("content outside a .lib section. Include shared declarations explicitly.");
        }
    }
    if (!active.empty()) fail(file.path + " missing .endl for " + active + file.parent, "E_LIBRARY");
    if (!found) fail(file.path + " has no .lib section " + wanted + file.parent, "E_LIBRARY");
    if (selected.empty()) fail(file.path + " empty .lib section " + wanted + file.parent, "E_LIBRARY");
    return selected;
}

} // namespace mirch::input
