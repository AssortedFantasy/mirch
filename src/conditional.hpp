#pragma once
#include "deck_source.hpp"

namespace mirch::input {

// Validate the delimiters when loading each file, even in unused cells.
// Replay the same transitions with the instance's parameter environment
// when binding. Only a reachable test may resolve names or draw a sample.
class Branches {
    struct Frame {
        Line start;
        int scope;
        bool parent, matched = false, fallback = false;
    };
    vector<Frame> stack;
    bool enabled = true;

    [[noreturn]] static void error(const string& message) {
        fail(message, "E_CONDITIONAL");
    }

public:
    bool active() const { return enabled; }
    bool open() const { return !stack.empty(); }
    bool inside(int scope) const { return open() && stack.back().scope == scope; }

    static bool directive(View key) {
        return key == ".if" || key == ".elseif" || key == ".else" || key == ".endif";
    }

    void advance(Line line, const string& key, Cursor& in, int scope, auto evaluate) {
        if (key == ".if") {
            if (stack.size() == 64) error(".if nesting exceeds 64 levels");
            stack.push_back({line, scope, enabled});
        } else if (!inside(scope)) {
            error("unmatched " + key + " in this file and scope");
        }
        auto& frame = stack.back();
        if (key == ".endif") {
            if (!in.empty()) error("unexpected text after .endif");
            enabled = frame.parent;
            stack.pop_back();
            return;
        }
        if (frame.fallback) error(key + " after .else");
        enabled = frame.parent && !frame.matched;
        if (key == ".else") {
            if (!in.empty()) error("unexpected text after .else");
            frame.fallback = true;
        } else {
            if (in.empty()) error("missing condition after " + key);
            auto expr = in.text.substr(0, in.text.find_last_not_of(" \t\r") + 1);
            in.text = {};
            enabled = enabled && evaluate(expr) != 0;
        }
        frame.matched |= enabled;
    }

    void finish() const {
        if (open()) {
            auto& line = stack.back().start;
            error(line.origin() + " missing .endif" + line.file->parent);
        }
    }
};

} // namespace mirch::input
