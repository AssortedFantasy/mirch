#pragma once
#include "deck_source.hpp"
#include <unordered_set>

namespace mirch::input {

// The ordinary hierarchy resolver sees the original actual at every
// terminal *before* it is separated. A stale node, path or cell must
// never turn into a plausible extraction of a different circuit.
class Stitch {
    struct Terminal {
        Line line;
        string formal, expected, replacement, cell;
        bool found=false;
    };
    struct Bundle {
        Line line;
        string instance, model;
        Map<string> pins;
    };
    vector<Bundle> bundles;
    Map<size_t> calls;
    Map<vector<Terminal>> targets;
    Map<bool> original; // true at a testbench port
    Map<string> anchor;
    struct Use { bool wire=false, cell=false; };
    Map<Use> used;
public:
    Stitch(const vector<Line>& lines,const std::unordered_set<string>& roots,
           const std::unordered_set<string>& globals);
    vector<Line> instances(std::deque<string>& generated) const;
    void connect(View path,View cell,const Map<size_t>& ports,vector<string>& nets);
    string terminal(string node,View path);
    void finish() const;
};
} // namespace mirch::input
