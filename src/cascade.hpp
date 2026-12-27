#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace mirch {

// Section k connects k-1 to k through R and shunts k to ground with C.
// A tap exposes an ordinary circuit node after that section.
struct Cascade {
    struct Tap { std::int64_t index; int node; };
    struct Edit { std::int64_t index; double r, c; };

    std::string name, origin;
    int left, right;
    std::int64_t sections;
    double r, c;
    std::vector<Tap> taps;
    std::vector<Edit> edits;
};

} // namespace mirch
