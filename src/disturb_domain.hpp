#pragma once
#include "circuit.hpp"

namespace mirch {
// For each original node, either a reduced node index or an exact voltage.
struct Projection {
    vector<int> index;
    Vec fixed;
};
Projection localize(Circuit& circuit, bool generic);
}
