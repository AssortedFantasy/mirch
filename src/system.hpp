#pragma once

#include "types.hpp"
#include <memory>

namespace mirch {

struct Entry { int row, col; double value; };
using Entries = vector<Entry>;
// A compiled stamper keeps this identity only while the ordered coordinates
// and every marked value are unchanged. An empty mask certifies no values.
struct JacobianLayout {
    vector<unsigned char> fixed_df, fixed_dq;
};

struct CompiledCsc;
struct System {
    Vec f, q; // F(x,t) - B(t), Q(x) for F - B + dQ/dt = 0
    Entries df, dq; // triplets may contain duplicates
    std::shared_ptr<const JacobianLayout> layout;
    std::shared_ptr<CompiledCsc> csc;
};

} // namespace mirch
