#pragma once

#include "types.hpp"
#include <cstdint>
#include <memory>

namespace mirch {

// Immutable CSC sparsity structure and pre-summed constant Jacobian bases shared
// directly between CompiledPlan (device scatter) and Linear (sparse/dense LU).
struct CscPattern {
    int n = 0;
    std::vector<int> col;            // size n+1
    std::vector<int> row;            // size nnz
    struct Fixed { int row, col, slot; };
    std::vector<Fixed> constraints;
    struct Product { int col, slot; };
    std::vector<Product> products;
    std::vector<int> starts;         // size n+1
    struct Target { int slot, col; };
    std::vector<Target> dynamic;     // slots touched by any dynamic dF or dQ
    std::vector<Target> scaled;      // slots with fixed dQ only (refresh on alpha change)

    std::vector<double> fixed_f;     // pre-summed constant dF/dx per CSC slot
    std::vector<double> fixed_q;     // pre-summed constant dQ/dx per CSC slot
    std::vector<double> fixed_f_abs; // sum |constant dF/dx| per CSC slot
    std::vector<double> fixed_q_abs; // sum |constant dQ/dx| per CSC slot

    std::vector<int> dyn_f_slots;    // slots reset to fixed_f before dynamic scatter
    std::vector<int> dyn_q_slots;    // slots reset to fixed_q before dynamic scatter
    std::vector<uint8_t> slot_high_mult; // 1 if slot gets >=3 contributions (compensated add)
    bool has_high_mult = false;

    int find_slot(int r, int c) const;
};

struct CompiledCsc {
    std::shared_ptr<const CscPattern> pattern;
    Vec df_val, dq_val;
    Vec df_abs, dq_abs;
};

} // namespace mirch
