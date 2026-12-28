#pragma once
#include "circuit.hpp"

namespace mirch {
struct System;
struct Stats;

// Candidates only. The temporary DC solve must prove strict cutoff
// again on the unmodified network before selecting any charges.
vector<int> stack_candidates(const Circuit&, const Vec&);
const Device* outside_cutoff(const Circuit&, const Vec&, const vector<int>& free);

// Only after proving independent cutoff coordinates and linear storage.
void neutral_stack_start(const Circuit&, Vec&, const vector<int>& free, const System&, Stats&);

// Only unobserved, storage-free series pairs qualify. Rebalance each
// midpoint at the current trial before evaluating the physical device laws.
class AlgebraicStacks {
    struct Pair { int node; const Device *a, *b; };
    vector<Pair> pairs;
public:
    AlgebraicStacks(const Circuit&, const vector<int>& nodes);
    void project(Vec&) const;
};
}
