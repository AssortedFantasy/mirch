#pragma once

#include "csc.hpp"
#include "system.hpp"
#include <span>

namespace mirch {
struct Circuit;
class DevicePlan;

template<class Fn>
void for_each_dq(const System& s, Fn&& fn) {
    if (s.csc && s.csc->pattern) {
        const auto& pat = *s.csc->pattern;
        const auto& vals = s.csc->dq_val;
        for (int j = 0; j < pat.n; ++j)
            for (int t = pat.col[j]; t < pat.col[j + 1]; ++t)
                if (vals[t] != 0.0) fn(pat.row[t], j, vals[t]);
    } else {
        for (auto e : s.dq) fn(e.row, e.col, e.value);
    }
}

// A charge network shares one decision. The second SDIRK stage also
// requires a successful check on the first stage of the same step.
class DifferentialCharge {
    struct Choice { bool first, current, reversal = false; };
    vector<Choice> choices;
    vector<int> charge_group;
    vector<unsigned char> fixed_column;
    void group_storage(const System&, const Circuit&);
public:
    void clear() { choices.clear(); }
    bool empty() const { return choices.empty(); }
    bool operator()(int i) const { return !empty() && choices[i].current; }
    bool reversal(int i) const { return !empty() && choices[i].current && choices[i].reversal; }
    void apply(const Circuit&, const DevicePlan&, const System& accepted, const System& trial,
               const Vec& x, const Vec& state, const Vec& dx, Vec& delta_q,
               bool second = false, double alpha = 0, std::span<const double> low = {},
               double negligible_charge = 0);
};
} // namespace mirch
