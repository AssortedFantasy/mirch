#include "differential_charge.hpp"
#include "device_plan.hpp"
#include "node_groups.hpp"

#include <cmath>
#include <numeric>

namespace mirch {
// Differentiate a connected charge network as a unit. A simultaneous
// fast ramp on a separate capacitor may need its full charge change.
// This prepared device plan records even zero partials, so the groups
// are invariant under bias changes, Newton trials and rejected steps.
void DifferentialCharge::group_storage(const System& accepted, int size) {
    NodeGroups groups(size);
    if (accepted.csc && accepted.csc->pattern) {
        const auto& pat = *accepted.csc->pattern;
        vector<bool> dynamic(pat.row.size());
        for (int t : pat.dyn_q_slots) dynamic[t] = true;
        for (int j = 0; j < pat.n; ++j)
            for (int t = pat.col[j]; t < pat.col[j+1]; ++t)
                if (dynamic[t] || pat.fixed_q_abs[t] != 0)
                    groups.join(pat.row[t],j);
    } else {
        for (auto e : accepted.dq) groups.join(e.row,e.col);
    }
    charge_group.resize(size);
    for (int i = 0; i < size; ++i) charge_group[i] = groups.find(i);
}

void DifferentialCharge::apply(const Circuit& c, [[maybe_unused]] const DevicePlan& plan,
                               const System& accepted, const System& sys, const Vec& x,
                               [[maybe_unused]] const Vec& state, const Vec& dx, Vec& delta_q, bool second) {
    constexpr double eps = std::numeric_limits<double>::epsilon();
    struct Row { double start = 0, end = 0, motion = 0, bias = 0; bool small = true, valid = true; };
    if (charge_group.empty()) group_storage(accepted,c.size());
    vector<Row> rows(c.size());
    // For a short step with smooth charge, integrate the charge
    // Jacobian along dx by the trapezoid rule. Both Jacobians
    // include all terminal stamps. Never mix this quadrature on one
    // terminal with a sampled difference on another.
    const double step_limit = std::sqrt(eps);
    Vec operands;
#ifdef MIRCH_BSIM4
    plan.bsim_charge_scale(operands);
#endif
#ifdef MIRCH_OSDI
    operands.resize(c.size());
    plan.add_cmg107_charge_scale(operands, &sys);
#endif
    choices.resize(c.size());
    for (auto s : {&accepted,&sys}) {
        for_each_dq(*s, [&](int i, int j, double v) {
            auto& r = rows[i];
            if (std::abs(dx[j]) > step_limit*std::max(1.,std::abs(x[j]))) r.small = false;
            (s == &accepted ? r.start : r.end) += v*dx[j];
            r.motion += std::abs(v*dx[j]);
            r.bias += std::abs(v*x[j]);
        });
    }
#ifdef MIRCH_BSIM4
    Vec left, right;
    plan.bsim_reversal(x,state,dx,accepted,sys,left,right);
    for (size_t i = 0; i < left.size(); ++i) {
        rows[i].start += left[i];
        rows[i].end += right[i];
    }
#endif
    for (int i = 0; i < c.size(); ++i) {
        auto& r = rows[i];
        double change = std::min(1e-6,std::sqrt(.001*c.opt.rtol))*r.motion;
        double roundoff = 64*eps*(r.bias + std::abs(accepted.q[i]) + std::abs(sys.q[i]));
        // Source charge is itself a subtraction of terminal
        // charges. Use its operands only to test consistency,
        // never to enlarge a Newton or endpoint KCL allowance.
        if (size_t(i) < operands.size()) roundoff += 64*eps*operands[i];
        double average = std::midpoint(r.start,r.end);
        if (!(r.small && std::isfinite(change) && std::isfinite(roundoff) &&
              (!second || choices[i].first) &&
              std::abs(r.end-r.start) <= change &&
              std::abs(delta_q[i]-average) <= roundoff))
            rows[charge_group[i]].valid = false;
    }
    for (int i = 0; i < c.size(); ++i) {
        auto& use = choices[i];
        use.current = rows[charge_group[i]].valid;
        if (!second) use.first = use.current;
        if (use.current) delta_q[i] = std::midpoint(rows[i].start,rows[i].end);
    }
}
} // namespace mirch
