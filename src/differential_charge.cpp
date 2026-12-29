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
                               [[maybe_unused]] const Vec& state, const Vec& dx, Vec& delta_q,
                               bool second, double alpha) {
    constexpr double eps = std::numeric_limits<double>::epsilon();
    struct Row { double start = 0, end = 0, motion = 0, bias = 0; bool small = true, valid = true; };
    if (charge_group.empty()) group_storage(accepted,c.size());
    vector<Row> rows(c.size());
    // For a short step with smooth charge, integrate the charge
    // Jacobian along dx by the trapezoid rule. Both Jacobians
    // include all terminal stamps. Never mix this quadrature on one
    // terminal with a sampled difference on another.
    // The trapezoidal Jacobian integral has a cubic error on smooth
    // storage. Screen at its roundoff scale, then require the actual
    // terminal tests below. A square-root screen can turn off quadrature
    // while division by h still magnifies a single ulp into a large
    // displacement current.
    const double step_limit = std::cbrt(eps);
    const double relative = std::sqrt(.001*c.opt.rtol);
    const double variation = std::sqrt(2*c.opt.rtol);
    // One percent of the absolute KCL residual allowance, in coulombs.
    const double absolute = alpha>0 ? .01*(.01*1e-3*c.opt.atol)/alpha : 0;
    Vec operands;
#ifdef MIRCH_BSIM4
    plan.bsim_charge_scale(operands);
#endif
#ifdef MIRCH_OSDI
    operands.resize(c.size());
    plan.add_cmg107_charge_scale(operands, &sys);
#endif
    choices.resize(c.size());
    bool large = false;
    for (auto s : {&accepted,&sys}) {
        for_each_dq(*s, [&](int i, int j, double v) {
            auto& r = rows[i];
            if (std::abs(dx[j]) > step_limit*std::max(1.,std::abs(x[j]))) {
                r.small = false;
                large = true;
            }
            (s == &accepted ? r.start : r.end) += v*dx[j];
            r.motion += std::abs(v*dx[j]);
            r.bias += std::abs(v*x[j]);
        });
    }
    // In a floating package, all MOS pins can move together while
    // the biases that determine Q change by picovolts. A translation
    // does not enter a terminal charge whose Jacobian row sums to
    // zero. Verify both tangents, require small *relative* motion on
    // every incident voltage and retain the sampled-Q check below.
    if (alpha == 0 && large) {
        struct Shift { double sum = 0, magnitude = 0; bool valid = true; };
        vector<Shift> shift(c.nodes);
        for (auto s : {&accepted,&sys}) {
            for_each_dq(*s, [&](int i, int j, double v) {
                if (i >= c.nodes || rows[i].small) return;
                auto& t = shift[i];
                if (j >= c.nodes || std::abs(dx[j]-dx[i]) > step_limit) t.valid = false;
                t.sum += v;
                t.magnitude += std::abs(v);
            });
            for (auto& t : shift) {
                t.valid &= std::abs(t.sum) <= 32*eps*t.magnitude;
                t.sum = t.magnitude = 0;
            }
        }
        for (int i=0; i<c.nodes; ++i) rows[i].small |= shift[i].valid;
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
        double change = std::min(1e-6,relative)*r.motion;
        double roundoff = 64*eps*(r.bias + std::abs(accepted.q[i]) + std::abs(sys.q[i]));
        // Source charge is itself a subtraction of terminal
        // charges. Use its operands only to test consistency,
        // never to enlarge a Newton or endpoint KCL allowance.
        if (size_t(i) < operands.size()) roundoff += 64*eps*operands[i];
        double average = std::midpoint(r.start,r.end);
        if (alpha>0) {
            // A single tangent can veto a whole charge network. Keep
            // the allowance for changes negligible on the Newton scale.
            change = std::max(change,std::min({roundoff/64,absolute,relative*r.motion}));
            // An individual charge subtraction can lose several ulps.
            // When both the subtraction disagreement and the tangent
            // spread fit that same roundoff bound, also allow the
            // stricter relative test on the net increment. Opposing
            // terminal motions cannot enlarge this allowance.
            change = std::max(change,std::min(roundoff,relative*std::abs(average)));
            // On a resolved ramp the net displacement may dwarf the
            // absolute budget. On smooth storage the trapezoid error
            // is third order in dx. Screen the squared relative half
            // change of the tangents against half of rtol. This estimate
            // requires agreement with sampled charge to epsilon on its
            // operand scale. Cancellation in the net increment tightens
            // this screen even with large opposing terminal currents.
            if (std::abs(delta_q[i]-average) <= roundoff/64)
                change = std::max(change,variation*std::abs(average));
        }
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
