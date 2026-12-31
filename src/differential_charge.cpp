#include "differential_charge.hpp"
#include "device_plan.hpp"
#include "compiled_plan.hpp"
#include "storage.hpp"
#include "node_groups.hpp"
#include "wide_float.hpp"

#include <cmath>
#include <numeric>

namespace mirch {
// Differentiate a connected charge network as a unit. A simultaneous
// fast ramp on a separate capacitor may need its full charge change.
// This prepared device plan records even zero partials, so the groups
// are invariant under bias changes, Newton trials and rejected steps.
void DifferentialCharge::group_storage(const System& accepted, const Circuit& c) {
    int size = c.size();
    NodeGroups groups(size);
    // Only a column whose *every* storage stamp is constant is affine
    // by construction. Equal numerical derivatives at two biases alone
    // would miss, for example, a nonlinear excursion between them.
    fixed_column.assign(size,1);
    if (accepted.csc && accepted.csc->pattern) {
        const auto& pat = *accepted.csc->pattern;
        vector<bool> dynamic(pat.row.size());
        for (int t : pat.dyn_q_slots) dynamic[t] = true;
        for (int j = 0; j < pat.n; ++j)
            for (int t = pat.col[j]; t < pat.col[j+1]; ++t) {
                if (dynamic[t] || pat.fixed_q_abs[t] != 0)
                    groups.join(pat.row[t],j);
                if (dynamic[t]) fixed_column[j] = 0;
            }
    } else {
        const auto* layout = accepted.layout.get();
        for (size_t k = 0; k < accepted.dq.size(); ++k) {
            const auto& e = accepted.dq[k];
            groups.join(e.row,e.col);
            if (!layout || layout->fixed_dq.empty() || !layout->fixed_dq[k])
                fixed_column[e.col] = 0;
        }
    }
    // Integrating dQ/dx dx is invalid for explicitly moving storage.
    // Exclude its entire connected charge network, but leave independent
    // capacitors eligible even when a clocked device is present elsewhere.
    vector<bool> moving(size);
    auto exclude = [&](int i) { if (i >= 0) moving[groups.find(i)] = true; };
    vector<int> pins;
    for (const auto& d : c.devices) {
        if (driven_storage(d)) {
            if (d.kind == Kind::L) exclude(d.branch);
            else { exclude(d.pin[0]); exclude(d.pin[1]); }
        }
        // A clock in F (including the input of an integrator) does
        // not by itself move Q. Inspect the charge equation separately.
        if (d.physics && physics_model_props(*d.physics->model).has_time_varying_charge) {
            resolve_physics_pins(d,pins);
            for (int i : pins) exclude(i);
        }
    }
    charge_group.resize(size);
    for (int i = 0; i < size; ++i) {
        int group = groups.find(i);
        charge_group[i] = moving[group] ? -1 : group;
    }
}

void DifferentialCharge::apply(const Circuit& c, [[maybe_unused]] const DevicePlan& plan,
                               const System& accepted, const System& sys, const Vec& x,
                               [[maybe_unused]] const Vec& state, const Vec& dx, Vec& delta_q,
                               bool second, double alpha, std::span<const double> low,
                               double negligible_charge) {
    constexpr double eps = std::numeric_limits<double>::epsilon();
    struct Row { double start = 0, end = 0, motion = 0, bias = 0; bool small = true, valid = true; };
    if (charge_group.empty()) group_storage(accepted,c);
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
    // The correction to a floating capacitor current can be smaller
    // than either product's rounding error. Retain the product tails
    // on both Jacobians when the caller provides compensated increments.
    vector<detail::ProductSum> dot;
    if (!low.empty()) dot.resize(c.size());
    bool large = false;
    for (auto s : {&accepted,&sys}) {
        for_each_dq(*s, [&](int i, int j, double v) {
            auto& r = rows[i];
            // A fast drive through fixed capacitance adds no quadrature
            // error. BDF still checks the entire connected group against
            // sampled charge, including the full linear displacement.
            if ((alpha == 0 || !fixed_column[j]) &&
                std::abs(dx[j]) > step_limit*std::max(1.,std::abs(x[j]))) {
                r.small = false;
                large = true;
            }
            if (low.empty()) (s == &accepted ? r.start : r.end) += v*dx[j];
            else {
                dot[i].product(v,dx[j]);
                dot[i].add(v*low[j]);
            }
            r.motion += std::abs(v*dx[j]);
            r.bias += std::abs(v*x[j]);
        });
        for (size_t i=0; i<dot.size(); ++i) {
            (s == &accepted ? rows[i].start : rows[i].end) = dot[i].value();
            dot[i] = {};
        }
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
        if (charge_group[i] < 0) continue;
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
        // Both endpoint charges are formed from terminal sums. On a
        // short BDF step with matching tangents, include the operand
        // scale of the other endpoint as well. Approximate it with the
        // available terminal magnitudes only on this small-motion path.
        // Keep the tangent-spread, Newton and KCL limits unchanged.
        if (alpha>0 && size_t(i)<operands.size() &&
            std::abs(r.end-r.start)<=std::min(1e-6,relative)*r.motion)
            roundoff += 64*eps*operands[i];
        // A quiet terminal can veto the whole connected network when
        // a nearly zero tangent changes by a large relative fraction.
        // Require the sampled change and both independent tangents to
        // be negligible even after scaling into the stage equations.
        // The ordinary subtraction and group checks still apply.
        const bool negligible = negligible_charge > 0 && i < c.nodes &&
            std::abs(delta_q[i]) <= negligible_charge &&
            std::abs(r.start) <= negligible_charge && std::abs(r.end) <= negligible_charge;
        if (!(r.small && std::isfinite(change) && std::isfinite(roundoff) &&
              (!second || choices[i].first) &&
              (negligible || std::abs(r.end-r.start) <= change) &&
              std::abs(delta_q[i]-average) <= roundoff))
            rows[charge_group[i]].valid = false;
    }
    for (int i = 0; i < c.size(); ++i) {
        auto& use = choices[i];
        use.current = charge_group[i] >= 0 && rows[charge_group[i]].valid;
        if (!second) use.first = use.current;
#ifdef MIRCH_BSIM4
        use.reversal = size_t(i)<left.size() && (left[i] != 0 || right[i] != 0);
#endif
        if (use.current) delta_q[i] = std::midpoint(rows[i].start,rows[i].end);
    }
}
} // namespace mirch
