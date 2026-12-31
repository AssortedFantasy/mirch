#include "transient_feedback.hpp"
#include "feedback_graph.hpp"
#include "behavior_events.hpp"
#include "prescribed_bridge.hpp"
#include "bipolar.hpp"
#include "compiled_plan.hpp"
#include "device_plan.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace mirch::sdirk {

bool nonlinear_storage(const Device& d) {
    if (d.kind == Kind::NMOS || d.kind == Kind::PMOS) return d.model.level != 1;
    if (d.kind != Kind::NPN && d.kind != Kind::PNP) return false;
    return d.model.bipolar->stores_charge();
}

Feedback::Feedback(const Circuit& circuit, bool linear_charge, bool sample_integrals, bool integrals)
    : c(circuit) {
    if (prescribed_bridge(c)) return;
    locate_controls(integrals && linear_charge);
    if (!active()) return;
    if (!drivers.empty()) drive.resize(c.nodes);
    if (!linear_charge) {
        for (const auto& d : c.devices)
            if (d.model.level == 54 || d.model.uses_osdi()) compact_pins.push_back(d.pin);
        if (!compact_pins.empty()) {
            port_motion.resize(c.nodes);
            port_bias.resize(c.nodes);
        }
    }
    if (!linear_charge && sample_integrals) {
        for (const auto& q : c.queries)
            if (q.current && q.index >= c.nodes && q.negative < 0 && q.metric == Metric::Integral)
                sampled_charge.push_back(&q);
    }
}

// Locate gates and controlled sources participating in a feedback path.
// A voltage imposed by an independent ideal source cannot transmit feedback
// from a load to its driver. Remove such nodes before finding cycles.
void Feedback::locate_controls(bool integrals) {
    // A clamped terminal can still transmit feedback via its source
    // current. Keep sensed sources in the graph, including a branch
    // vertex for the actual F/H input. Unsensed rails stay fixed.
    auto reads_current = [](const Device& d) {
        return d.control >= 0 && ((d.kind != Kind::F && d.kind != Kind::H) || d.value != 0);
    };
    vector<bool> sensed;
    for (const auto& d : c.devices) if (reads_current(d)) {
        if (sensed.empty()) sensed.resize(c.size());
        sensed[d.control] = true;
    }
    for (const auto& d : c.devices) if (d.physics)
        for (auto entry : d.physics->current_inputs) {
            if (sensed.empty()) sensed.resize(c.size());
            sensed[entry.second] = true;
        }
    int vertices = sensed.empty() ? c.nodes : c.size();
    vector<vector<int>> adj(vertices);
    vector<int> stack;
    vector<bool> fixed(vertices);
    auto mark = [&](int p) {
        if (p >= 0 && !fixed[p]) { stack.push_back(p); fixed[p] = true; }
    };
    for (const auto& d : c.devices) if (d.kind == Kind::V) {
        if (!sensed.empty() && sensed[d.branch]) continue;
        int p = d.pin[0], n = d.pin[1];
        if (p < 0 || n < 0) mark(std::max(p,n));
        else { adj[p].push_back(n); adj[n].push_back(p); }
    }
    while (!stack.empty()) {
        int p = stack.back();
        stack.pop_back();
        for (int n : adj[p]) mark(n);
        adj[p].clear();
    }
    auto variable = [&](int i) { return i >= 0 && !fixed[i]; };
    auto edge = [&](int i, int j) {
        if (variable(i) && variable(j)) adj[i].push_back(j);
    };
    auto conduct = [&](int i, int j) { edge(i,j); edge(j,i); };
    for (const auto& d : c.devices) {
        auto [p,n,u,v] = d.pin;
        switch (d.kind) {
        case Kind::F: case Kind::H:
            if (d.kind == Kind::H) conduct(p,n);
            if (reads_current(d)) { edge(d.control,p); edge(d.control,n); }
            break;
        case Kind::G: case Kind::E:
            if (d.kind == Kind::E) conduct(p,n);
            // A swept zero gain leaves E as a short and G open.
            // Neither transmits motion from the nominal sense pins.
            if (d.value != 0) { edge(u,p); edge(u,n); edge(v,p); edge(v,n); }
            break;
        case Kind::NPN: case Kind::PNP:
            conduct(p,n); conduct(p,u); conduct(n,u);
            if (d.model.bipolar->iss || d.model.bipolar->cjs)
                conduct(d.model.bipolar->subs > 0 ? p : n,v);
            break;
        case Kind::NMOS: case Kind::PMOS: {
            conduct(p,u);
            edge(n,p); edge(n,u);
            if (d.model.level != 1 || d.model.gamma != 0) { edge(v,p); edge(v,u); }
            // Intrinsic charge coupling alone must not classify an
            // entire feed-forward chain as regenerative. The compact
            // evaluator declares whether a static gate path exists.
            // Keep the conservative reverse edges on unknown devices.
            bool gate_path = d.model.level != 1 && d.model.level != 2;
#ifdef MIRCH_BSIM4
            if (d.model.level == 54) gate_path = d.bsim_gate_current;
#endif
#ifdef MIRCH_OSDI
            if (d.model.uses_osdi()) gate_path = osdi_gate_current(d);
#endif
            if (gate_path || d.model.cgd) edge(p,n);
            if (gate_path || d.model.cgs) edge(u,n);
            if (d.model.level != 1 && d.model.level != 2) { edge(p,v); edge(u,v); }
            break;
        }
#ifdef MIRCH_OSDI
        case Kind::OSDI:
            for (int a : d.osdi_binding->pins)
                for (int b : d.osdi_binding->pins) edge(a,b);
            break;
#endif
        case Kind::Physics: {
            if (d.physics && d.physics->model) {
                const auto& props = physics_model_props(*d.physics->model);
                std::vector<int> pins = d.physics->resolved_pins;
                if (pins.empty()) resolve_physics_pins(d, pins);
                // A branch current is outside the voltage graph. Project
                // the two-terminal inductor onto its conductance path.
                if (d.physics->model->num_branches()) conduct(p,n);
                // Voltage source equations occupy a branch row. Even a
                // locally flat clamp can transmit feedback after a crossing.
                if (d.physics->behavior)
                    for (int j=2; j<d.physics->model->num_external_ports(); ++j) {
                        edge(pins[j],p);
                        edge(pins[j],n);
                    }
                for (auto [r, col] : props.df_sparsity)
                    if (pins.at(col) < c.nodes && pins.at(r) < c.nodes)
                        edge(pins[col], pins[r]);
            }
            break;
        }
        case Kind::K: {
            auto [a,b] = d.windings;
            for (int i : c.devices[a].pin) for (int j : c.devices[b].pin) conduct(i,j);
            break;
        }
        case Kind::V:
            if (!sensed.empty() && sensed[d.branch]) {
                conduct(p,d.branch); conduct(n,d.branch);
            }
            break;
        case Kind::I: break;
        default: conduct(p,n); break;
        }
    }

    auto order = feedback_components(adj);
    auto same = [&](int a, int b) { return variable(a) && variable(b) && order[a] == order[b]; };
    auto guard = [&](int a, int b, bool transistor, bool stored = false, int gate = -1,
                     std::pair<int,int> companion = {-1,-1}) {
        if (a != b) probes.emplace_back(std::max(a,b), std::min(a,b), transistor, stored, gate, companion);
    };
    // A steep limiter driven only by a clock and integral states can
    // have arbitrarily large relative curvature at turn-on. Its output
    // has no independent growing mode. Guard the integral increments
    // and the inputs to their rates. Keep controls on algebraic cycles.
    if (integrals && std::ranges::all_of(c.devices,[](const Device& d) {
            if (d.kind==Kind::R || d.kind==Kind::V || d.kind==Kind::I || d.kind==Kind::C)
                return true;
            if (d.kind==Kind::NMOS || d.kind==Kind::PMOS) return d.model.level==1;
            if (!d.physics || !d.physics->behavior || d.physics->reads_time ||
                !d.physics->current_inputs.empty()) return false;
            auto law = d.physics->model->build.target<BehaviorLaw>();
            return law && !law->dynamic_condition &&
                   !std::ranges::any_of(law->states,&BehaviorLaw::State::differentiate);
        })) {
        vector<const Device*> pending;
        for (const auto& d : c.devices) if (d.physics && d.physics->behavior && d.branch>=0) {
            int output = std::max(d.pin[0],d.pin[1]);
            if (std::min(d.pin[0],d.pin[1])>=0 || output<0) continue;
            for (int i=2; i<d.physics->model->num_external_ports(); ++i)
                if (same(d.physics->resolved_pins[i],output)) {
                    pending.push_back(&d);
                    break;
                }
        }
        auto known = [&](int i) { return i<0 || fixed[i] || (!derived.empty() && derived[i]); };
        while (!pending.empty()) {
            auto count = pending.size();
            std::erase_if(pending,[&](const Device* d) {
                if (!BehaviorSlope::constrained(*d,[&](int p,int n){ return known(p) && known(n); }))
                    return false;
                if (derived.empty()) derived.resize(c.size());
                derived[std::max(d->pin[0],d->pin[1])] = true;
                derived[d->branch] = true;
                for (int i=0; i<d->physics_count; ++i)
                    probes.emplace_back(d->physics_start+i,-1,false,false).integral = true;
                return true;
            });
            if (pending.size()==count) break;
        }
    }
    for (const auto& d : c.devices) {
        auto [p,n,u,v] = d.pin;
        if (reads_current(d) && (same(d.control,p) || same(d.control,n)))
            guard(d.control,-1,false);
        if ((d.kind == Kind::G || d.kind == Kind::E) && d.value != 0 &&
            (same(u,p) || same(u,n) || same(v,p) || same(v,n))) {
            guard(u,v,false);
            if (d.kind == Kind::E) coupled.push_back(&d);
        }
        if (d.physics && d.physics->behavior)
            for (int j=2; j<d.physics->model->num_external_ports(); ++j) {
                int control = d.physics->resolved_pins.at(j);
                if (!derived.empty() && control>=0 && derived[control]) continue;
                if (same(control,p) || same(control,n)) guard(control,-1,false);
            }
        bool transistor = d.kind == Kind::NMOS || d.kind == Kind::PMOS ||
                          d.kind == Kind::NPN || d.kind == Kind::PNP;
        if (transistor && (same(n,p) || same(n,u))) {
            int gate = d.model.level == 54 || d.model.uses_osdi() ? n : -1;
            auto channel = d.pin;
#ifdef MIRCH_BSIM4
            // Connectivity and shared-gate history belong to the external
            // pins. Measure regeneration at the channel itself. A rounded
            // correction across a series contact can persist as h -> 0.
            if (d.model.level == 54) channel = bsim_intrinsic_pins(d);
#endif
            // Both junctions contribute to Qb. Only share motion within
            // one device, and only when both junctions store charge.
            if (auto m = d.model.bipolar.get(); m && (m->cje || m->tf) && (m->cjc || m->tr)) {
                guard(n,p,true,true,-1,{n,u});
                guard(n,u,true,true,-1,{n,p});
                continue;
            }
            guard(channel[1],channel[0],true,nonlinear_storage(d),gate);
            guard(channel[1],channel[2],true,nonlinear_storage(d),gate);
        }
    }
    std::sort(probes.begin(), probes.end());
    probes.erase(std::unique(probes.begin(), probes.end()), probes.end());
    // A winding voltage is a flux derivative. Even a smooth reversal
    // can make the first-difference test demand a vanishing step. Use
    // the same guarded curvature history as on transistor controls.
    if (!probes.empty()) for (const auto& d : c.devices) if (d.kind == Kind::L) {
        int p = std::max(d.pin[0],d.pin[1]), n = std::min(d.pin[0],d.pin[1]);
        auto it = std::lower_bound(probes.begin(), probes.end(), Control{p,n,false,false});
        if (it != probes.end() && it->p == p && it->n == n && !it->transistor)
            it->winding = true;
    }
    // A control pair may include one or both terminals of a
    // controlled voltage source. Its attainable precision then
    // depends on the input common mode, even for a grounded output.
    if (!coupled.empty()) coupled_bias.resize(c.nodes);
    // Keep a local drive scale for a response starting quadratically
    // at a voltage ramp. A remote source or shared ideal rail must not
    // conceal regeneration in a quiet part of the circuit.
    if (std::any_of(probes.begin(), probes.end(), [](const Control& p) { return p.transistor; })) {
        // The SCC traversal consumed every edge of adj.
        for (const auto& d : c.devices) {
            if (d.kind != Kind::V || d.source.wave == Wave::DC) continue;
            for (int j : d.pin) if (j >= 0) adj[j].push_back(d.branch);
        }
        for (const auto& d : c.devices) {
            for (int j : d.pin) if (j >= 0) for (int k : adj[j])
                for (int i : d.pin) if (variable(i) && i != j) drivers.emplace_back(i,k);
        }
        std::sort(drivers.begin(), drivers.end());
        drivers.erase(std::unique(drivers.begin(), drivers.end()), drivers.end());
    }
}

vector<bool> Feedback::controllers() const {
    vector<bool> controller(c.size());
    for (const auto& probe : probes) if (!probe.transistor) {
        if (probe.p >= 0) controller[probe.p] = true;
        if (probe.n >= 0) controller[probe.n] = true;
    }
    return controller;
}

const Device* Feedback::limiting_vcvs(double error) const {
    if (limiting_error != error) return nullptr;
    for (auto d : coupled)
        if (std::max(d->pin[2],d->pin[3]) == limiting_p &&
            std::min(d->pin[2],d->pin[3]) == limiting_n) return d;
    return nullptr;
}

double Feedback::check(const Trial& trial, double error) {
    limiting_error = 0;
    const auto& [t,end,x,first,last,forcing,nonlinear] = trial;
    constexpr double eps = std::numeric_limits<double>::epsilon();
    for (auto [i,k] : drivers) drive[i] = 0;
    for (auto [i,k] : drivers) drive[i] = std::max(drive[i], std::abs(forcing[k]));
    // Use terminal differences here too. A gate near ground can
    // share charge with a port at full supply. Translation of the
    // entire device adds no gate bias.
    std::fill(port_bias.begin(), port_bias.end(), 0);
    for (auto [d,g,s,b] : compact_pins) if (g >= 0) {
        double gate = x[g];
        port_bias[g] = std::max({port_bias[g], std::abs(gate-get(x,d)),
                                 std::abs(gate-get(x,s)), std::abs(gate-get(x,b))});
    }
    if (!coupled.empty()) {
        std::fill(coupled_bias.begin(),coupled_bias.end(),0);
        for (auto d : coupled) {
            auto [p,n,u,v] = d->pin;
            double input = std::abs(get(x,u)) + std::abs(get(x,v)) +
                           std::abs(get(last,u)) + std::abs(get(last,v));
            for (int i : {p,n}) if (i >= 0)
                coupled_bias[i] = std::max(coupled_bias[i], std::abs(d->value)*input);
        }
    }
    // An L-stable step can damp even an unstable differential signal.
    // Check increments of the actual control voltage. A common ramp can
    // hide the entire excursion from independent per-node error checks.
    const double relative = probes.empty() ? 0 : 0.2 * std::sqrt(c.opt.rtol);
    // For a real growing mode z = lambda*h, D = a - gamma*b
    // satisfies |D/b| = (factor/8)*z/(1 - gamma^2*z) below the
    // stage pole. Translate the same relative limit to the change
    // in D/h^2 between accepted and trial intervals. This stays
    // well scaled when a quadratic response starts from rest.
    double growth_limit = 0;
    const double r = prior_h ? (end - t)/prior_h : 0;
    // Limit history rescaling in both directions to the controller's
    // maximum step growth. A distant previous sample need not be smooth.
    if (r >= 0.2 && r <= 5 && relative < gamma) {
        double z = relative / (factor/8 + gamma*gamma*relative);
        double base = (1 - 2*gamma)/r;
        // 1 - r^2 Dprev/D = 1 - (1 - gamma*z)^2/(1 + base*z).
        growth_limit = z * (base + 2*gamma - gamma*gamma*z) / (1 + base*z);
    }
    // For a requested branch integral, compare trapezoidal and SDIRK
    // mean current over each overlapping step. Their difference is
    // (1-gamma)*D. A terminal charge allowance can hide this discrepancy
    // in the ordinary current test. Require the current budget itself
    // before using curvature history to take a larger step.
    double integral_error = 0;
    if (growth_limit > 0) {
        for (const Query* q : sampled_charge) if (q->to > t && q->from < end) {
            int i = q->index;
            double tol = tolerance(c,i,std::max(std::abs(x[i]), std::abs(x[i]+last[i])));
            double change = (1-gamma)*std::abs(first[i]-gamma*last[i]);
            integral_error = std::max(integral_error, change/tol);
        }
    }
    for (const auto& [p,n,transistor,stored,gate,companion,motion_other,swing,mean_h,prior,rate,winding,integral] : probes) {
        double a = get(first,p) - get(first,n);
        double b = get(last,p) - get(last,n);
        // For a stable real pole gamma <= a/b <= 1. MOS terminals
        // also have a nonlinear chord check. In mixed networks keep
        // the unconditional G/E check for nonlinear feedback paths.
        bool decay = b >= 0 ? a >= gamma*b && a <= b : a <= gamma*b && a >= b;
        if (decay && (transistor || !nonlinear)) continue;
        double excursion = std::max(std::abs(a), std::abs(b));
        double roundoff = std::abs(get(x,p)) + std::abs(get(x,n)) +
                          std::abs(get(last,p)) + std::abs(get(last,n));
        double absolute = tolerance(c,p,0);
        // The algebraic limit of decay is a == b. Both stages can
        // correct the same DC residual, with the second changing the
        // last bits of the rounded terminal voltages. Test this endpoint
        // with its own roundoff bound, never by relaxing a growing slope.
        if (t == 0 && transistor && !stored && excursion <= absolute && std::abs(a-b) <= 8*eps*roundoff)
            continue;
        double limit = relative * excursion +
                       32 * eps * roundoff + 0.02 * c.opt.rtol * absolute;
        if (!transistor) {
            // A controlled voltage can itself be a derivative, e.g.
            // the drop across a coupled winding. Near an extremum its
            // displacement vanishes as h² but charge roundoff grows as
            // 1/h. Use only recent accepted motion of this difference.
            // A source in the feedback loop can also transmit the
            // rounding of a much larger input common mode. Include
            // only direct coupling, capped below absolute tolerance.
            // An integral carries the feedback mode itself. Borrow only
            // the small motion allowance used for transistor controls.
            double history = integral ? std::min(0.01,2*c.opt.rtol) : 0.01;
            limit += std::min(absolute, history*swing);
            if (!coupled.empty() && p < c.nodes)
                limit += std::min(0.05*absolute, 8*eps*(get(coupled_bias,p)+get(coupled_bias,n)));
        } else {
            // Relative curvature alone asks for vanishing h at
            // every turning point and for x ~ t² after a ramp.
            // Use recent motion of this differential, plus local
            // forcing for same-direction accelerating increments.
            // Preserve the quiet-start check for sign reversals.
            double neighbor = 0;
            if (std::signbit(a) == std::signbit(b) && std::abs(a) < gamma * std::abs(b)) {
                // Use the same capped terminal-motion scale as compact
                // gates. Only an already moving junction with a comparable
                // previous step can borrow its partner's displacement.
                if (motion_other && swing && a != 0 && growth_limit > 0)
                    limit = std::max(limit, std::min(0.05*c.opt.atol, relative*motion_other));
                if (!drivers.empty()) neighbor = std::max(get(drive,p),get(drive,n));
                // Nonlinear charge is differenced at rounded voltages.
                // Below this displacement one rounding unit already
                // exceeds the requested fraction of the increment.
                // Cap the allowance well below the voltage tolerance.
                if (stored && a != 0)
                    limit = std::max(limit, std::min(0.05*c.opt.atol, eps*roundoff/relative));
            }
            // Near a charge-slope change, a small difference can be
            // driven by much larger motion at a second terminal.
            // Preserve the tighter quiet-start test and the existing
            // five-percent absolute cap on this additional scale.
            if (gate >= 0 && !port_bias.empty()) {
                // A reversal can be noise from rounding the other
                // terminal charges. Require previous accepted motion
                // before admitting this scale, even for tiny signals.
                double scale = relative*swing;
                if (swing > 0 && stored) scale = std::max(scale, eps*port_bias[gate]/relative);
                limit = std::max(limit, std::min(0.05*c.opt.atol, scale));
            }
            limit += std::min(c.opt.atol, 2*c.opt.rtol*swing +
                              0.5*std::sqrt(c.opt.rtol)*neighbor);
        }
        double defect = a - gamma*b;
        double guard = std::abs(defect) / limit;
        // Beyond the stage pole D/h^2 can look constant again.
        // Subtract the previous endpoint slope to remove any affine
        // drift. For a scalar mode (1-gamma)*(a-r*rate) =
        // -(1-gamma*z)*D, so the sign test excludes that alias.
        if ((transistor || winding) && growth_limit > 0 && prior != 0 && guard > error) {
            double bend = a - r*rate;
            if (std::signbit(bend) != std::signbit(defect) &&
                std::min(std::abs(bend), std::abs(defect)) > 32*eps*roundoff) {
                double change = std::abs(defect - prior*(r*r));
                double curvature_error = change / (std::abs(defect)*growth_limit);
                guard = std::min(guard, std::max(curvature_error,integral_error));
            }
        }
        if (guard > error) {
            error = guard;
            if (guard > 1 && !coupled.empty()) {
                limiting_error = guard;
                limiting_p = p;
                limiting_n = n;
            }
        }
    }
    return error;
}

void Feedback::commit(const Vec& first, const Vec& last, double h, bool at_corner) {
    // Charges on all four compact MOS ports share the same terminal
    // differences. Measure accepted motion in those differences,
    // excluding common-mode translation and every rejected trial.
    if (!compact_pins.empty()) {
        std::fill(port_motion.begin(), port_motion.end(), 0);
        for (auto [d,g,s,b] : compact_pins) {
            double gate = get(last,g);
            double motion = std::max({std::abs(gate-get(last,d)), std::abs(gate-get(last,s)),
                                      std::abs(gate-get(last,b))});
            if (g >= 0) port_motion[g] = std::max(port_motion[g], motion);
        }
    }
    prior_h = at_corner ? 0 : h;
    for (auto& [p,n,transistor,stored,gate,companion,motion_other,swing,mean_h,prior,rate,winding,integral] : probes) {
        double a = get(first,p)-get(first,n), b = get(last,p)-get(last,n);
        prior = a - gamma*b;
        rate = b - ratio*a; // Endpoint rate times gamma*h for a linear storage state.
        // Retain recent motion for its physical duration. A sudden
        // cluster of tiny accepted steps near a corner should not erase
        // it. At uniform h this is a 7/8 decay per accepted step.
        double retention = mean_h ? 1 / (1 + h/mean_h/7) : 0;
        double motion = std::abs(b);
        if (gate >= 0 && !port_motion.empty())
            motion = std::max(motion, port_motion[gate]);
        if (companion.first >= 0)
            motion_other = retention*motion_other + std::abs(get(last,companion.first)-get(last,companion.second));
        swing = retention*swing + motion;
        if (motion) mean_h += (h-mean_h)*(motion/swing);
    }
}

} // namespace mirch::sdirk
