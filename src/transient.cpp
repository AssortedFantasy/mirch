#include "analysis.hpp"
#include "meter.hpp"
#include "device_plan.hpp"
#include "compiled_plan.hpp"
#include "corner.hpp"
#include "storage.hpp"
#include "regeneration.hpp"
#include "prebias.hpp"
#include "dc.hpp"
#include "bipolar.hpp"
#include "nodal_linear.hpp"
#include "profile.hpp"

#include <algorithm>
#include <functional>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <numeric>
#include <sstream>

namespace mirch {
namespace {

// L-stable SDIRK2 on Q' = -F. Both stages use G + C/(gamma*h).
// dQ1 = -gamma*h*F1, dQ2 = ratio*dQ1 - gamma*h*F2.
// All deltas are relative to the last ACCEPTED point.
constexpr double gamma = 1.0 - 0.7071067811865475244;
constexpr double ratio = (1 - gamma) / gamma;
constexpr double eps = std::numeric_limits<double>::epsilon();

string number(double v) {
    std::ostringstream out;
    out << std::setprecision(17) << v;
    return out.str();
}

struct Control {
    int p, n;
    bool transistor, nonlinear_storage;
    int compact_gate = -1;
    double swing = 0, mean_h = 0;
    double prior_defect = 0, prior_rate = 0;
    auto operator<=>(const Control&) const = default;
};

bool nonlinear_storage(const Device& d) {
    if (d.kind == Kind::NMOS || d.kind == Kind::PMOS) return d.model.level != 1;
    if (d.kind != Kind::NPN && d.kind != Kind::PNP) return false;
    const auto& m = *d.model.bipolar;
    return m.tf || m.tr || m.cje || m.cjc || m.cjs;
}

using Drive = std::pair<int,int>; // driven terminal, independent branch

// Locate gates and controlled sources participating in a feedback path.
// A voltage imposed by an independent ideal source cannot transmit feedback
// from a load to its driver. Remove such nodes before finding cycles.
vector<Control> feedback(const Circuit& c, vector<Drive>& drivers) {
    // A clamped terminal can still transmit feedback via its source
    // current. Keep sensed sources in the graph, including a branch
    // vertex for the actual F/H input. Unsensed rails stay fixed.
    vector<bool> sensed;
    for (const auto& d : c.devices) if (d.control >= 0) {
        if (sensed.empty()) sensed.resize(c.size());
        sensed[d.control] = true;
    }
    int vertices = sensed.empty() ? c.nodes : c.size();
    vector<vector<int>> adj(vertices), back(vertices);
    vector<int> stack, order(vertices);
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
        if (variable(i) && variable(j)) { adj[i].push_back(j); back[j].push_back(i); }
    };
    auto conduct = [&](int i, int j) { edge(i,j); edge(j,i); };
    for (const auto& d : c.devices) {
        auto [p,n,u,v] = d.pin;
        switch (d.kind) {
        case Kind::F: case Kind::H:
            if (d.kind == Kind::H) conduct(p,n);
            edge(d.control,p); edge(d.control,n);
            break;
        case Kind::G: case Kind::E:
            if (d.kind == Kind::E) conduct(p,n);
            edge(u,p); edge(u,n); edge(v,p); edge(v,n);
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
        case Kind::Physics: {
            if (d.physics && d.physics->model) {
                const auto& props = physics_model_props(*d.physics->model);
                std::vector<int> pins = d.physics->resolved_pins;
                if (pins.empty()) resolve_physics_pins(d, pins);
                // A branch current is outside the voltage graph. Project
                // the two-terminal inductor onto its conductance path.
                if (d.physics->model->num_branches()) conduct(p,n);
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

    // Iterative Kosaraju traversal keeps a long inverter chain off the stack.
    vector<int> finish;
    vector<bool> seen = fixed;
    for (int i=0; i<vertices; ++i) if (!seen[i]) {
        stack.push_back(i);
        seen[i] = true;
        while (!stack.empty()) {
            int j = stack.back();
            if (adj[j].empty()) {
                stack.pop_back();
                finish.push_back(j);
            } else {
                int k = adj[j].back();
                adj[j].pop_back();
                if (!seen[k]) { stack.push_back(k); seen[k] = true; }
            }
        }
    }
    for (auto it = finish.rbegin(); it != finish.rend(); ++it) if (!order[*it]) {
        stack.push_back(*it);
        order[*it] = *it+1;
        while (!stack.empty()) {
            int j = stack.back();
            stack.pop_back();
            for (int k : back[j]) if (!order[k]) {
                order[k] = *it+1;
                stack.push_back(k);
            }
        }
    }
    vector<Control> probes;
    auto same = [&](int a, int b) { return variable(a) && variable(b) && order[a] == order[b]; };
    auto guard = [&](int a, int b, bool transistor, bool stored = false, int gate = -1) {
        if (a != b) probes.emplace_back(std::max(a,b), std::min(a,b), transistor, stored, gate);
    };
    for (const auto& d : c.devices) {
        auto [p,n,u,v] = d.pin;
        if (d.control >= 0 && (same(d.control,p) || same(d.control,n)))
            guard(d.control,-1,false);
        if ((d.kind == Kind::G || d.kind == Kind::E) &&
            (same(u,p) || same(u,n) || same(v,p) || same(v,n))) guard(u,v,false);
        bool transistor = d.kind == Kind::NMOS || d.kind == Kind::PMOS ||
                          d.kind == Kind::NPN || d.kind == Kind::PNP;
        if (transistor && (same(n,p) || same(n,u))) {
            int gate = d.model.level == 54 || d.model.uses_osdi() ? n : -1;
            guard(n,p,true,nonlinear_storage(d),gate);
            guard(n,u,true,nonlinear_storage(d),gate);
        }
    }
    std::sort(probes.begin(), probes.end());
    probes.erase(std::unique(probes.begin(), probes.end()), probes.end());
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
    return probes;
}

// An independent grounded voltage source has an algebraic branch current.
// Its quadrature is the one used by both SDIRK stage equations, so charge
// displacement over a complete accepted step telescopes exactly up to KCL
// residuals. Point measurements still require ordinary current interpolation.
struct StageCharge {
    vector<int> measured;
    enum Control { Ordinary, Conduction, Both };
    vector<Control> control;
    Vec mean, flow_defect, conduction;

    explicit StageCharge(const Circuit& c)
        : control(c.size()), mean(c.size()), conduction(c.size()) {
        for (const auto& d : c.devices)
            if (d.kind == Kind::V && (d.pin[0] < 0) != (d.pin[1] < 0))
                control[d.branch] = Conduction;
        for (const auto& q : c.queries) if (q.current && q.metric == Metric::Integral) {
            if (q.device_current >= 0 || q.from != 0 || q.to != c.opt.stop ||
                q.negative >= 0 || control.at(q.index) == Ordinary)
                throw Error("E_MEASURE", "--stage-charge requires full-window current integrals "
                            "of grounded independent voltage sources. Check " + q.name + ".");
            measured.push_back(q.index);
        }
        if (measured.empty())
            throw Error("E_MEASURE","--stage-charge needs a full-window source current integral.");
        for (const auto& q : c.queries) {
            if (!q.current || q.metric == Metric::Integral) continue;
            // Reading i(F) also requires pointwise accuracy of its sensor.
            int k = q.device_current < 0 ? q.index : c.devices.at(q.device_current).control;
            if (k >= 0 && control.at(k) == Conduction) control[k] = Both;
        }
    }

    void capture(const Vec& x, const Vec& first, const Vec& last) {
        for (int i : measured)
            mean[i] = std::lerp(x[i] + first[i], x[i] + last[i], gamma);
    }
};

// Clock reads are opt-in. A failed Newton iteration still spent time in
// the device evaluator or the linear solver before it requested a retry.
using Profile = TransientProfile;
class Timer {
    Profile::Phase* phase;
    Profile::Clock::time_point start;
public:
    explicit Timer(Profile::Phase* p) : phase(p) {
        if (phase) start = Profile::Clock::now();
    }
    ~Timer() {
        if (phase) {
            phase->elapsed += Profile::Clock::now() - start;
            ++phase->calls;
        }
    }
};

class Integrator {
    const Circuit& c;
    Stats& stats;
    Profile* profile;
    DevicePlan plan{c};
    NodalLinear linear;
    System sys, accepted;
    Vec currents, drive;
#ifdef MIRCH_BSIM4
    Vec charge_scale;
#endif
    vector<Drive> drivers;
#ifdef MIRCH_OSDI
    vector<std::pair<int,int>> contact_charges; // external pin and intrinsic node
    vector<bool> cmg_contact_row;
    Vec contact_roundoff;
    bool can_repeat = false, quiet = false;
    double repeat_h = 0;
    Vec repeat_currents;
#endif
    Vec first, last, rhs, state, forcing, scale, stage_q, delta_q, charge_floor;
    StageCharge* charge;
    struct Threshold { const Query* query; Metric direction; double level; };
    vector<Threshold> crossings;
    vector<const Query*> sampled_charge;
    struct Stimulus {
        const Device* device;
        double edge = 0;
        long double slope = 0;
    };
    vector<Stimulus> stimuli;
    vector<std::pair<int,double>> prescribed;
    vector<std::pair<int,int>> drops;
    struct Junction { int p, n; double ideality; };
    vector<Junction> diodes;
    vector<const Device*> body_effect, bipolars, voltage_branches;
    vector<bool> dynamic;
    vector<int> exempted;
    vector<int> unresolved_ramps;
    bool nonlinear = false, controlled = false;
    vector<Control> probes;
    vector<std::array<int,4>> compact_pins;
    Vec port_motion;
    double prior_h = 0;
    bool linear_charge = true;
    bool time_varying_charge = false, saturating = false;
    vector<double> extra_breaks;
    vector<const Device*> storage_sources;
    Vec observed_first, observed_last;
    double motion_step = infinity;

    bool direct = use_compiled_plan(c);

    void evaluate(const Vec& x, double source_time, double physics_time, System& s, Vec* currents = nullptr) {
        Timer timer(profile ? &profile->device : nullptr);
        if (direct) plan.evaluate_direct(x, source_time, physics_time, s, currents);
        else plan.evaluate(x, source_time, physics_time, s, currents);
    }

    template<class Fn>
    static void for_each_df(const System& s, Fn&& fn) {
        if (s.csc && s.csc->pattern) {
            const auto& pat = *s.csc->pattern;
            const auto& vals = s.csc->df_val;
            for (int j = 0; j < pat.n; ++j)
                for (int t = pat.col[j]; t < pat.col[j + 1]; ++t)
                    if (vals[t] != 0.0) fn(pat.row[t], j, vals[t]);
        } else {
            for (auto e : s.df) fn(e.row, e.col, e.value);
        }
    }
    template<class Fn>
    static void for_each_dq(const System& s, Fn&& fn) {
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
    static void add_roundoff_scales(const System& s, const Vec& st, const Vec& dx, double alpha, Vec& sc) {
        if (s.csc && s.csc->pattern) {
            const auto& pat = *s.csc->pattern;
            const auto& fa = s.csc->df_abs;
            const auto& qa = s.csc->dq_abs;
            for (int j = 0; j < pat.n; ++j) {
                double sx = std::abs(st[j]), adx = alpha * std::abs(dx[j]);
                for (int t = pat.col[j]; t < pat.col[j + 1]; ++t)
                    sc[pat.row[t]] += fa[t] * sx + qa[t] * adx;
            }
        } else {
            for (auto e : s.df) sc[e.row] += std::abs(e.value * st[e.col]);
            for (auto e : s.dq) sc[e.row] += alpha * std::abs(e.value * dx[e.col]);
        }
    }


    // PWL and PULSE are affine between breakpoints. Keep their internal
    // stage free from time rounding. Add just the departure from that chord
    // for SIN at the first stage, in both the linear and Newton solves.
    vector<std::pair<int,double>> curvature;
    void correct(Vec& residual) const {
        for (auto [i,delta] : curvature) residual[i] += delta;
    }
    void excitation(double start, double end) {
        std::fill(forcing.begin(), forcing.end(), 0);
        curvature.clear();
        prescribed.clear();
        for (auto& drive : stimuli) {
            auto d = drive.device;
            // A ramp segment has one slope even across retries and
            // breaks on unrelated sources. Differencing rounded samples
            // introduces a false C*ulp(V)/h at the voltage driver.
            if (d->kind == Kind::V && d->source.wave != Wave::Sin) {
                if (drive.edge == start) {
                    drive.edge = d->source.next(start);
                    long double v = d->source.at(start, d->value);
                    drive.slope = std::isfinite(drive.edge) ?
                        (d->source.at(drive.edge, d->value)-v)/(drive.edge-start) : 0;
                }
                forcing[d->branch] = drive.slope * (end-start);
                if (d->pin[1] < 0 && d->pin[0] >= 0) prescribed.emplace_back(d->pin[0], d->source.at(end,d->value));
                else if (d->pin[0] < 0 && d->pin[1] >= 0) prescribed.emplace_back(d->pin[1], -d->source.at(end,d->value));
                continue;
            }
            double before = d->source.at(start, d->value);
            double diff = d->source.at(end, d->value) - before;
            if (d->source.wave == Wave::Sin) {
                double delta = (d->source.at(start + gamma*(end-start),0)-before) - gamma*diff;
                if (d->kind == Kind::V) curvature.emplace_back(d->branch,delta);
                else {
                    if (d->pin[0] >= 0) curvature.emplace_back(d->pin[0],-delta);
                    if (d->pin[1] >= 0) curvature.emplace_back(d->pin[1],delta);
                }
            }
            if (d->kind == Kind::V) forcing[d->branch] = diff;
            else {
                if (d->pin[0] >= 0) forcing[d->pin[0]] -= diff;
                if (d->pin[1] >= 0) forcing[d->pin[1]] += diff;
            }
        }
    }

    // For linear devices both stages can be solved in increments from a
    // single stamp. Avoid subtracting large, nearly identical charges.
    void linear_step(const Vec& x, double end, double alpha) {
        evaluate(x, end, end, sys);
        for (int i = 0; i < c.size(); ++i) {
            last[i] = -sys.f[i];
            first[i] = last[i] - (1 - gamma) * forcing[i];
        }
        for (auto d : voltage_branches) if (d->kind == Kind::V) {
            int i = d->branch;
            last[i] = forcing[i];
            first[i] = gamma * forcing[i];
        }
        correct(first);
        {
            Timer timer(profile ? &profile->linear : nullptr);
            linear.solve(c,sys,alpha,first,stats,x,end);
        }
        for_each_dq(sys, [&](int r, int col, double val) {
            last[r] += ratio * alpha * val * first[col];
        });
        Timer timer(profile ? &profile->linear : nullptr);
        linear.resolve(last, stats);
    }

    // A neutral ramp with unequal slopes can hide growth in every
    // single-ended control. Net device current is constant along such a
    // ramp. Project both stage increments through the static Jacobian on
    // linear storage rows observed by G/E feedback. Hold only the needed
    // rows so independent passive networks do not acquire an extra test.
    bool prepared = false;
    vector<int> watch;
    Entries projection;
    Vec net_change;

    double current_defect(const Vec& x) {
        if (!prepared) {
            prepared = true;
            vector<bool> controller(c.size()), selected(c.size());
            for (const auto& probe : probes) if (!probe.transistor) {
                if (probe.p >= 0) controller[probe.p] = true;
                if (probe.n >= 0) controller[probe.n] = true;
            }
            for_each_dq(sys, [&](int r, int, double) { selected[r] = controller[r]; });
            if (nonlinear) {
                for (const auto& d : c.devices) {
                    if (d.kind == Kind::R || d.kind == Kind::C || d.kind == Kind::L ||
                        d.kind == Kind::G || d.kind == Kind::E || d.kind == Kind::V ||
                        d.kind == Kind::I || d.kind == Kind::F || d.kind == Kind::H) continue;
                    for (int i : d.pin) if (i >= 0) selected[i] = false;
                }
            }
            for (int i=0; i<c.nodes; ++i) if (selected[i]) watch.push_back(i);
            if (!watch.empty()) net_change.resize(c.nodes);
            for_each_df(sys, [&](int r, int col, double val) {
                if (selected[r]) projection.push_back({r, col, val});
            });
        }
        for (int i : watch) {
            rhs[i] = -gamma*forcing[i];
            net_change[i] = -forcing[i];
            scale[i] = std::abs(forcing[i]);
        }
        for (auto [i,delta] : curvature) rhs[i] -= delta;
        for (auto [i,j,g] : projection) {
            rhs[i] += g*first[j];
            net_change[i] += g*last[j];
            scale[i] += std::abs(g)*(std::abs(x[j])+std::abs(first[j])+std::abs(last[j]));
        }
        double worst = 0;
        for (int i : watch) {
            double a = rhs[i], b = net_change[i];
            if (b >= 0 ? a >= gamma*b && a <= b : a <= gamma*b && a >= b) continue;
            double limit = 0.2 * std::sqrt(c.opt.rtol) * std::max(std::abs(a),std::abs(b)) +
                64 * eps * scale[i] + 2e-5 * c.opt.rtol * c.opt.atol;
            worst = std::max(worst, std::abs(a-gamma*b)/limit);
        }
        return worst;
    }

    double tolerance(int i, double magnitude) const {
        return (i < c.nodes ? c.opt.atol : c.opt.atol * 1e-3) + c.opt.rtol * magnitude;
    }

    // Limit only Newton's trial move. The converged equations contain the
    // unmodified diode current and differential conductance.
    double damping() {
        double gain = 1;
        for (auto d : bipolars) gain = std::min(gain,bipolar_damping(*d,state,rhs));
        for (auto [p, n, ideality] : diodes) {
            double v = get(state,p) - get(state,n);
            double dv = get(rhs,p) - get(rhs,n);
            double limit = std::max(0.1 * ideality, 0.45 * ideality - v);
            if (dv > limit) gain = std::min(gain, limit / dv);
        }
        if (direct) gain = std::min(gain, plan.compiled().damping(state, rhs));
        return gain;
    }

    // KVL for an independent source is linear in the *increment*.
    // Correcting a rounded Vp-Vn instead changes the capacitor currents
    // by O(1/h) times that rounding error. Still check absolute KVL on
    // every candidate so accumulated state drift cannot go undetected.
    void voltage_constraints(const Vec& dx, bool second, bool check) {
        for (auto d : voltage_branches) if (d->kind == Kind::V && d->source.wave != Wave::Sin) {
            int i = d->branch;
            if (check) {
                double budget = 0.01 * (c.opt.atol + c.opt.rtol * std::abs(sys.f[i])) +
                                64 * eps * scale[i];
                if (!(std::abs(rhs[i]) <= budget)) continue;
            }
            rhs[i] = (second ? 1 : gamma) * forcing[i] - (get(dx,d->pin[0]) - get(dx,d->pin[1]));
        }
    }

    // Knots a few ulps apart can move a charged terminal by less than
    // one ulp of its bias. Differencing rounded Q then loses displacement
    // current. Check both tangents against each other and sampled charge.
    struct ChargeChoice { bool first, current; };
    vector<ChargeChoice> choices;
    bool short_storage_step(double t, double h) const {
        if (h <= std::sqrt(eps)*t) return true;
        // Near t=0 the clock spacing says little about charge roundoff.
        // Test whether 64 eps |Q|/(gamma h) could reach the absolute
        // current scale. This selects a check, never a looser tolerance.
        const double threshold = (1e-3*c.opt.atol) * (gamma*h) / (64*eps);
        for (int i = 0; i < c.nodes; ++i)
            if (std::abs(accepted.q[i]) >= threshold) return true;
        return false;
    }
    bool try_average = false, retry_average = false;

    // Differentiate a connected charge network as a unit. A simultaneous
    // fast ramp on a separate capacitor may need its full charge change.
    // This prepared device plan records even zero partials, so the groups
    // are invariant under bias changes, Newton trials and rejected steps.
    vector<int> charge_group;
    void group_storage() {
        charge_group.resize(c.size());
        std::iota(charge_group.begin(),charge_group.end(),0);
        auto root = [&](int i) {
            while (i != charge_group[i]) {
                charge_group[i] = charge_group[charge_group[i]];
                i = charge_group[i];
            }
            return i;
        };
        if (accepted.csc && accepted.csc->pattern) {
            const auto& pat = *accepted.csc->pattern;
            vector<bool> dynamic(pat.row.size());
            for (int t : pat.dyn_q_slots) dynamic[t] = true;
            for (int j = 0; j < pat.n; ++j)
                for (int t = pat.col[j]; t < pat.col[j+1]; ++t)
                    if (dynamic[t] || pat.fixed_q_abs[t] != 0)
                        charge_group[root(pat.row[t])] = root(j);
        } else {
            for (auto e : accepted.dq) charge_group[root(e.row)] = root(e.col);
        }
        for (int i = 0; i < c.size(); ++i) charge_group[i] = root(i);
    }
    bool differential(int i) const { return !choices.empty() && choices[i].current; }

    void differential_charge(const Vec& x, const Vec& dx, bool second) {
        struct Row { double start = 0, end = 0, motion = 0, bias = 0; bool small = true, valid = true; };
        if (charge_group.empty()) group_storage();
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

    // For d = x1 - x0, save the nonlinear defects G0*d - (F1-F0)
    // and C0*d - (Q1-Q0) in each KCL row. Along a smooth trajectory
    // both are quadratic in elapsed time to leading order. Remove
    // independent forcing before taking the static chord.
    Vec current_defect_history, charge_defect_history;
    double history_h = 0, predict_scale = 0;
    bool retain_history = false;

    void prepare_predictor(double h) {
        retain_history = false;
        predict_scale = 0;
        if (!history_h) return;
        double r = h / history_h;
        history_h = 0; // a rejected trial must retry without prediction
        if (r >= .5 && r <= 1.5) {
            predict_scale = r*r;
            retain_history = true;
        }
    }

    void stage(const Vec& x, double t, double end, double alpha, Vec& dx, bool second) {
        if (!second) choices.clear();
        const double eval_t = (!second && time_varying_charge) ? (t + gamma * (end - t)) : end;
        // Evaluate the first residual from an already stamped state.
        // Explicit motion changes Q and dQ/dx even at a fixed state.
        // Stamp at the stage time, interpolating independent sources as usual.
        if (time_varying_charge) {
            if (second) {
                dx = first;
            } else {
                std::fill(dx.begin(), dx.end(), 0);
                state = x;
            }
            evaluate(state, end, eval_t, sys);
            for (int i = 0; i < c.size(); ++i) {
                rhs[i] = -sys.f[i] - (second ? 0 : (1 - gamma) * forcing[i]);
                double delta = sys.q[i] - accepted.q[i];
                rhs[i] -= alpha * (delta - (second ? ratio * stage_q[i] : 0));
            }
        } else if (second) {
            dx = first;
            for (int i = 0; i < c.size(); ++i) rhs[i] = -sys.f[i];
            if (linear_charge) {
                for_each_dq(sys, [&](int r, int col, double val) {
                    rhs[r] -= alpha * val * (first[col] - ratio * first[col]);
                });
            } else {
                for (int i = 0; i < c.size(); ++i)
                    rhs[i] -= alpha * (stage_q[i] - ratio * stage_q[i]);
            }
        } else {
            std::fill(dx.begin(), dx.end(), 0);
            state = x;
            for (int i = 0; i < c.size(); ++i)
                rhs[i] = gamma * forcing[i] - accepted.f[i];
        }
        // Only the first solve of a stage gets a predictor. Stage two
        // starts from the converged first stage, so it needs the remaining
        // fraction of the quadratic defect. All subsequent corrections and
        // acceptance tests use freshly evaluated physical F and Q.
        if (predict_scale) {
            double weight = predict_scale * (second ? 1 - gamma*gamma : gamma*gamma);
            for (int i = 0; i < c.nodes; ++i)
                rhs[i] += weight * (current_defect_history[i] + alpha * charge_defect_history[i]);
        }
        if (!second) correct(rhs);
        voltage_constraints(dx,second,false);
        double update = infinity;
        constexpr int iterations = 24;
        for (int k = 1;; ++k) {
            ++stats.newton;
            // Try prediction after paying for a third correction. The
            // refreshed tangent no longer starts at x0, so abandon any
            // remaining prediction for the current step.
            if (k == 3 && !current_defect_history.empty()) {
                predict_scale = 0;
                retain_history = true;
            }
            // Modified Newton within this attempted step only. The two
            // stages have identical alpha. When Q depends explicitly on t,
            // never reuse a tangent across distinct stage times (t0 -> t1 -> t2).
            {
                Timer timer(profile ? &profile->linear : nullptr);
                if (time_varying_charge) {
                    if (k == 2) linear.resolve(rhs, stats);
                    else linear.solve(c,sys,alpha,rhs,stats,state,eval_t);
                } else {
                    if (k == 2 || (k == 1 && second)) linear.resolve(rhs, stats);
                    else linear.solve(c,k == 1 ? accepted : sys,alpha,rhs,stats,state,eval_t);
                }
            }
            double gain = damping();
            update = 0;
            for (int i = 0; i < c.size(); ++i) {
                dx[i] += gain * rhs[i];
                update = std::max(update, std::abs(rhs[i]) / tolerance(i, std::abs(state[i])));
                state[i] = x[i] + dx[i];
            }
            // Keep the actual endpoint of a grounded ramp anchored to its
            // source. Thousands of rounded additions of exact increments
            // otherwise drift, especially on a falling ramp near zero.
            // Keep dx for C*dV. Check KVL and KCL after this substitution.
            if (second && gain == 1) for (auto [node,value] : prescribed) state[node] = value;
            // A large correction cannot pass acceptance. Form the full
            // next RHS, and defer physical scale and KCL reductions until
            // a candidate or the final diagnostic iteration.
            bool check = update <= 0.1 || k == iterations;
            evaluate(state, end, eval_t, sys, second && check ? &currents : nullptr);
            for (int i = 0; i < c.size(); ++i) {
                rhs[i] = -sys.f[i] - (second ? 0 : (1 - gamma) * forcing[i]);
                if (check) scale[i] = std::abs(sys.f[i]);
            }
            if (!second) correct(rhs);
            if (linear_charge) {
                for_each_dq(sys, [&](int r, int col, double val) {
                    double delta = dx[col] - (second ? ratio * first[col] : 0);
                    rhs[r] -= alpha * val * delta;
                });
            } else {
                // Difference the nonlinear charges before adding C*dV or
                // -L*di. Subtracting two totals can erase a pF junction's
                // entire change under the bias of a uF coupling capacitor.
                for (int i = 0; i < c.size(); ++i) delta_q[i] = sys.q[i] - accepted.q[i];
                plan.add_storage(dx,delta_q);
                if (try_average) differential_charge(x,dx,second);
                for (int i = 0; i < c.size(); ++i) {
                    rhs[i] -= alpha * (delta_q[i] - (second ? ratio * stage_q[i] : 0));
                    if (check && !differential(i))
                        scale[i] += alpha * (std::abs(sys.q[i]) + std::abs(accepted.q[i]));
                }
            }
            if (!check) {
                voltage_constraints(dx,second,false);
                continue;
            }
            // Bound residual evaluation roundoff using the magnitudes of
            // individual terms, before cancellation at shared terminals.
            add_roundoff_scales(sys, state, dx, alpha, scale);
            voltage_constraints(dx,second,true);
            double worst = 0;
            int row = 0;
#ifdef MIRCH_BSIM4
            bool measured = false;
#endif
#ifdef MIRCH_OSDI
            bool counted_roundoff = false;
#endif
            for (int i = 0; i < c.size(); ++i) {
                // KCL rows carry A and branch rows carry V.
                double abs_floor = c.opt.atol * (i < c.nodes ? 1e-3 : 1);
                double budget = 0.01 * (abs_floor + c.opt.rtol * std::abs(sys.f[i])) +
                                64 * eps * scale[i];
                // A high-gm replicated bank can pass the update test
                // while a resolvable physical imbalance still remains.
                if (second && linear_charge && i < c.nodes) {
                    double kcl = 0.5 * (abs_floor + c.opt.rtol * (currents[i] + std::abs(sys.f[i])));
                    budget = std::min(budget, kcl);
                }
#ifdef MIRCH_BSIM4
                // Only inspect terminal cancellation when the correction
                // has converged but a charge residual still blocks Newton.
                // Preserve the independent rounded-endpoint KCL check.
                if (!linear_charge && !differential(i) && i < c.nodes && update <= 0.1 &&
                    std::abs(rhs[i]) > budget) {
                    if (!measured) {
                        plan.bsim_charge_scale(charge_scale);
                        measured = true;
                    }
                    // Up to four terms in the source-charge subtraction.
                    budget += 4 * eps * alpha * charge_scale[i];
                }
#endif
#ifdef MIRCH_OSDI
                // At an intrinsic contact Q can approach zero while C is
                // finite. Rounding each absolute voltage before evaluating
                // Q leaves an error of order eps * |C| |V|, even for a
                // sub-ulp increment. The SDIRK charge difference combines
                // endpoint, stage and accepted samples (weight sum < 8).
                // The independent rounded-endpoint KCL check stays in force.
                if (!differential(i) && !cmg_contact_row.empty() && cmg_contact_row[i] &&
                    update <= 0.1 && std::abs(rhs[i]) > budget) {
                    if (!counted_roundoff) {
                        contact_roundoff.assign(c.size(), 0);
                        for_each_dq(sys, [&](int row, int col, double value) {
                            contact_roundoff[row] += std::abs(value * state[col]);
                        });
                        plan.add_cmg107_charge_scale(contact_roundoff);
                        counted_roundoff = true;
                    }
                    budget += 8 * eps * alpha * contact_roundoff[i];
                }
#endif
                double r = std::abs(rhs[i]) / budget;
                if (!std::isfinite(r) || !std::isfinite(scale[i]) || !std::isfinite(budget))
                    throw Error("E_NONFINITE", "Nonfinite transient balance at " + c.names[i]);
                if (r > worst) { worst = r; row = i; }
            }
            // The endpoint starts on the first stage's tangent. When a
            // channel crosses cutoff, even a small predictor can miss the
            // entire newly induced current. Correct it at least once.
            // Also correct every extrapolation at least once, even if the
            // extrapolated right hand side cancels the initial residual.
            if (k == 1 && !second) retain_history = false;
            bool predicted = predict_scale || (second && update != 0);
            if (worst <= 1 && update <= 0.1 && (k > 1 || !predicted)) {
                if (!linear_charge && !second) stage_q.swap(delta_q);
                return;
            }
            if (k == iterations) {
                throw Error("E_NEWTON", "Transient Newton stalled after " + std::to_string(k) +
                    " iterations at " + c.names[row] + ", residual " + number(-rhs[row]) +
                    (is_thermal_node(c,row) ? " W" : row < c.nodes ? " A" : " V") +
                    ", scaled " + number(worst) +
                    ", scaled update " + number(update) + ". Check bias and device parameters.");
            }
        }
    }

public:
    // Both accepted stage increments survive commit() until the next
    // trial. Pass (end, delta2, delta1) so adjoints need not reconstruct
    // a tiny delta2 by subtracting rounded voltage/current samples.
    void observe(double end, const std::function<void(double,const Vec&,const Vec&)>& f) const {
        f(end, last, first);
    }

    Integrator(const Circuit& circuit, Stats& counters, bool projects, StageCharge* quadrature, Profile* timing)
        : c(circuit), stats(counters), profile(timing), first(c.size()), last(c.size()), rhs(c.size()),
          state(c.size()), forcing(c.size()), scale(c.size()), stage_q(c.size()),
          charge(quadrature), dynamic(c.size()) {
        auto track = [&](int p, int n) {
            if (p >= 0 && n >= 0 && p != n) drops.emplace_back(p,n);
        };
        for (const auto& q : c.queries) {
            if (!quadrature && !projects && q.current && q.index >= c.nodes &&
                q.negative < 0 && q.metric == Metric::Integral)
                sampled_charge.push_back(&q);
            // A terminal current can jump when a charge derivative changes.
            if (q.current || q.thermal) continue;
            track(q.index, q.negative);
            if (q.metric == Metric::Rise || q.metric == Metric::Fall)
                crossings.push_back({&q,q.metric,q.level});
            if (q.metric == Metric::Settled) {
                if (q.lower != -infinity) crossings.push_back({&q,Metric::Rise,q.lower});
                if (q.upper != infinity) crossings.push_back({&q,Metric::Fall,q.upper});
            }
        }
        for (const auto& d : c.devices) {
            if (d.kind == Kind::R || d.kind == Kind::C || ramp_cap(d))
                track(d.pin[0], d.pin[1]);
            if (d.kind == Kind::G || d.kind == Kind::E || d.control >= 0) controlled = true;
            // Sampling an integer number of cycles can alias to a steady state.
            if (d.source.wave == Wave::Sin)
                motion_step = std::min(motion_step, .0625/d.source.args[2]);
            saturating |= saturating_coil(d);
            if (driven_storage(d)) {
                time_varying_charge = nonlinear = true;
                linear_charge = false;
                if (d.source.wave == Wave::Tone || d.source.wave == Wave::Sin) {
                    const auto& a = d.source.args;
                    if (!(a[0] > std::abs(a[1]) && a[2] > 0))
                        throw Error("E_RANGE", d.name + " requires positive storage and frequency.");
                    motion_step = std::min(motion_step, .03125/a[2]);
                } else storage_sources.push_back(&d);
            } else if (d.source.wave != Wave::DC) stimuli.push_back({&d});
            if (!direct && d.physics) {
                const auto& model = *d.physics->model;
                const auto& props = physics_model_props(model);
                nonlinear |= !props.is_linear || props.has_time_varying_charge;
                linear_charge &= !props.has_nonlinear_charge;
                time_varying_charge |= props.has_time_varying_charge;
                if (model.breakpoints) model.breakpoints(d.physics->params, extra_breaks);
            }
#ifdef MIRCH_OSDI
            if (d.model.uses_osdi()) osdi_contact_charges(d, contact_charges);
#endif
            if (d.kind == Kind::V || d.kind == Kind::E || d.kind == Kind::H)
                voltage_branches.push_back(&d);
            if (d.kind == Kind::D) diodes.push_back({d.pin[0], d.pin[1], d.model.diode().n});
            if (d.kind == Kind::NPN || d.kind == Kind::PNP) {
                bipolars.push_back(&d);
                nonlinear = true;
                if (nonlinear_storage(d)) linear_charge = false;
            }
            if (d.kind == Kind::NMOS || d.kind == Kind::PMOS) {
                nonlinear = true;
                if (d.model.cgs) track(d.pin[1], d.pin[2]);
                if (d.model.cgd) track(d.pin[1], d.pin[0]);
#ifdef MIRCH_OSDI
                if (d.model.level == 107 && d.osdi_count == 4) {
                    if (cmg_contact_row.empty()) cmg_contact_row.resize(c.size());
                    cmg_contact_row[d.osdi_start] = cmg_contact_row[d.osdi_start+1] = true;
                }
#endif
                if (nonlinear_storage(d)) linear_charge = false;
                else if (d.model.gamma != 0) body_effect.push_back(&d);
            }
        }
        if (direct) {
            auto& cp = plan.compiled();
            time_varying_charge |= cp.has_time_varying_charge();
            nonlinear |= cp.has_nonlinear() || time_varying_charge;
            linear_charge &= !cp.has_nonlinear_charge() && !time_varying_charge;
            cp.breakpoints(extra_breaks);
        }
        std::sort(extra_breaks.begin(), extra_breaks.end());
        if (!linear_charge) {
            delta_q.resize(c.size());
            if (!direct && !time_varying_charge) plan.split_storage();
        }
        // Coarse steps rarely save a refactor in the compact chain sweep.
        if (c.opt.rtol < .01 && !direct && !projects && !time_varying_charge && !linear_charge &&
            std::any_of(c.devices.begin(), c.devices.end(), [](const Device& d) {
                return d.model.level == 54 || d.model.uses_osdi();
            })) {
            current_defect_history.resize(c.nodes);
            charge_defect_history.resize(c.nodes);
        }
        if (nonlinear || controlled) probes = feedback(c, drivers);
        if (!drivers.empty()) drive.resize(c.nodes);
        if (!probes.empty() && !linear_charge) {
            for (const auto& d : c.devices)
                if (d.model.level == 54 || d.model.uses_osdi()) compact_pins.push_back(d.pin);
            if (!compact_pins.empty()) port_motion.resize(c.nodes);
        }
        // Projection needs both stage states and their static residuals.
        nonlinear |= !diodes.empty() || projects;
        if (direct || !diodes.empty()) linear.prepare(c);
#ifdef MIRCH_OSDI
        // A 107 terminal charge depends on state, regardless of how
        // independent sources drive it. Adding a zero-valued current
        // waveform must preserve the calculation of charge increments.
        bool cmg_network = !cmg_contact_row.empty() && !projects && !time_varying_charge &&
            std::all_of(c.devices.begin(),c.devices.end(),[](const Device& d) {
                if (d.kind == Kind::V || d.kind == Kind::I) return true;
                if (d.source.wave != Wave::DC) return false;
                return d.kind == Kind::R || d.kind == Kind::C ||
                       ((d.kind == Kind::NMOS || d.kind == Kind::PMOS) && d.model.level == 107);
            });
        // Replaying stationary stages additionally requires affine
        // voltage stimuli only. No current waveform qualifies for reuse.
        can_repeat = cmg_network &&
            std::all_of(stimuli.begin(),stimuli.end(),[](const Stimulus& s) {
                auto wave = s.device->source.wave;
                return s.device->kind == Kind::V && (wave == Wave::PWL || wave == Wave::Pulse);
            });
#endif
    }

    // The cached residual belongs to the arriving state. Re-evaluate
    // after changing the algebraic variables to their departing values.
    void invalidate_limit() { accepted.f.clear(); }

    // A charge-based error allowance controls delivered charge. It
    // cannot justify a point current interpolated across a source corner.
    // Land on the earliest affected probe so that the departing segment
    // starts with a solved value. Leave unrepresentable probes unresolved.
    double charge_probe(double t, double end) const {
        if (exempted.empty() || charge_floor.empty()) return infinity;
        double target = infinity;
        for (const auto& q : c.queries) {
            if (!q.current || q.metric != Metric::Value || q.at <= t || q.at >= end ||
                q.at >= target || !std::isfinite(1/(gamma*(q.at-t)))) continue;
            auto affected = [&](int i) {
                return i >= 0 && charge_floor[i] > 0 &&
                       std::find(exempted.begin(),exempted.end(),i) != exempted.end();
            };
            if (affected(q.index) || affected(q.negative)) target = q.at;
        }
        return target;
    }

    void report_unresolved(double end, const Sample& unresolved, bool corner) const {
        if ((!corner || exempted.empty()) && unresolved_ramps.empty()) return;
        Vec changes(c.size());
        if (corner) for (int i : exempted) changes[i] = last[i];
        for (int i : unresolved_ramps) changes[i] = last[i];
        unresolved(end,changes);
    }

    // A grounded, capacitance-free junction driven only by independent
    // ramps has no electrical state. Near zero current its *voltage*
    // may need sub-ulp times for linear interpolation. If no such sample
    // time exists, keep both solved endpoints. Never infer a crossing
    // or integrate an unresolved chord. Keep the thermal and KCL tests.
    bool ramp_junction(int i, double t, double end) const {
        if (i < 0 || i >= c.nodes || forcing[i] == 0 ||
            first[i] < std::min(0.,last[i]) || first[i] > std::max(0.,last[i])) return false;
        for (const auto& q : c.queries) {
            if ((q.index != i && q.negative != i) || q.metric == Metric::Value) continue;
            if (q.metric == Metric::Integral && q.from < end && q.to > t) return false;
            if (q.index >= 0 && q.negative >= 0 && q.from <= end && q.to >= t) return false;
        }
        bool found = false;
        for (const auto& d : c.devices) {
            if (std::find(d.pin.begin(),d.pin.end(),i) == d.pin.end()) continue;
            if (d.kind == Kind::I && (d.source.wave == Wave::DC || d.source.wave == Wave::PWL ||
                                     d.source.wave == Wave::Pulse)) continue;
            if (found || !((d.pin[0] == i && d.pin[1] < 0) ||
                           (d.pin[1] == i && d.pin[0] < 0))) return false;
            if (d.kind != Kind::D &&
                !(d.physics && d.physics->model == &thermal_diode_model() &&
                  d.physics->params[d.physics->model->find_param("cj0")] == 0)) return false;
            found = true;
        }
        return found;
    }

    // Near zero bias, a compact model can subtract internal charges far
    // larger than its reported Q. The ordinary short-step screen cannot
    // see those operands. For tiny displacements, either Newton or
    // the feedback check can stall. Retry both stages with the same
    // tangent and charge checks used for short steps. Shrinking h first
    // can amplify cancellation indefinitely.
    bool retry_storage(const Vec& x) {
        if (try_average || linear_charge || time_varying_charge) return false;
        for (int i=0; i<c.nodes; ++i)
            if (std::abs(state[i]-x[i]) > std::sqrt(eps)*std::max(1.,std::abs(x[i])))
                return false;
        retry_average = true;
        return true;
    }

    bool has_feedback() const { return !probes.empty(); }
    bool needs_projection_check() const { return time_varying_charge || saturating; }

    double maxstep() const { return std::min(c.opt.maxstep,motion_step); }

    double boundary(double t) const {
        double end = c.opt.stop;
        for (auto& drive : stimuli) end = std::min(end, drive.device->source.next(t));
        for (auto d : storage_sources) end = std::min(end, d->source.next(t));
        auto next = std::upper_bound(extra_breaks.begin(),extra_breaks.end(),t);
        if (next != extra_breaks.end()) end = std::min(end,*next);
        return end;
    }

    Profile::Test dominant = Profile::Zero;

    double attempt(const Vec& x, double t, double end, bool allow_jump,
                   SlopeCorners& limits, [[maybe_unused]] bool allow_repeat, bool can_report) {
        const double alpha = 1 / (gamma * (end - t));
        if (!std::isfinite(alpha)) throw Error("E_TIME_RESOLUTION", "Step is too small for 1/h.");
        excitation(t, end);
        prepare_predictor(end-t);
        bool repeat = false;
#ifdef MIRCH_OSDI
        // Very short steps can select a different charge calculation
        // based on absolute time, even with the same representable h.
        quiet = allow_repeat && can_repeat && end-t > std::sqrt(eps)*t &&
            std::all_of(stimuli.begin(), stimuli.end(),
                        [](const Stimulus& s) { return s.slope == 0; });
        // Only the immediately preceding committed step may be replayed.
        // Invalidate on every attempt, including retries and failed solves.
        repeat = quiet && repeat_h == end-t && !accepted.f.empty();
        repeat_h = 0;
        // Both increments, charge differences and endpoint systems still
        // describe the identical step. Restore currents before the KCL
        // check accumulates the dynamic terms, and rerun every error test.
        if (repeat) currents = repeat_currents;
#endif
        if (nonlinear && !repeat) {
            if (accepted.f.empty()) evaluate(x, t, t, accepted);
            try_average = !linear_charge && !time_varying_charge &&
                          (retry_average || short_storage_step(t,end-t));
            retry_average = false;
            stage(x, t, end, alpha, first, false);
            if (charge && !linear_charge && !limits.projects()) {
                // Recover the first-stage static residual with excitation
                // evaluated at t + gamma*h, as in the Newton residual.
                auto& f = charge->flow_defect;
                f = sys.f;
                for (int i=0; i<c.nodes; ++i) f[i] += (1-gamma)*forcing[i];
                for (auto [i,delta] : curvature) f[i] -= delta;
            }
            if (limits.projects()) {
                observed_first = state;
                for (int i=0; i<c.size(); ++i) rhs[i] = sys.f[i] + (1-gamma)*forcing[i];
                for (auto [i,delta] : curvature) rhs[i] -= delta;
                limits.project(t+gamma*(end-t),observed_first,rhs,stats);
            }
            stage(x, t, end, alpha, last, true);
            if (limits.projects()) {
                observed_last = state;
                limits.project(end,observed_last,sys.f,stats);
            }
            // A nonlinear model can have continuous Q but a jump in dQ/dV
            // on terminal reversal. For algebraic voltage-source currents,
            // control the error in charge delivered over h. Shrinking h
            // cannot remove a genuine one-sided current difference.
            if (!linear_charge && !limits.projects()) {
                if (charge) {
                    // F = sign*i_source + F_other = -dQ/dt. Remove the
                    // F defect from the source-current defect to retain
                    // the conduction test. Include both sides of each
                    // internal contact so its current cancels as in Q.
                    auto& f = charge->flow_defect;
                    rhs = accepted.f;
                    scale = sys.f;
#ifdef MIRCH_OSDI
                    for (auto [pin,inner] : contact_charges) {
                        rhs[pin] += rhs[inner];
                        f[pin] += f[inner];
                        scale[pin] += scale[inner];
                    }
#endif
                    for (auto d : voltage_branches) if (charge->control[d->branch] != StageCharge::Ordinary) {
                        auto port = [&](const Vec& v) { return get(v,d->pin[0]) - get(v,d->pin[1]); };
                        int i = d->branch;
                        f[i] = port(f) - std::lerp(port(rhs),port(scale),gamma);
                        charge->conduction[i] = std::max(std::abs(x[i] - port(rhs)),
                                                         std::abs(x[i] + last[i] - port(scale)));
                    }
                }
                charge_floor.assign(c.size(), 0);
                // The branch interpolation allowance uses the original
                // total terminal charges, independently of the split.
                rhs = accepted.q;
                scale = sys.q;
                plan.add_storage(x,rhs);
                plan.add_storage(state,scale);
#ifdef MIRCH_OSDI
                // Add the intrinsic KCL to the external one. Contact
                // current cancels exactly, leaving the charge seen by
                // the source. Keep both original KCLs for Newton and
                // endpoint checks, even across a 1 mOhm contact.
                for (auto [pin, inner] : contact_charges) {
                    rhs[pin] += rhs[inner];
                    scale[pin] += scale[inner];
                }
#endif
                for (auto d : voltage_branches) {
                    for (int k : {d->pin[0], d->pin[1]}) {
                        double q = std::max(std::abs(get(rhs,k)), std::abs(get(scale,k)));
                        charge_floor[d->branch] += 0.25 * c.opt.rtol * q / (end - t);
                    }
                }
            }
        } else if (!nonlinear) {
            linear_step(x, end, alpha);
        }
        exempted.clear();
        unresolved_ramps.clear();
        if (allow_jump) {
            std::fill(dynamic.begin(), dynamic.end(), false);
            for_each_dq(sys, [&](int, int col, double) { dynamic[col] = true; });
        }
        double error = 0;
        // Compare once per test family, outside the per-node reductions.
        // Ties belong to the first test that attained the final maximum.
        double prior_error = 0;
        auto mark = [&](Profile::Test test) {
            if (profile && error > prior_error) {
                dominant = test;
                prior_error = error;
            }
        };
        if (profile) dominant = Profile::Zero;
        // For smooth ODEs the stage defect is (gamma^2-gamma/2)*h^2*x''.
        // Scale to the leading midpoint error of straight-line output.
        constexpr double factor = 8 * (gamma/2 - gamma*gamma);
        auto abrupt = [&](int i) {
            return std::abs(first[i] - last[i]) <= 0.001 * std::abs(last[i]);
        };
        for (int i = 0; i < c.size(); ++i) {
            if (limits.projects()) {
                // Check interpolation of instantaneous algebraic values, but
                // leave both raw stages intact for the charge residual.
                double a = observed_first[i] - x[i], b = observed_last[i] - x[i];
                if (!std::isfinite(a) || !std::isfinite(b))
                    throw Error("E_NONFINITE", "Nonfinite projected state at " + c.names[i]);
                double tol = tolerance(i, std::max(std::abs(x[i]), std::abs(observed_last[i])));
                error = std::max(error, std::abs(a-gamma*b) / (factor * tol));
                continue;
            }
            double y = x[i] + last[i];
            if (!std::isfinite(first[i]) || !std::isfinite(y))
                throw Error("E_NONFINITE", "Nonfinite transient state at " + c.names[i]);
            // Ideal voltage sources driving capacitance can change current
            // discontinuously at a slope break. Only exempt an algebraic
            // jump on a short post-corner step when both stages agree.
            double defect = std::abs(first[i] - gamma * last[i]);
            double tol = tolerance(i, std::max(std::abs(x[i]), std::abs(y)));
            // Record only jumps that escaped the ordinary interpolation
            // test, including those admitted by a charge-based allowance.
            // A changing contact current can ride on top of a jump.
            // The stages need not agree to 0.1% when charge, rather
            // than current, admitted the step.
            if (defect > factor*tol &&
                ((allow_jump && !dynamic[i] && abrupt(i)) || (!linear_charge && charge_floor[i] > 0)))
                exempted.push_back(i);
            if (allow_jump && !dynamic[i] && abrupt(i)) continue;
            if (!linear_charge) {
                if (charge && charge->control[i] != StageCharge::Ordinary) {
                    // A large stored charge need not correspond to any
                    // change in current. Scale on conduction alone.
                    double limit = tolerance(i,charge->conduction[i]) + 32*eps*
                        (std::abs(x[i]) + std::abs(first[i]) + std::abs(last[i]));
                    double flow = std::abs(first[i] - gamma * last[i] - charge->flow_defect[i]);
                    if (!std::isfinite(flow) || !std::isfinite(limit))
                        throw Error("E_NONFINITE", "Nonfinite current defect at " + c.names[i]);
                    error = std::max(error, flow / (factor * limit));
                    if (charge->control[i] == StageCharge::Conduction) continue;
                }
                tol += charge_floor[i];
            }
            if (defect > factor*tol && can_report && std::nextafter(t,end) == end &&
                ramp_junction(i,t,end)) {
                unresolved_ramps.push_back(i);
                error = std::max(error, 0.75); // stay on consecutive timestamps
                continue;
            }
            error = std::max(error, defect / (factor * tol));
        }
        mark(Profile::State);
        // A DC offset can dwarf a terminal voltage. Check physical drops
        // and requested differences directly. Prefer stage increments
        // before rounding back to absolute voltages, except when the
        // requested signal can depend on a projected algebraic state.
        for (auto [p,n] : drops) {
            if (!unresolved_ramps.empty() && std::any_of(unresolved_ramps.begin(),unresolved_ramps.end(),
                    [&](int i) { return i == p || i == n; })) continue;
            double start = x[p] - x[n];
            double a = first[p] - first[n], b = last[p] - last[n];
            if (limits.projects()) {
                a = (observed_first[p] - observed_first[n]) - start;
                b = (observed_last[p] - observed_last[n]) - start;
            }
            double tol = tolerance(p, std::max(std::abs(start), std::abs(start+b)));
            double defect = std::abs(a-gamma*b);
            // An algebraic jump may exceed only the differential allowance.
            if (allow_jump && !limits.supported() && defect > factor*tol) {
                bool jump_p = !dynamic[p] && abrupt(p) && last[p] != 0;
                bool jump_n = !dynamic[n] && abrupt(n) && last[n] != 0;
                if (jump_p) exempted.push_back(p);
                if (jump_n) exempted.push_back(n);
                if (jump_p || jump_n) continue;
            }
            error = std::max(error, defect / (factor * tol));
        }
        mark(Profile::Difference);
        for (auto [i,k] : drivers) drive[i] = 0;
        for (auto [i,k] : drivers) drive[i] = std::max(drive[i], std::abs(forcing[k]));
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
        if (!linear_charge && growth_limit > 0) {
            for (const Query* q : sampled_charge) if (q->to > t && q->from < end) {
                int i = q->index;
                double tol = tolerance(i,std::max(std::abs(x[i]), std::abs(x[i]+last[i])));
                double change = (1-gamma)*std::abs(first[i]-gamma*last[i]);
                integral_error = std::max(integral_error, change/tol);
            }
        }
        for (const auto& [p,n,transistor,stored,gate,swing,mean_h,prior,rate] : probes) {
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
            double absolute = tolerance(p,0);
            double limit = relative * excursion +
                           32 * eps * roundoff + 0.02 * c.opt.rtol * absolute;
            if (!transistor) {
                // A controlled voltage can itself be a derivative, e.g.
                // the drop across a coupled winding. Near an extremum its
                // displacement vanishes as h² but charge roundoff grows as
                // 1/h. Use only recent accepted motion of this difference.
                // A quiescent controller has no extra allowance.
                limit += std::min(absolute, 0.01*swing);
            } else {
                // Relative curvature alone asks for vanishing h at
                // every turning point and for x ~ t² after a ramp.
                // Use recent motion of this differential, plus local
                // forcing for same-direction accelerating increments.
                // Preserve the quiet-start check for sign reversals.
                double neighbor = 0;
                if (std::signbit(a) == std::signbit(b) && std::abs(a) < gamma * std::abs(b)) {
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
                if (gate >= 0)
                    limit = std::max(limit, std::min(0.05*c.opt.atol, relative*swing));
                limit += std::min(c.opt.atol, 2*c.opt.rtol*swing +
                                  0.5*std::sqrt(c.opt.rtol)*neighbor);
            }
            double defect = a - gamma*b;
            double guard = std::abs(defect) / limit;
            // Beyond the stage pole D/h^2 can look constant again.
            // Subtract the previous endpoint slope to remove any affine
            // drift. For a scalar mode (1-gamma)*(a-r*rate) =
            // -(1-gamma*z)*D, so the sign test excludes that alias.
            if (transistor && growth_limit > 0 && prior != 0 && guard > error) {
                double bend = a - r*rate;
                if (std::signbit(bend) != std::signbit(defect) &&
                    std::min(std::abs(bend), std::abs(defect)) > 32*eps*roundoff) {
                    double change = std::abs(defect - prior*(r*r));
                    double curvature_error = change / (std::abs(defect)*growth_limit);
                    guard = std::min(guard, std::max(curvature_error,integral_error));
                }
            }
            error = std::max(error, guard);
        }
        if (controlled && !probes.empty())
            error = std::max(error, current_defect(x));
        mark(Profile::Feedback);
        // The level-1 forward-body continuation clips at Vsb = -2*phi.
        // A kink between samples may be the only place the channel turns on.
        for (auto d : body_effect) {
            double sign = d->kind == Kind::NMOS ? 1 : -1;
            for (int k : {d->pin[0], d->pin[2]}) {
                double start = sign * (get(x,k) - get(x,d->pin[3])) + 2*d->model.phi;
                double finish = start + sign * (get(last,k) - get(last,d->pin[3]));
                if ((start < 0) != (finish < 0) && std::min(std::abs(start), std::abs(finish)) > c.opt.atol)
                    error = std::max(error, 3.0);
            }
        }
        mark(Profile::Body);
        // A MOS can be off at the start and internal stage, then
        // conducting at Vds=0 at the end. All three samples report zero.
        // Test the static KCL chord against BOTH endpoint tangents. F
        // uses the same excitation time at each end to cancel the source.
        if (nonlinear) {
            for (const System* sptr : {&accepted, &sys}) {
                for (int i = 0; i < c.nodes; ++i) {
                    double start = accepted.f[i] - forcing[i];
                    rhs[i] = start - sys.f[i];
                    scale[i] = c.opt.atol * 1e-3 + c.opt.rtol * (std::abs(start) + std::abs(sys.f[i]));
                }
                for_each_df(*sptr, [&](int r, int col, double val) {
                    if (r >= c.nodes) return;
                    rhs[r] += val * last[col];
                    double reference = col < c.nodes ? x[r] : 0;
                    double physical = std::abs(x[col] - reference) + std::abs(last[col]);
                    double magnitude = std::abs(x[col]) + std::abs(last[col]);
                    scale[r] += std::abs(val) *
                        (c.opt.rtol * physical + 64 * eps * magnitude);
                });
                if (sptr == &accepted && retain_history)
                    std::copy_n(rhs.begin(), c.nodes, current_defect_history.begin());
                for (int i = 0; i < c.nodes; ++i) {
                    error = std::max(error, std::abs(rhs[i]) / (8 * scale[i]));
                }
            }
        }
        mark(Profile::Chord);
        // For smooth motion the relative error in the secant slope
        // can reach h |y''/y'| / 2 at a crossing. The ODE stage defect
        // above estimates this times |b| * factor / 4. Target sqrt(rtol)/8
        // on requested voltage brackets, up to 8x finer in h than the
        // ordinary value test. Leave jumps and tiny contacts to Meter.
        if (error <= 1 && !allow_jump && !crossings.empty()) {
            const double relative = std::sqrt(c.opt.rtol) / 32;
            for (auto [q,direction,level] : crossings) {
                if (end < q->from || t > q->to) continue;
                double start = read(x,*q);
                double b = limits.projects() ? read(observed_last,*q) - start : read(last,*q);
                bool hit = direction == Metric::Rise ? start < level && start+b >= level
                                                     : start > level && start+b <= level;
                if (!hit) continue;
                double tol = tolerance(q->index,std::abs(level));
                double roundoff = 32 * eps * (std::abs(get(x,q->index)) + std::abs(get(x,q->negative)));
                if (std::abs(b) <= 5*tol + roundoff) continue;
                double a = limits.projects() ? read(observed_first,*q) - start : read(first,*q);
                double limit = factor * std::max(tol / 64, relative * std::abs(b)) + roundoff;
                double slope_error = std::abs(a - gamma*b) / limit;
                if (slope_error > 1 && can_report && std::nextafter(t,end) == end &&
                    (ramp_junction(q->index,t,end) || ramp_junction(q->negative,t,end))) {
                    unresolved_ramps.push_back(std::max(q->index,q->negative));
                    continue;
                }
                if (slope_error > 1) error = std::max(error, slope_error);
            }
        }
        mark(Profile::Crossing);
        return error;
    }

    void commit(Vec& x, double t, double end, bool at_corner) {
        // A tiny voltage difference across a large conductance can round
        // to zero even when the linear solve has small backward error.
        // Verify the actual terminal balance at the rounded endpoint.
        if (!nonlinear) {
            for (int i = 0; i < c.size(); ++i) state[i] = x[i] + last[i];
            for (auto [node,value] : prescribed) state[node] = value;
            evaluate(state, end, end, sys, &currents);
            for (auto d : voltage_branches) if (d->kind == Kind::V) {
                double scale = std::abs(get(state,d->pin[0])) + std::abs(get(state,d->pin[1]));
                double limit = c.opt.atol + 64 * eps * scale;
                double residual = sys.f[d->branch];
                if (!(std::abs(residual) <= limit))
                    throw Error("E_RESIDUAL", "At " + number(end) + " s, KVL residual at " +
                        d->name + " is " + number(residual) + " V, limit " + number(limit) + " V.");
            }
        }
        double alpha = 1 / (gamma * (end - t));
#ifdef MIRCH_OSDI
        // All voltages and branch currents, including the private contact
        // drops and signs of zero, must have returned to the starting state.
        if (quiet && !std::memcmp(x.data(),state.data(),x.size()*sizeof(double))) {
            repeat_h = end-t;
            repeat_currents = currents;
        }
#endif
        // Check rounded KCL in scratch storage so the endpoint remains
        // a pristine tangent for the next trial, including any retries.
        std::copy_n(sys.f.begin(), c.nodes, rhs.begin());
        std::fill(scale.begin(), scale.end(), 0);
        if (linear_charge) {
            for_each_dq(sys, [&](int r, int col, double val) {
                if (r >= c.nodes) return;
                double delta = last[col] - ratio * first[col];
                double term = alpha * val * delta;
                rhs[r] += term;
                currents[r] += std::abs(term);
                scale[r] += alpha * std::abs(val) *
                            (std::abs(last[col]) + ratio * std::abs(first[col]));
            });
        } else {
            for (int i = 0; i < c.nodes; ++i) {
                double term = alpha * (delta_q[i] - ratio * stage_q[i]);
                rhs[i] += term;
                currents[i] += std::abs(term);
                scale[i] = differential(i)
                    ? alpha * (std::abs(delta_q[i]) + ratio*std::abs(stage_q[i]))
                    : alpha * (std::abs(sys.q[i]) + std::abs(accepted.q[i]));
            }
        }
        for (int i = 0; i < c.nodes; ++i) {
            double limit = 0.5 * (1e-3 * c.opt.atol + c.opt.rtol * currents[i]) +
                           64 * eps * scale[i];
            if (!std::isfinite(limit) || !(std::abs(rhs[i]) <= limit)) {
                if (is_thermal_node(c,i))
                    throw Error("E_RESIDUAL", "At " + number(end) + " s, heat imbalance at " +
                        c.names[i] + " is " + number(rhs[i]) + " W, limit " + number(limit) +
                        " W. Check the thermal time constants and conditioning.");
                throw Error("E_RESIDUAL", "At " + number(end) + " s, KCL residual at " +
                    c.names[i] + " is " + number(rhs[i]) + " A, limit " + number(limit) +
                    " A. Check unresolved voltage differences and conditioning.");
            }
        }
        if (charge) charge->capture(x,first,last);
        // Reuse only on a smooth continuation, after acceptance. A large
        // swing, an excitation corner or differential-charge arithmetic
        // invalidates this local expansion. Charge includes split storage.
        if (retain_history && !at_corner && choices.empty()) {
            double swing = 0;
            for (int i = 0; i < c.nodes; ++i) swing = std::max(swing, std::abs(last[i]));
            if (swing > c.opt.atol && swing <= .01) {
                for (int i = 0; i < c.nodes; ++i) charge_defect_history[i] = -delta_q[i];
                for_each_dq(accepted, [&](int i, int j, double v) {
                    if (i < c.nodes) charge_defect_history[i] += v * last[j];
                });
                history_h = end - t;
            }
        }
        if (nonlinear) std::swap(accepted, sys);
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
        prior_h = at_corner || probes.empty() ? 0 : end-t;
        for (auto& [p,n,transistor,stored,gate,swing,mean_h,prior,rate] : probes) {
            double a = get(first,p)-get(first,n), b = get(last,p)-get(last,n);
            prior = a - gamma*b;
            rate = b - ratio*a; // Endpoint rate times gamma*h for a linear storage state.
            // Retain recent motion for its physical duration. A sudden
            // cluster of tiny accepted steps near a corner should not erase
            // it. At uniform h this is a 7/8 decay per accepted step.
            double h = end - t;
            double retention = mean_h ? 1 / (1 + h/mean_h/7) : 0;
            double motion = std::abs(b);
            if (gate >= 0)
                motion = std::max(motion, port_motion[gate]);
            swing = retention*swing + motion;
            if (motion) mean_h += (h-mean_h)*(motion/swing);
        }
        if (observed_last.empty()) x.swap(state);
        else {
            x.swap(observed_last);
            invalidate_limit();
        }
    }
};
} // namespace

static void integrate(const Circuit& original, const Sample& sample, Stats& stats,
                      const std::function<void(double,const Vec&,const Vec&)>& observer,
                      const Sample& jump, const Sample& unresolved, InitialTangent* tangent,
                      StageCharge* charge = nullptr, Profile* profile = nullptr) {
    std::unique_ptr<Circuit> released;
    Vec x;
    {
        Timer timer(profile ? &profile->initial : nullptr);
        if (original.prebias) {
            if (tangent || observer)
                throw Error("E_SENSITIVITY","Prebias needs derivatives of the solved clamp currents.");
            released = std::make_unique<Circuit>(original);
            x = prebias_start(*released,stats);
        } else if (original.opt.given) x = initial(original, stats, tangent);
        else x = transient_bias(original, stats);
    }
    const Circuit& c = released ? *released : original;
    stats.method = charge ? "sdirk2-charge" : "sdirk2";
    SlopeCorners limits(c);
    Integrator step(c, stats, limits.projects(), charge, profile);
    auto verify = step.has_feedback() ? regeneration_check(c,stats) : Sample{};
    if (step.needs_projection_check() && !limits.supported()) check_open_motion(c);
    if (observer && limits.projects())
        throw Error("E_SENSITIVITY", "This storage constraint needs an instantaneous algebraic output derivative.");
    sample(0, x);
    double t = 0, corner = step.boundary(t);
    double h = std::min(step.maxstep(), corner);
    double jump_span = h, previous_corner = 0;
    double probe = infinity;
    bool restart = true, marker = false;
    int retries = 0;
    while (t < c.opt.stop) {
        if (stats.steps >= c.opt.maxsteps)
            throw Error("E_STEPS", "Transient step limit reached at " + number(t) +
                        " s. Check tolerances, source intervals and maxstep.");
        if (restart && !retries && limits.update(t,x,stats)) {
            step.invalidate_limit();
            if (tangent) throw Error("E_SENSITIVITY",
                "Source slope change at " + number(t) + " s requires a one-sided derivative.");
            if (jump) jump(t,x);
            else marker = true;
        }
        // Avoid leaving a tiny trailing interval immediately before an edge.
        double span = corner - t;
        double end = t+h >= corner ? corner : t + (span < 1.1*h ? 0.5*span : h);
        end = std::min({end, corner, probe});
        probe = infinity;
        if (!(end > t)) {
            if (!limits.supported() && std::any_of(c.devices.begin(), c.devices.end(),
                    [](const Device& d) { return d.source.wave == Wave::Sin; }))
                throw Error("E_TIME_RESOLUTION", "Cannot advance at " + number(t) +
                    " s. Instantaneous SIN derivatives are unavailable for this topology. "
                    "Check ideal voltage sources forcing capacitor loops or current sources driving inductive islands.");
            throw Error("E_TIME_RESOLUTION", "Cannot advance transient time at " + number(t) +
                        " s. Widen source edges or shorten the simulation.");
        }
        h = end - t;
        double jump_limit = restart ? std::max(c.opt.rtol * jump_span, 16 * eps * t) : 0;
        double error;
        try {
            error = step.attempt(x, t, end, h <= jump_limit, limits,
                !charge && !observer && !tangent && !restart && !retries, bool(unresolved));
        } catch (const Error& e) {
            if (e.code != "E_NEWTON" && e.code != "E_DEVICE" && e.code != "E_SINGULAR" &&
                e.code != "E_BACKWARD" && e.code != "E_NONFINITE") throw;
            ++stats.rejected;
            if (profile) {
                if (e.code == "E_NEWTON") ++profile->newton_retries;
                else ++profile->other_solve_retries;
            }
            if (++retries >= 24 || t + h/4 == t)
                throw Error(e.code, "At " + number(t) + " s with h=" + number(h) + " s. " + e.what());
            if (e.code == "E_NEWTON" && step.retry_storage(x)) continue;
            h *= 0.25;
            continue;
        }
        if (error > 1) {
            ++stats.rejected;
            if (profile) ++profile->rejected[step.dominant];
            // A quiet bias can have sub-ulp motion. Give the first
            // rejected interval one chance to resolve its curvature
            // before making the charge subtraction still smaller.
            if (!retries && step.has_feedback() && step.retry_storage(x)) {
                ++retries;
                continue;
            }
            if (std::nextafter(t,end) == end)
                throw Error("E_TIME_RESOLUTION", "Transient error test needs a time between " +
                            number(t) + " and " + number(end) + " s. Widen source edges or shorten the run.");
            if (++retries >= 32)
                throw Error("E_STEP", "Transient error test failed at " + number(t) +
                            " s, scaled error " + number(error) + ". Check source slopes and tolerances.");
            // A post-corner algebraic displacement just above tolerance
            // can keep the same error as h shrinks. A quadratic controller
            // can then exhaust all retries before the short-step jump test.
            double shrink = std::max(0.1, 0.85 / std::sqrt(error));
            if (jump_limit > 0 && h > jump_limit && !limits.supported() &&
                retries >= 8 && shrink > 0.5)
                h = std::max(0.1*h, 0.9*jump_limit);
            else h *= shrink;
            // A fractional reduction of a two-ulp step can round back
            // to the same rejected endpoint. Always try a strict interior
            // timestamp before declaring that the grid is exhausted.
            if (!(t+h < end)) h = std::nextafter(end,t)-t;
            if (!(t+h > t)) h = std::nextafter(t,end)-t;
            continue;
        }
        if (restart && !limits.supported()) {
            probe = step.charge_probe(t,end);
            if (probe < end) {
                ++stats.rejected;
                if (profile) ++profile->probe_retries;
                ++retries;
                continue;
            }
        }
        if (unresolved) step.report_unresolved(end,unresolved,restart && !limits.supported());
        if (marker) {
            // A flat sample consumer requires strictly increasing times.
            double after = std::nextafter(t,end);
            if (after < end) sample(after,x);
            marker = false;
        }
        step.commit(x, t, end, end == corner);
        if (verify) verify(end,x);
        if (observer) step.observe(end, observer);
        ++stats.steps;
        if (profile) ++profile->accepted[step.dominant];
        retries = 0;
        t = end;
        sample(t, x);
        restart = t == corner;
        if (restart && t < c.opt.stop) {
            corner = step.boundary(t);
            jump_span = std::min(corner - t, t - previous_corner);
            previous_corner = t;
        }
        double growth = error == 0 ? 5 : std::clamp(0.85 / std::sqrt(error), 0.5, 5.0);
        h = std::min(step.maxstep(), h * growth);
    }
}
Results stage_charge(const Circuit& c, Stats& stats) {
    StageCharge charge(c);
    Meter meter(c);
    integrate(c, [&](double t, const Vec& x) { meter.sample(t,x,&charge.mean); }, stats, {},
              [&](double t, const Vec& x) { meter.jump(t,x); },
              [&](double t, const Vec& x) { meter.unresolved(t,x); }, nullptr, &charge);
    return meter.finish();
}

void transient_stages(const Circuit& c, const Sample& sample, Stats& stats,
                      const std::function<void(double,const Vec&,const Vec&)>& observer,
                      InitialTangent* tangent, const Sample& unresolved) {
    integrate(c, sample, stats, observer, {}, unresolved, tangent);
}

void transient(const Circuit& c, const Sample& sample, Stats& stats,
               const Sample& jump, const Sample& unresolved) {
    transient(c,sample,stats,jump,unresolved,nullptr);
}

void transient(const Circuit& c, const Sample& sample, Stats& stats,
               const Sample& jump, const Sample& unresolved, TransientProfile* profile) {
    integrate(c, sample, stats, {}, jump, unresolved, nullptr, nullptr, profile);
}
} // namespace mirch
