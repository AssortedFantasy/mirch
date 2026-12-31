#include "analysis.hpp"
#include "step_budget.hpp"
#include "winding_kcl.hpp"
#include "junction_diode.hpp"
#include "commutation.hpp"
#include "driven_overdrive.hpp"
#include "bias_hold.hpp"
#include "stack_charge.hpp"
#include "shooting.hpp"
#include "meter.hpp"
#include "mos_steps.hpp"
#include "power.hpp"
#include "device_plan.hpp"
#include "bsim_stall.hpp"
#include "differential_charge.hpp"
#include "wide_float.hpp"
#include "compiled_plan.hpp"
#include "corner.hpp"
#include "driven_capacitor.hpp"
#include "coil.hpp"
#include "sine.hpp"
#include "regeneration.hpp"
#include "prebias.hpp"
#include "dc.hpp"
#include "dc_balance.hpp"
#include "bipolar_drive.hpp"
#include "nodal_linear.hpp"
#include "profile.hpp"
#include "switches.hpp"
#include "vswitch.hpp"
#include "behavior_events.hpp"
#include "transient_feedback.hpp"
#include "step_curvature.hpp"
#include "contact_scale.hpp"
#include "node_groups.hpp"

#include <algorithm>
#include <functional>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <numeric>
#include <optional>
#include <sstream>

namespace mirch {
namespace {

// L-stable SDIRK2 on Q' = -F. Both stages use G + C/(gamma*h).
// dQ1 = -gamma*h*F1, dQ2 = ratio*dQ1 - gamma*h*F2.
// All deltas are relative to the last ACCEPTED point.
using sdirk::gamma;
using sdirk::ratio;
using sdirk::factor;
using sdirk::nonlinear_storage;
constexpr double eps = std::numeric_limits<double>::epsilon();

string number(double v) {
    std::ostringstream out;
    out << std::setprecision(17) << v;
    return out.str();
}

// An independent grounded voltage source has an algebraic branch current.
// Its quadrature is the one used by both SDIRK stage equations, so charge
// displacement over a complete accepted step telescopes exactly up to KCL
// residuals. Point measurements still require ordinary current interpolation.
struct StageCharge {
    vector<int> measured;
    Vec mean;

    explicit StageCharge(const Circuit& c) : mean(c.size()) {
        vector<bool> grounded(c.size());
        for (const auto& d : c.devices)
            if (d.kind == Kind::V && (d.pin[0] < 0) != (d.pin[1] < 0))
                grounded[d.branch] = true;
        for (const auto& q : c.queries) if (q.current && !q.power && q.area()) {
            if (q.device_current >= 0 || q.from != 0 || q.to != c.opt.stop ||
                q.negative >= 0 || !grounded.at(q.index))
                throw Error("E_MEASURE", "--stage-charge requires full-window current integrals "
                            "of grounded independent voltage sources. Check " + q.name + ".");
            measured.push_back(q.index);
        }
        if (measured.empty())
            throw Error("E_MEASURE","--stage-charge needs a full-window source current integral.");
    }

    void capture(const Vec& x, const Vec& first, const Vec& last) {
        for (int i : measured)
            mean[i] = std::lerp(x[i] + first[i], x[i] + last[i], gamma);
    }
};

using Profile = TransientProfile;
using Timer = TransientTimer;

class Integrator {
    const Circuit& c;
    Stats& stats;
    AlgebraicStacks stacks{c,stats.dc_floating};
    ContactScale contact_scale{c};
    Profile* profile;
    DevicePlan plan{c};
    std::unique_ptr<DCBalance> balance = DCBalance::currents(c);
    NodalLinear linear;
    System sys, accepted;
    Vec currents;
#ifdef MIRCH_BSIM4
    Vec charge_scale;
#endif
    vector<std::pair<int,int>> supply_ties;
    vector<std::pair<int,int>> negative_contacts;
    bool compact_driver = false;
    vector<std::pair<int,int>> contact_charges; // external pin and intrinsic node
#ifdef MIRCH_OSDI
    vector<bool> cmg_contact_row;
    Vec contact_roundoff;
    struct Contact { int pin, internal, drop; };
    vector<Contact> cmg_contacts;
    bool can_repeat = false, quiet = false;
    double repeat_h = 0;
    Vec repeat_currents;
#endif
    Vec first, last, rhs, state, forcing, scale, stage_q, delta_q, charge_floor;
    Vec linear_tail, trial_tail;
    StageCharge* charge;
    const SlopeCorners* cutset = nullptr;
    WindingKCL branch_kcl = winding_branch_kcl(c);
    DrivenWindingKCL driven_kcl{c};
    DrivenOverdrive gate_bias{c};
    // An RC filter with a weak neutral return can carry large winding
    // currents. KCL summed over the filter cancels every internal branch.
    // Correct its sum using changes from the accepted point, so one ulp
    // of an absolute winding current cannot drive a fictitious neutral
    // voltage. The original row residuals still decide convergence.
    struct Filter {
        int neutral = -1;
        vector<int> rows;
        vector<std::pair<int,double>> boundary;
    };
    vector<Filter> filters;
    bool switched_windings = false;
    Vec filter_tail;
    vector<int> filter_variables;

    void prepare_filters(bool switched = false) {
        const bool winding = switched && winding_storage_only(c);
        NodeGroups groups(c.nodes+1);
        for (const auto& d : c.devices) {
            int p = d.pin[0], n = d.pin[1];
            if (d.kind == Kind::L) continue;
            // A relay is a fixed resistor between events. Include its
            // entire resistive return in the sum, even across a contact.
            if (d.kind == Kind::R && d.branch < 0 && (!d.model.relay || winding)) {
                if (p >= 0 && n >= 0) groups.join(p+1,n+1);
                continue;
            }
            if (d.kind == Kind::C) {
                groups.join(p+1,n+1);
                continue;
            }
            auto exclude = [&](int i) { if (i >= 0 && i < c.nodes) groups.join(0,i+1); };
            for (int i : d.pin) exclude(i);
            if (d.physics) for (int i : d.physics->resolved_pins) exclude(i);
#ifdef MIRCH_OSDI
            if (d.osdi_binding) for (int i : d.osdi_binding->pins) exclude(i);
#endif
        }
        vector<int> index(c.nodes+1,-1);
        for (int i = 0; i < c.nodes; ++i) if (int root = groups.find(i+1)) {
            if (index[root] < 0) {
                index[root] = filters.size();
                filters.emplace_back();
            }
            filters[index[root]].rows.push_back(i);
        }
        for (const auto& d : c.devices) if (d.kind == Kind::L || d.kind == Kind::R) {
            for (int k : {0,1}) if (int root = groups.find(d.pin[k]+1)) {
                if (root == groups.find(d.pin[1-k]+1)) continue;
                auto& f = filters[index[root]];
                if (d.kind == Kind::R) f.boundary.emplace_back(d.pin[k],1/d.value);
                else {
                    f.boundary.emplace_back(d.branch,k ? -1. : 1.);
                    if (f.neutral == -1) f.neutral = d.pin[k];
                    else if (f.neutral != d.pin[k]) f.neutral = -2;
                }
            }
        }
        std::erase_if(filters,[&](const Filter& f) {
            // In a switched network retain only a neutral node with
            // a fixed return and multiple current-carrying windings.
            int windings = 0;
            bool shunt = false;
            for (auto [i,v] : f.boundary) {
                if (i < c.nodes) shunt = true;
                else ++windings;
            }
            return !windings || !shunt || (switched &&
                (windings<2 || f.neutral<0 || (!winding && f.rows.size()!=1)));
        });
        if (filters.empty()) return;
        switched_windings = winding;
        // Replace KCL at the shared winding terminal, regardless of
        // netlist order. Otherwise the absolute residual at that node
        // reintroduces the rounded difference of the two currents.
        if (switched) for (auto& f : filters)
            std::iter_swap(f.rows.begin(),std::find(f.rows.begin(),f.rows.end(),f.neutral));
        filter_tail.resize(c.size());
        vector<bool> seen(c.size());
        for (const auto& f : filters) for (auto [j,v] : f.boundary) if (!seen[j]) {
            seen[j] = true;
            filter_variables.push_back(j);
        }
    }

    void filter_increments(const Vec& dx) {
        for (const auto& f : filters) {
            long double sum = 0;
            for (auto [j,v] : f.boundary) sum -= v*dx[j];
            for (int i : f.rows) if (i != f.rows.front()) sum -= rhs[i];
            rhs[f.rows.front()] = sum;
        }
    }
    struct Threshold { const Query* query; Metric direction; double level; };
    vector<Threshold> crossings;
    bool solved_integrals = false;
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
    enum class ContactTest { None, Integral, Sample };
    struct Port {
        int branch;
        std::array<int,2> pin;
        ContactTest contact = ContactTest::None;
    };
    vector<Port> charge_ports;
    enum CurrentTest { Ordinary, Conduction, Both, DifferentialPort };
    vector<CurrentTest> current_test;
    Vec flow_defect, conduction, flow_roundoff;
    struct JunctionContact { int node = -1; double resistance = 0; };
    vector<JunctionContact> junction_contacts;
    vector<std::pair<int,double>> source_points;
    Vec junction_capacitance, junction_floor, differential_budget;
    bool bipolar_ports = false;
    struct SenseVoltage { int node, pin, branch; double gain; bool crossed = false; };
    vector<SenseVoltage> senses;
    vector<bool> dynamic;
    const vector<std::pair<int,int>> rate_inputs = BehaviorRate::voltage_inputs(c);
    vector<int> exempted;
    vector<int> unresolved_ramps;
    bool nonlinear = false, controlled = false;
    std::optional<sdirk::Feedback> feedback;
    DrivenCapacitor driven;
    bool linear_charge = true, plate_charge = false;
    bool time_varying_charge = false;
    vector<const Device*> coils;
    vector<double> extra_breaks;
    vector<const Device*> storage_sources;
    const vector<BehaviorRate>& rates;
    vector<const Device*> clock_laws;
    Vec clock_values, clock_start, clock_distances;
    Vec observed_first, observed_last;
    Vec control_first, control_last;
    double motion_step = infinity;
    sine::Steps sine_steps;

    bool direct = use_compiled_plan(c);

    // Across a degree-two junction between sources and lifted contacts,
    // KCL makes both currents identical up to sign. A series offset or
    // zero-volt sensor must see the same terminal charge as its driver.
    // Walk each chain once from each end, preserving branch orientations.
    void prepare_charge_ports() {
        auto series = [](const Device& d) {
            return d.kind == Kind::V || (d.kind == Kind::R && d.branch >= 0);
        };
        bool floating = false, contacts = false;
        for (auto d : voltage_branches) {
            contacts |= d->kind == Kind::R;
            charge_ports.push_back({d->branch,{d->pin[0],d->pin[1]}});
            floating |= series(*d) && d->pin[0] >= 0 && d->pin[1] >= 0;
        }
        if (!floating) return;
        // A finite resistance gives the current its own charging
        // transient. Integrated terminal charge cannot bound the error
        // in a sample of this current or its corresponding voltage drop.
        vector<ContactTest> tests;
        if (contacts) {
            tests.resize(c.size());
            for (const auto& q : c.queries) if (q.current) {
                bool integral = q.area() && !q.power;
                if (integral && charge) continue;
                int i = q.index;
                if (i < 0) {
                    const auto& d = c.devices.at(q.device_current);
                    i = d.kind == Kind::R ? d.branch : d.control;
                }
                if (i >= 0)
                    tests[i] = std::max(tests[i], integral ? ContactTest::Integral : ContactTest::Sample);
            }
            for (auto probe : contact_drops(c)) tests[probe.device->branch] = ContactTest::Sample;
        }
        struct Link { int count = 0, branches[2]{}; };
        vector<Link> nodes(c.nodes);
        // Count even a sense pin as a tap. A chain must have a pure
        // two-branch KCL row at every internal node.
        for (const auto& d : c.devices) if (!series(d))
            for (int k : d.pin) if (k >= 0 && k < c.nodes) nodes[k].count = 3;
        for (size_t j = 0; j < voltage_branches.size(); ++j) {
            auto source = voltage_branches[j];
            if (!series(*source)) continue;
            for (int k : charge_ports[j].pin) if (k >= 0) {
                auto& node = nodes[k];
                if (node.count < 2) node.branches[node.count] = j;
                ++node.count;
            }
        }
        auto interior = [&](int i) { return i >= 0 && nodes[i].count == 2; };
        for (size_t j = 0; j < voltage_branches.size(); ++j) {
            auto source = voltage_branches[j];
            if (!series(*source)) continue;
            for (int terminal : {0,1}) {
                int start = source->pin[terminal];
                if (interior(start)) continue;
                int side = terminal, branch = j;
                bool contact = false;
                while (true) {
                    contact |= voltage_branches[branch]->kind == Kind::R;
                    auto& port = charge_ports[branch];
                    if (contact) port.contact = tests[port.branch];
                    port.pin[side] = start;
                    int i = voltage_branches[branch]->pin[1-side];
                    if (!interior(i)) break;
                    auto [a,b] = nodes[i].branches;
                    branch = a == branch ? b : a;
                    side = voltage_branches[branch]->pin[0] == i ? 0 : 1;
                }
            }
        }
    }

    // Grounded trees of independent voltage sources can have loaded
    // intermediate taps. For each unsampled source sum KCL over its
    // descendants. Child branch currents cancel, leaving exactly one
    // source current and the signed conduction and charge of the loads.
    void prepare_supply_trees(const vector<bool>& sampled, vector<int>* source = nullptr) {
        if (std::none_of(voltage_branches.begin(),voltage_branches.end(),[](auto d) {
                return d->kind == Kind::V && d->pin[0] >= 0 && d->pin[1] >= 0;
            })) return;
        vector<vector<int>> incident(c.nodes);
        vector<bool> seen(c.nodes), loaded(c.nodes);
        for (const auto& d : c.devices)
            if (junction_diode(d) && junction_storage(d) && d.branch >= 0 && !sampled[d.branch])
                for (int k : {d.pin[0],d.pin[1]}) if (k >= 0) loaded[k] = true;
        if (bipolar_ports)
            for (auto d : bipolars) if (nonlinear_storage(*d))
                for (int k : {d->pin[0], d->pin[1], d->pin[2]}) if (k >= 0) loaded[k] = true;
        for (size_t j=0; j<voltage_branches.size(); ++j)
            for (int k : charge_ports[j].pin) if (k >= 0) incident[k].push_back(j);
        vector<std::pair<int,int>> tree;
        for (size_t root=0; root<voltage_branches.size(); ++root) {
            auto [p,n] = charge_ports[root].pin;
            if ((p<0) == (n<0)) continue;
            int start = std::max(p,n);
            if (seen[start] || incident[start].size() == 1) continue;
            seen[start] = true;
            tree.assign(1,{start,root});
            bool valid = true;
            for (size_t j=0; j<tree.size(); ++j) {
                auto [node,incoming] = tree[j];
                auto d = voltage_branches[incoming];
                auto pins = charge_ports[incoming].pin;
                // Leave sampled, sensed and series-reduced paths alone.
                if (d->kind != Kind::V || sampled[d->branch] ||
                    d->pin[0] != pins[0] || d->pin[1] != pins[1]) valid = false;
                for (int edge : incident[node]) if (edge != incoming) {
                    auto [a,b] = charge_ports[edge].pin;
                    int next = a == node ? b : a;
                    if (next < 0 || seen[next]) { valid = false; continue; }
                    seen[next] = true;
                    tree.emplace_back(next,edge);
                }
            }
            if (!valid) continue;
            // Only change branches on paths from junction loads to
            // ground. Fold each child's KCL into its parent before the
            // parent contributes to the next sum.
            for (auto it=tree.rbegin(); it!=tree.rend(); ++it) {
                auto [node,edge] = *it;
                if (!loaded[node]) continue;
                auto& port = charge_ports[edge];
                if (source) (*source)[node] = port.branch;
                int& parent = port.pin[port.pin[0] == node ? 1 : 0];
                if (parent < 0) continue;
                supply_ties.emplace_back(parent,node);
                loaded[parent] = true;
                parent = -1;
            }
        }
    }

    // A raw stage displacement current comes from a charge difference
    // divided by h. Treating it as an instantaneous sample can collapse
    // h, even at RS = 0 when an adjoint needs the unprojected stages.
    // Use the private KCL J - i + dQ/dt = 0 to test the
    // interpolation of J independently and the displacement in coulombs.
    // Leave sampled and sensed currents on the ordinary ampere test.
    void prepare_junction_tests(const vector<bool>& sampled) {
        vector<int> source(c.nodes,-1);
        for (size_t j = 0; j < voltage_branches.size(); ++j) {
            auto d = voltage_branches[j];
            auto [p,n] = charge_ports[j].pin;
            bool driver = d->kind == Kind::V && (p < 0 || n < 0) && !sampled[d->branch];
            for (int k : {p,n}) if (k >= 0)
                source[k] = (driver && source[k] == -1) ? d->branch : -2;
        }
        prepare_supply_trees(sampled,&source);
        // A passive resistive lead can put the junction one or more
        // nodes away from the drive. Sum KCL over a lead with a single
        // unobserved grounded driver. Internal resistor currents cancel.
        // Retain every voltage and current in the actual stage solves.
        NodeGroups lead(c.nodes);
        vector<int> driver(c.nodes,-1);
        auto wire = [](const Device& d) { return d.kind == Kind::R && d.branch < 0; };
        auto junction = [&](const Device& d) {
            return junction_diode(d) && junction_storage(d) && d.branch>=0 && !sampled[d.branch];
        };
        for (const auto& d : c.devices)
            if (wire(d) && d.pin[0]>=0 && d.pin[1]>=0) lead.join(d.pin[0],d.pin[1]);
        auto exclude = [&](int i) { if (i>=0 && i<c.nodes) driver[lead.find(i)] = -2; };
        for (const auto& d : c.devices) {
            if (wire(d) || junction(d) || (d.kind == Kind::C && !driven_storage(d))) continue;
            if (d.kind == Kind::V && ((d.pin[0]<0) != (d.pin[1]<0))) {
                int p = std::max(d.pin[0],d.pin[1]);
                auto& root = driver[lead.find(p)];
                root = root == -1 && source[p] == d.branch ? p : -2;
                continue;
            }
            for (int i : d.pin) exclude(i);
            if (d.physics) for (int i : d.physics->extra_pins) exclude(i);
#ifdef MIRCH_OSDI
            if (d.osdi_binding) for (int i : d.osdi_binding->pins) exclude(i);
#endif
        }
        for (const auto& q : c.queries) if (q.device_current >= 0) {
            const auto& d = c.devices[q.device_current];
            if (wire(d)) exclude(d.pin[0]>=0 ? d.pin[0] : d.pin[1]);
        }
        vector<bool> used(c.nodes);
        for (const auto& d : c.devices) {
            if (!junction(d)) continue;
            if (current_test.empty()) {
                current_test.resize(c.size());
                conduction.resize(c.size());
            }
            charge_ports.push_back({d.branch,{-1,d.physics_start}});
            current_test[d.branch] = Both;
            if (double r = junction_resistance(d,c.opt.temp_c+273.15); r > 0) {
                if (junction_contacts.empty()) junction_contacts.resize(c.size());
                junction_contacts[d.branch] = {d.physics_start,r};
            } else junction_floor.resize(c.nodes);
            // Add the same signed KCL to a single grounded driver to
            // eliminate i there too, regardless of junction polarity.
            for (int side : {0,1}) {
                int pin = d.pin[side];
                if (pin < 0) continue;
                if (source[pin] < 0) {
                    pin = driver[lead.find(pin)];
                    if (pin < 0) continue;
                    used[pin] = true;
                }
                current_test[source[pin]] = Both;
                (side ? negative_contacts : contact_charges).emplace_back(pin,d.physics_start);
            }
        }
        for (auto [parent,child] : supply_ties) current_test[source[parent]] = Both;
        // A coupling capacitor can be the only load on this lead.
        // Sum its displacement current into the driver test too. The
        // RC group excludes sensed currents and multiple sources.
        for (const auto& d : c.devices) if (d.kind == Kind::C) {
            for (int pin : {d.pin[0],d.pin[1]}) if (pin >= 0) {
                int root = driver[lead.find(pin)];
                if (root < 0 || pin == root) continue;
                if (current_test.empty()) {
                    current_test.resize(c.size());
                    conduction.resize(c.size());
                }
                current_test[source[root]] = Both;
                used[root] = true;
            }
        }
        for (int i = 0; i<c.nodes; ++i) {
            int p = driver[lead.find(i)];
            if (p>=0 && p!=i && used[p]) contact_charges.emplace_back(p,i);
        }
    }

    template<bool absolute = false, class... Fields>
    void sum_contacts(Fields&... fields) const {
        for (auto [pin,inner] : contact_charges) ((fields[pin] += fields[inner]),...);
        for (auto [pin,inner] : negative_contacts) ((fields[pin] += absolute ? fields[inner] : -fields[inner]),...);
        for (auto [parent,child] : supply_ties) ((fields[parent] += fields[child]),...);
    }

    // A behavioral source driving only insulated level-1 gates carries
    // precisely their displacement current. Use the usual charge defect
    // at the gate, keeping the conduction test, terminal voltage tests
    // and both physical KCL checks. The moving source pin can carry a
    // much larger unrelated charge and must not enter the allowance.
    void prepare_gate_tests(const vector<bool>& sampled) {
        vector<const Device*> driver;
        for (const auto& d : c.devices) {
            if (!d.physics || !d.physics->behavior || d.branch<0 || sampled[d.branch] ||
                d.physics->guarded || d.physics->reads_time || d.pin[0]<0 || d.physics_count) continue;
            if (driver.empty()) driver.resize(c.nodes);
            driver[d.pin[0]] = &d;
        }
        if (driver.empty()) return;
        vector<bool> charged(c.nodes);
        for (const auto& d : c.devices) {
            for (int j=0; j<4; ++j) {
                const int i = d.pin[j];
                if (i<0 || i>=c.nodes || !driver[i] || (j==0 && driver[i]==&d)) continue;
                if (j==1 && (d.kind==Kind::NMOS || d.kind==Kind::PMOS) && !d.physics &&
                    d.model.level==1 && d.pin[2]==driver[i]->pin[1]) {
                    if (d.model.cgs || d.model.cgd) charged[i] = true;
                } else driver[i] = nullptr;
            }
            if (d.physics) for (int i : d.physics->extra_pins)
                if (i>=0 && i<c.nodes) driver[i] = nullptr;
#ifdef MIRCH_OSDI
            if (d.osdi_binding) for (int i : d.osdi_binding->pins)
                if (i>=0 && i<c.nodes) driver[i] = nullptr;
#endif
        }
        for (int i=0; i<c.nodes; ++i) if (driver[i] && charged[i]) {
            if (current_test.empty()) {
                current_test.resize(c.size());
                conduction.resize(c.size());
            }
            current_test[driver[i]->branch] = Both;
            charge_ports.push_back({driver[i]->branch,{i,-1}});
        }
    }

    // A large stationary Q can hide a small changing conduction load
    // under the displacement allowance. Check the conductive component
    // independently for every observed grounded source current. A
    // sampled integral still needs the ordinary current test as well.
    void prepare_current_tests() {
        vector<bool> sampled(c.size());
        // A grounded driver's displacement can be tested in coulombs
        // outside the brackets of point requests. Keep full interpolation
        // for continuous reductions, sensed branches and private contacts.
        vector<bool> point_driver;
        if (std::any_of(c.queries.begin(),c.queries.end(),[](const Query& q) {
                return q.current && q.metric == Metric::Value && q.index >= 0;
            })) {
            point_driver.resize(c.size());
            for (auto d : voltage_branches)
                if (d->kind == Kind::V && ((d->pin[0]<0) != (d->pin[1]<0)))
                    point_driver[d->branch] = true;
        }
        for (const auto& q : c.queries) {
            if (!q.current || (charge && !q.power && q.area())) continue;
            // Reading i(F) also reads its sensor current.
            int i = q.index >= 0 ? q.index : c.devices.at(q.device_current).control;
            if (i < 0) continue;
            if (q.metric == Metric::Value && q.index >= 0 && point_driver[i])
                source_points.emplace_back(i,q.at);
            else sampled.at(i) = true;
        }
        std::sort(source_points.begin(),source_points.end());
        // An unloaded grounded H output is an algebraic measurement of
        // its controlling branch. A feedback or storage load needs its
        // own voltage test, even if its local capacitance vanishes.
        if (std::any_of(voltage_branches.begin(),voltage_branches.end(),
                        [](auto d) { return d->kind == Kind::H; })) {
            vector<int> users(c.nodes), terminal(c.size(),-1);
            auto count = [&](const auto& pins) {
                for (int k : pins) if (k >= 0 && k < c.nodes) ++users[k];
            };
            for (const auto& d : c.devices) {
                count(d.pin);
                if (d.physics) count(d.physics->resolved_pins);
#ifdef MIRCH_OSDI
                if (d.osdi_binding) count(d.osdi_binding->pins);
#endif
            }
            for (size_t j=0; j<voltage_branches.size(); ++j) {
                auto [p,n] = charge_ports[j].pin;
                if (voltage_branches[j]->kind == Kind::V && (p < 0) != (n < 0))
                    terminal[charge_ports[j].branch] = std::max(p,n);
            }
            for (auto d : voltage_branches) if (d->kind == Kind::H && d->control >= 0 &&
                (d->pin[0] < 0) != (d->pin[1] < 0) && terminal[d->control] >= 0) {
                int node = std::max(d->pin[0],d->pin[1]);
                if (users[node] != 1) continue;
                double gain = d->pin[0] < 0 ? -d->value : d->value;
                senses.push_back({node,terminal[d->control],d->control,gain});
                sampled[d->control] = true;
            }
        }
        for (size_t j = 0; j < voltage_branches.size(); ++j) {
            auto d = voltage_branches[j];
            if (d->kind != Kind::V) continue;
            int i = d->branch;
            auto [p,n] = charge_ports[j].pin;
            if ((p < 0) == (n < 0)) continue;
            bool stages = charge && (d->pin[0] < 0 || d->pin[1] < 0);
            auto request = std::lower_bound(source_points.begin(),source_points.end(),std::pair{i,0.});
            bool point = request != source_points.end() && request->first == i;
            if (!stages && !sampled[i] && !point) continue;
            if (current_test.empty()) {
                current_test.resize(c.size());
                conduction.resize(c.size());
            }
            current_test[i] = sampled[i] || point ? Both : Conduction;
        }
        bool stored_contacts = false, current_switch = false;
        for (const auto& d : c.devices) {
            if (d.control >= 0) sampled[d.control] = true;
            if (d.physics)
                for (auto input : d.physics->current_inputs) sampled[input.second] = true;
            stored_contacts |= junction_diode(d) && junction_storage(d);
            // The smooth network holds W devices as fixed resistors.
            // Only the switch controller retains their sensor indices.
            current_switch |= d.model.relay && d.model.relay->current;
        }
        bool junctions = stored_contacts && !charge && !current_switch;
        if (junctions) prepare_junction_tests(sampled);
        for (auto [i,time] : source_points) sampled[i] = true;
        if (!junctions) source_points.clear();
        // An ideal bias source can put all the base charge one node
        // away from the sine drive. Sum its subtree before separating
        // conduction from displacement. Leave sampled currents alone.
        if (!charge && !bipolars.empty() && sinusoidal_bipolar(c)) {
            bipolar_ports = true;
            differential_budget.resize(c.nodes);
            current_test.resize(c.size());
            conduction.resize(c.size());
            prepare_supply_trees(sampled);
            for (const auto& d : charge_ports) if (!sampled[d.branch] &&
                ((d.pin[0] < 0) != (d.pin[1] < 0))) current_test[d.branch] = DifferentialPort;
        }
        if (!charge && !current_switch) prepare_gate_tests(sampled);
        // A fixed coupling capacitor can put the behavioral drive
        // one node away from the compact gate. The branch then carries
        // displacement too. Test its charge in coulombs and keep the
        // independent ampere test on conduction. A sampled or sensed
        // drive still needs instantaneous current interpolation.
        vector<bool> coupled, intrinsic, contacted;
        if (!charge && !current_switch && floating_cap) {
            coupled.resize(c.nodes);
            for (const auto& d : c.devices) if (d.kind == Kind::C && d.value &&
                d.pin[0]>=0 && d.pin[1]>=0 && d.pin[0]!=d.pin[1] && !driven_storage(d))
                coupled[d.pin[0]] = coupled[d.pin[1]] = true;
        }
#ifdef MIRCH_BSIM4
        auto start = contact_charges.size();
        for (const auto& d : c.devices) if (d.model.level == 54) {
            auto pins = bsim_intrinsic_pins(d, &contact_charges);
            if (intrinsic.empty()) intrinsic.resize(c.nodes);
            for (int k=0; k<4; ++k)
                if (pins[k] >= 0 && pins[k] == d.pin[k]) intrinsic[pins[k]] = true;
        }
        if (intrinsic.empty() && coupled.empty()) return;
        // A BSIM4 gate resistance can give the external source a fast
        // continuous current transient. Keep its original interpolation
        // test when sampled or sensed. Otherwise use the charge behind
        // the contact, as for the intrinsic KCL sum below.
        for (const auto& d : charge_ports) if (sampled[d.branch])
            for (int pin : d.pin) if (pin >= 0) sampled[pin] = true;
        auto remove = std::remove_if(contact_charges.begin()+start, contact_charges.end(),
                                     [&](auto pair) { return sampled[pair.first]; });
        contact_charges.erase(remove, contact_charges.end());
        // A grounded behavioral voltage driver has the same KCL as V.
        // Its current through an unsampled compact contact includes
        // stage displacement. Use the summed charge there too. Never
        // extend the allowance to a measured or sensed driver.
        if (charge || current_switch) return;
        if (contact_charges.size() > start) contacted.resize(c.nodes);
        for (size_t j=start; j<contact_charges.size(); ++j)
            contacted[contact_charges[j].first] = true;
#else
        if (coupled.empty()) return;
#endif
        for (const auto& d : c.devices) {
            if (!d.physics || !d.physics->behavior || d.branch < 0 || sampled[d.branch]) continue;
            int p = d.pin[0], n = d.pin[1];
            if ((p<0) == (n<0)) continue;
            int pin = std::max(p,n);
            if (!contacted.empty() && contacted[pin]) compact_driver = true;
            else if ((!intrinsic.empty() && intrinsic[pin]) || (!coupled.empty() && coupled[pin])) {
                // With no series resistance the source carries the
                // intrinsic displacement current directly. Retain an
                // independent check on channel conduction.
                if (current_test.empty()) {
                    current_test.resize(c.size());
                    conduction.resize(c.size());
                }
                differential_budget.resize(c.nodes);
                current_test[d.branch] = DifferentialPort;
            } else continue;
            charge_ports.push_back({d.branch,{p,n}});
        }
    }

    // A rounded G+C/h can lose a nearly cancelled return. Recheck the
    // stage correction against the actual currents without classifying
    // the linear network as nonlinear in the feedback error controller.
    bool iterate_stages() const { return nonlinear || !filters.empty() || (balance && balance->refine_linear); }

    void evaluate(const Vec& x, double source_time, double physics_time, System& s,
                  Vec* currents = nullptr, const System* predictor = nullptr) {
        Timer timer(profile ? &profile->device : nullptr);
        if (balance) balance->reset_nodes();
        if (direct) plan.compiled().evaluate_direct(x, source_time, physics_time, s, currents, true, balance.get(), linear.needs_stamps());
        else plan.evaluate(x, source_time, physics_time, s, currents, balance.get(), predictor);
        if (balance) balance->finish_nodes(s.f);
        for (const auto& r : rates) {
            double rate = r.at(physics_time,&s == &accepted);
            s.f[r.row] -= rate;
            if (currents) (*currents)[r.row] += std::abs(rate);
        }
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
    vector<std::pair<const Device*,double>> sine_stage;
    void correct(Vec& residual) const {
        for (auto [i,delta] : curvature) residual[i] += delta;
    }
    void excitation(double start, double end) {
        std::fill(forcing.begin(), forcing.end(), 0);
        curvature.clear();
        prescribed.clear();
        sine_stage.clear();
        if (balance) balance->reset_nodes();
        for (auto& drive : stimuli) {
            auto d = drive.device;
            // A ramp segment has one slope even across retries and
            // breaks on unrelated sources. Differencing rounded samples
            // introduces a false C*ulp(V)/h at the voltage driver.
            if (d->kind == Kind::V && d->source.wave != Wave::Sin) {
                if (drive.edge == start) {
                    drive.edge = d->source.next(start);
                    drive.slope = d->source.right_slope(start);
                }
                forcing[d->branch] = drive.slope * (end-start);
                if (d->pin[1] < 0 && d->pin[0] >= 0) prescribed.emplace_back(d->pin[0], d->source.at(end,d->value));
                else if (d->pin[0] < 0 && d->pin[1] >= 0) prescribed.emplace_back(d->pin[1], -d->source.at(end,d->value));
                continue;
            }
            if (d->kind==Kind::I && balance && balance->multiple_drives &&
                (d->source.wave==Wave::PWL || d->source.wave==Wave::Pulse)) {
                auto drop=affine_current(*d,start)-affine_current(*d,end);
                balance->flow(forcing,d->pin[0],d->pin[1],drop.hi,drop.lo);
                continue;
            }
            double before = d->source.at(start, d->value);
            double diff = d->source.at(end, d->value) - before;
            if (d->source.wave == Wave::Sin) {
                const double stage = start + gamma*(end-start);
                double delta = (d->source.at(stage,0)-before) - gamma*diff;
                // The SDIRK tableau uses gamma*h even when adding it to
                // start rounds to an endpoint. A high gain can turn that
                // time error into an apparent storage current proportional
                // to 1/h. The interval arriving at a delay is still flat.
                if (start >= sine::delay(d->source.args)) {
                    const double tail = std::fma(gamma,end-start,-(stage-start));
                    if (tail) delta += tail*d->source.sin_slope(stage);
                }
                if (d->kind == Kind::V) {
                    curvature.emplace_back(d->branch,delta);
                    sine_stage.emplace_back(d,gamma*diff+delta);
                } else {
                    if (d->pin[0] >= 0) curvature.emplace_back(d->pin[0],-delta);
                    if (d->pin[1] >= 0) curvature.emplace_back(d->pin[1],delta);
                }
            }
            if (d->kind == Kind::V) forcing[d->branch] = diff;
            else if (balance) balance->flow(forcing,d->pin[0],d->pin[1],-diff);
            else {
                if (d->pin[0] >= 0) forcing[d->pin[0]] -= diff;
                if (d->pin[1] >= 0) forcing[d->pin[1]] += diff;
            }
        }
        // Opposing current ramps can erase a small drive in the first
        // stage even when the endpoint KCL sum is compensated.
        if (balance) balance->finish_nodes(forcing);
        if (balance && curvature.size() > 1) {
            balance->reset_nodes();
            std::fill(scale.begin(),scale.end(),0);
            for (auto [i,delta] : curvature) {
                if (i < c.nodes) balance->flow(scale,i,-1,delta);
                else scale[i] += delta;
            }
            balance->finish_nodes(scale);
            curvature.clear();
            for (int i=0; i<c.size(); ++i)
                if (scale[i]) curvature.emplace_back(i,scale[i]);
        }
    }

    static double vcvs_error(const Device& d, const Vec& x) {
        auto [p,n,u,v] = d.pin;
        return (get(x,p)-get(x,n)) - d.value*(get(x,u)-get(x,v));
    }

    // One correction with the saved factor when a moving common mode
    // cancels in the increment itself. Correct the load and any feedback
    // through the same solve as the amplifier.
    void refine_vcvs(Vec& dx) {
        if (linear_tail.empty()) return;
        bool any = false;
        for (auto d : voltage_branches) if (d->kind == Kind::E) {
            double miss = -sys.f[d->branch] - vcvs_error(*d,dx);
            if (std::abs(miss) <= .01*c.opt.atol) continue;
            if (!any) std::fill(rhs.begin(),rhs.end(),0);
            any = true;
            rhs[d->branch] = miss;
        }
        if (!any) return;
        linear.resolve(rhs,stats);
        for (int i=0; i<c.size(); ++i) dx[i] += rhs[i];
    }

    // Error-free addition. Accumulate the low part *after* the main
    // addition so it survives two large, cancelling steps.
    static double two_sum(double a, double b, double& low) {
        double sum = a+b, d = sum-a;
        low = (a-(sum-d))+(b-d);
        return sum;
    }

    void update_linear(const Vec& x, const Vec& dx, Vec& remainder, bool endpoint) {
        for (int i=0; i<c.size(); ++i) {
            double low;
            double sum = two_sum(x[i],dx[i],low);
            state[i] = two_sum(sum,low+linear_tail[i],remainder[i]);
        }
        if (endpoint) for (auto [node,value] : prescribed) {
            // Keep the exact increment when anchoring the reported sample.
            remainder[node] += state[node]-value;
            state[node] = value;
        }
    }

    // For affine laws F(x + tail) = F(x) + G*tail. Q is already
    // differenced on the increments.
    static void add_linear_tail(System& s, const Vec& tail) {
        if (!tail.empty()) for_each_df(s,[&](int i,int j,double g) { s.f[i] += g*tail[j]; });
    }

    // For linear devices both stages can be solved in increments from a
    // single stamp. Avoid subtracting large, nearly identical charges.
    void linear_step(const Vec& x, double t, double end, double alpha) {
        evaluate(x, end, end, sys);
        add_linear_tail(sys,linear_tail);
        for (int i = 0; i < c.size(); ++i) {
            last[i] = -sys.f[i];
            first[i] = last[i] - (1 - gamma) * forcing[i];
        }
        // For an explicit contact, dVp - dVn = R*dI. Feeding the
        // rounded absolute KVL residual back through 1/R would inject
        // a fictitious current. Recheck absolute KVL at commit.
        for (auto d : voltage_branches) if (d->kind == Kind::V || d->kind == Kind::R) {
            int i = d->branch;
            last[i] = forcing[i];
            first[i] = gamma * forcing[i];
        }
        correct(first);
        driven_kcl.apply(first,nullptr,t,gamma*(end-t));
        driven_kcl.apply(last,nullptr,t,end-t);
        if (driven.active()) driven.lift(first,last,t,end,alpha);
        if (cutset) cutset->current_constraints(first,nullptr,1/alpha);
        {
            Timer timer(profile ? &profile->linear : nullptr);
            linear.solve(c,sys,alpha,first,stats,x,end);
            refine_vcvs(first);
        }
        for_each_dq(sys, [&](int r, int col, double val) {
            last[r] += ratio * alpha * val * first[col];
        });
        Timer timer(profile ? &profile->linear : nullptr);
        if (cutset) cutset->current_constraints(last,nullptr,1/(gamma*alpha));
        linear.resolve(last, stats);
        refine_vcvs(last);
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

    const Vec& feedback_first() const { return control_first.empty() ? first : control_first; }
    const Vec& feedback_last() const { return control_last.empty() ? last : control_last; }

    double current_defect(const Vec& x) {
        if (!prepared) {
            prepared = true;
            auto controller = feedback->controllers();
            vector<bool> selected(c.size());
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
        const auto& a_stage = feedback_first();
        const auto& b_stage = feedback_last();
        for (auto [i,j,g] : projection) {
            rhs[i] += g*a_stage[j];
            net_change[i] += g*b_stage[j];
            scale[i] += std::abs(g)*(std::abs(x[j])+std::abs(a_stage[j])+std::abs(b_stage[j]));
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
        return sdirk::tolerance(c,i,magnitude);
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

    // During a knot search a floating voltage drive can move by less
    // than an ulp of either plate. Correcting the rounded absolute KVL
    // residual then produces a spurious C*ulp/h current on every Newton
    // trial. Use the local law G*dx = 0 only for a roundoff-sized defect
    // on the latched branch. Keep absolute KVL for every acceptance test.
    struct LawStep { double residual = 0, motion = 0, scale = -1; };
    vector<int> behavior_rows;
    vector<const Device*> zero_rs;
    vector<LawStep> law_steps;
    bool short_law = false;

    void law_constraints(const Vec& dx) {
        if (law_steps.empty()) law_steps.resize(c.size());
        for (int i : behavior_rows) law_steps[i] = {0,0,0};
        for_each_df(accepted,[&](int i,int j,double a) {
            auto& row = law_steps[i];
            if (row.scale < 0) return;
            row.residual -= a*dx[j];
            row.motion += std::abs(a*dx[j]);
            row.scale += std::abs(a*state[j]);
        });
        for (int i : behavior_rows) {
            const auto& row = law_steps[i];
            double budget = 8*eps*row.scale;
            if (std::isfinite(budget) && row.motion <= std::sqrt(eps)*row.scale &&
                std::abs(accepted.f[i]) <= budget && std::abs(row.residual-rhs[i]) <= budget)
                rhs[i] = row.residual;
        }
    }

    // Source and lifted contact KVL are linear in the *increment*.
    // Correcting a rounded Vp-Vn instead changes the capacitor currents
    // by O(1/h) times that rounding error. Still check absolute KVL on
    // every candidate so accumulated state drift cannot go undetected.
    void voltage_constraints(const Vec& dx, bool second, bool check) {
        if (!check && short_law) law_constraints(dx);
        // During a Newton correction the same sub-ulp departure from the
        // source chord must not be injected at every iteration. Charge
        // sees dx, so impose the sine increment there too. Keep the
        // absolute KVL test at acceptance. Count the starting residual
        // once, including when the drive floats above another supply.
        if (!check) for (auto [d,change] : sine_stage) {
            int i = d->branch;
            double drop = second ? forcing[i] : change;
            rhs[i] = (drop - accepted.f[i]) - (get(dx,d->pin[0]) - get(dx,d->pin[1]));
        }
        // At RS=0 the local diode voltage is exactly a difference of
        // terminal voltages. Keep the correction on the same increments
        // as the junction charge on short or stalled steps.
        if (!check && try_average) for (auto d : zero_rs)
            rhs[d->branch] = dx[d->physics_start]-(get(dx,d->pin[0])-get(dx,d->pin[1]));
#ifdef MIRCH_OSDI
        // CMG107 represents each contact drop by a separate unknown.
        // Solve dVdrop = dVpin - dVinternal but retain the model's own
        // absolute residual for every acceptance test. Subtract the
        // accepted offset once in the linear constraint so a long
        // sequence of tiny steps cannot accumulate KVL drift.
        if (!check) for (auto [p,n,i] : cmg_contacts)
            rhs[i] = (get(dx,p)-dx[n])-dx[i]-accepted.f[i];
#endif
        for (auto d : voltage_branches) {
            // A linear dependent source has homogeneous KVL in the
            // increments. Feeding back the last voltage rounding error
            // would inject C*ulp/h on each correction. Preserve larger
            // misses and check the absolute residual on every candidate.
            if (d->kind == Kind::E && !check && !nonlinear) {
                double correction = -vcvs_error(*d,dx);
                if (std::abs(rhs[d->branch]-correction) <= .01*c.opt.atol)
                    rhs[d->branch] = correction;
                continue;
            }
            if (d->kind != Kind::R && (d->kind != Kind::V || d->source.wave == Wave::Sin)) continue;
            int i = d->branch;
            if (check) {
                double budget = 0.01 * (c.opt.atol + c.opt.rtol * std::abs(sys.f[i])) +
                                64 * eps * scale[i];
                if (!(std::abs(rhs[i]) <= budget)) continue;
            }
            double drop = d->kind == Kind::R ? d->value*dx[i] : (second ? 1 : gamma)*forcing[i];
            rhs[i] = drop - (get(dx,d->pin[0]) - get(dx,d->pin[1]));
        }
    }

    // Knots a few ulps apart can move a charged terminal by less than
    // one ulp of its bias. Differencing rounded Q then loses displacement
    // current. Check both tangents against each other and sampled charge.
    DifferentialCharge differential;
    Vec increment_tail;
    bool floating_cap = false;
    bool short_storage_step(double t, double h, const Vec& x) const {
        if (h <= std::sqrt(eps)*t) return true;
        // Near t=0 the clock spacing says little about charge roundoff.
        // Test whether 64 eps |Q|/(gamma h) could reach the absolute
        // current scale. This selects a check, never a looser tolerance.
        const double threshold = (1e-3*c.opt.atol) * (gamma*h) / (64*eps);
        for (int i = 0; i < c.nodes; ++i)
            if (std::abs(accepted.q[i]) >= threshold) return true;
        // On a floating capacitor Q itself may vanish while rounding
        // of the two absolute terminal voltages dominates its increment.
        if (time_varying_charge) {
            bool cancellation = false;
            for_each_dq(accepted,[&](int i,int j,double v) {
                if (i < c.nodes && std::abs(v*x[j]) >= threshold) cancellation = true;
            });
            if (cancellation) return true;
        }
        return false;
    }
    bool try_average = false, retry_average = false;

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

    // The final stage and the accepted endpoint use the same
    // displacement current, subtraction scale and KCL allowance.
    std::pair<double,double> endpoint_charge(int i, double alpha) const {
        double current = alpha * (delta_q[i] - ratio * stage_q[i]);
        double subtraction = differential(i)
            ? alpha * (std::abs(delta_q[i]) + ratio*std::abs(stage_q[i]))
            : alpha * (std::abs(sys.q[i]) + std::abs(accepted.q[i]));
        return {current,subtraction};
    }

    double endpoint_limit(double current, double subtraction) const {
        return 0.5 * (1e-3 * c.opt.atol + c.opt.rtol * current) + 64 * eps * subtraction;
    }

    void stage(const Vec& x, double t, double end, double alpha, Vec& dx, bool second,
               bool polish = false) {
        if (!second) {
            differential.clear();
            if (floating_cap && (try_average || plate_charge)) increment_tail.assign(c.size(),0);
            else increment_tail.clear();
        }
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
                delta_q[i] = sys.q[i] - accepted.q[i];
            }
            if (second) plan.add_storage(first, delta_q);
            for (int i = 0; i < c.size(); ++i) {
                rhs[i] -= alpha * (delta_q[i] - (second ? ratio * stage_q[i] : 0));
            }
            // At the first stage the coil current is unchanged. At the
            // second, the first stage already computed the flux change.
            for (auto d : coils) {
                int i = d->branch;
                rhs[i] = -sys.f[i] - (second ? alpha*(1-ratio)*stage_q[i] : 0);
            }
        } else if (second && !nonlinear) {
            // Match linear_step: start both stages at the accepted state.
            // With no forcing or storage the two systems are identical.
            std::fill(dx.begin(), dx.end(), 0);
            state = x;
            for (int i = 0; i < c.size(); ++i) rhs[i] = forcing[i] - accepted.f[i];
            for_each_dq(accepted, [&](int r, int col, double val) {
                rhs[r] += ratio * alpha * val * first[col];
            });
        } else if (second) {
            dx = first;
            for (int i = 0; i < c.size(); ++i) rhs[i] = -sys.f[i];
            if (linear_charge && !plate_charge) {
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
        if (gate_bias.clamped_winding()) gate_bias.lift(x,rhs,t,end-t,second ? gamma-1 : gamma);
        voltage_constraints(dx,second,false);
        double update = infinity;
        constexpr int iterations = 24;
        for (int k = 1;; ++k) {
            auto* log = profile ? profile->log : nullptr;
            if (log) log->trial = {second ? 2 : 1,k,0,{}};
            ++stats.newton;
            // Try prediction after paying for a third correction. The
            // refreshed tangent no longer starts at x0, so abandon any
            // remaining prediction for the current step.
            if (k == 3 && !current_defect_history.empty()) {
                predict_scale = 0;
                retain_history = true;
            }
            if (cutset) cutset->current_constraints(rhs,&dx,(second ? 1 : gamma)*(end-t));
            // Even with linear charge, two pulse knots can be one tick
            // apart. An ulp of mismatch between series currents would
            // drive their shared node by L*ulp(I)/h. Solve for changes,
            // retaining the absolute KCL check below.
            if (try_average || end-t <= std::sqrt(eps)*t)
                branch_kcl.increments(dx,rhs);
            if (!filters.empty()) filter_increments(dx);
            driven_kcl.apply(rhs,&dx,t,(second ? 1 : gamma)*(end-t));
            // Modified Newton within this attempted step only. The two
            // stages have identical alpha. When Q depends explicitly on t,
            // never reuse a tangent across distinct stage times (t0 -> t1 -> t2).
            {
                Timer timer(profile ? &profile->linear : nullptr);
                if (time_varying_charge) {
                    if (k == 2) linear.resolve(rhs, stats, &state);
                    else linear.solve(c,sys,alpha,rhs,stats,state,eval_t);
                } else {
                    if (k == 2 || (k == 1 && second)) linear.resolve(rhs, stats, &state);
                    else linear.solve(c,k == 1 ? accepted : sys,alpha,rhs,stats,state,eval_t);
                }
            }
            double gain = damping();
            update = 0;
            for (int i = 0; i < c.size(); ++i) {
                // When both capacitor plates slew together, even the
                // increment of their voltage difference can be well
                // below an ulp of either increment. Keep the correction
                // across Newton trials and into the second stage.
                if (increment_tail.empty()) dx[i] += gain * rhs[i];
                else {
                    auto sum = detail::DoubleDouble(dx[i],increment_tail[i]) + gain*rhs[i];
                    dx[i] = sum.hi;
                    increment_tail[i] = sum.lo;
                }
                double budget = tolerance(i,std::abs(state[i]));
                if (!rate_inputs.empty()) {
                    // KCL at a differentiated algebraic input fixes its
                    // voltage only to roundoff. Division by the stage
                    // length transfers that uncertainty to the rate.
                    auto [p,n] = rate_inputs[i];
                    budget += 64*eps*alpha*(std::abs(get(x,p))+std::abs(get(x,n)));
                }
                update = std::max(update, std::abs(rhs[i]) / budget);
                state[i] = x[i] + dx[i];
            }
            for (int i : filter_variables)
                state[i] = (detail::DoubleDouble(x[i],filter_tail[i])+dx[i]).hi;
            // Keep the actual endpoint of a grounded ramp anchored to its
            // source. Thousands of rounded additions of exact increments
            // otherwise drift, especially on a falling ramp near zero.
            // Keep dx for C*dV. Check KVL and KCL after this substitution.
            if (!trial_tail.empty()) update_linear(x,dx,trial_tail,second && gain==1);
            else if (second && gain == 1) for (auto [node,value] : prescribed) state[node] = value;
            if (!stats.dc_floating.empty()) {
                stacks.project(state);
                for (int i : stats.dc_floating) dx[i]=state[i]-x[i];
            }
            // A large correction cannot pass acceptance. Form the full
            // next RHS, and defer physical scale and KCL reductions until
            // a candidate or the final diagnostic iteration.
            bool check = update <= 0.1 || k == iterations;
            if (log) log->trial.update = update;
            // Only the first correction can use a predicted residual.
            // Its successor reuses the factor and evaluates physical F,Q
            // and both Jacobians, even if the correction vanishes.
            bool predict = k == 1 && !check && !try_average && !time_varying_charge;
            evaluate(state, end, eval_t, sys, second && check ? &currents : nullptr,
                     predict ? (second ? &sys : &accepted) : nullptr);
            add_linear_tail(sys,trial_tail);
            if (gate_bias.clamped_winding()) {
                gate_bias.correct(state,sys.f,second && check ? &currents : nullptr,t,(second ? 1 : gamma)*(end-t));
                if (check && second && gate_bias.project(x,state,dx,sys.f,t)) {
                    evaluate(state,end,eval_t,sys,&currents);
                    gate_bias.correct(state,sys.f,&currents,t,end-t);
                }
            }
            for (int i = 0; i < c.size(); ++i) {
                rhs[i] = -sys.f[i] - (second ? 0 : (1 - gamma) * forcing[i]);
                if (check) scale[i] = std::abs(sys.f[i]);
            }
            if (!second) correct(rhs);
            if (linear_charge && !plate_charge) {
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
                if (plate_charge) plan.add_storage(increment_tail,delta_q);
                if (try_average) {
                    // Switching between two increments of this size changes
                    // alpha*(dQ2 - ratio*dQ1) by at most 1% of the absolute
                    // Newton budget. Keep both stage and endpoint KCL tests.
                    double limit = .01*(.01*1e-3*c.opt.atol)/(2*(1+ratio)*alpha);
                    differential.apply(c,plan,accepted,sys,x,state,dx,delta_q,second,0,increment_tail,limit);
                }
                for (auto d : coils) {
                    int i = d->branch;
                    delta_q[i] = coil_delta(*d,x[i],state[i],dx[i]);
                }
                for (int i = 0; i < c.size(); ++i) {
                    rhs[i] -= alpha * (delta_q[i] - (second ? ratio * stage_q[i] : 0));
                    if (check && !differential(i))
                        scale[i] += alpha * (std::abs(sys.q[i]) + std::abs(accepted.q[i]));
                }
            }
            if (gate_bias.clamped_winding()) gate_bias.lift(x,rhs,t,end-t,second ? gamma-1 : gamma);
            if (!check) {
                voltage_constraints(dx,second,false);
                continue;
            }
            // Bound residual evaluation roundoff using the magnitudes of
            // individual terms, before cancellation at shared terminals.
            // A difference computed from di has no absolute flux roundoff.
            if (!linear_charge) for (auto d : coils) {
                int i = d->branch;
                scale[i] = std::abs(sys.f[i]) + alpha*(std::abs(delta_q[i]) +
                           (second ? ratio*std::abs(stage_q[i]) : 0));
            }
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
                double kcl = infinity;
                if (second && linear_charge && i < c.nodes)
                    kcl = 0.5 * (abs_floor + c.opt.rtol * (currents[i] + std::abs(sys.f[i])));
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
                // A private contact at high conductance can pass
                // Newton's cancellation estimate yet fail actual KCL.
                // Take another correction while still able to retry.
                if (second && !linear_charge && i < c.nodes && update <= 0.1) {
                    auto [current,subtraction] = endpoint_charge(i,alpha);
                    kcl = endpoint_limit(currents[i]+std::abs(current),subtraction);
                }
                double limit = std::min(budget,kcl);
                double r = std::abs(rhs[i]) / limit;
                if (!std::isfinite(r) || !std::isfinite(scale[i]) || !std::isfinite(limit))
                    throw Error("E_NONFINITE", "Nonfinite transient balance at " + c.names[i]);
                if (r > worst) {
                    worst = r;
                    row = i;
                    if (log) log->trial.balance = {i,-rhs[i],budget,kcl,64*eps*scale[i],
                        x[i],state[i],accepted.q[i],sys.q[i],sys.f[i],-rhs[i]-sys.f[i],differential(i)};
                }
            }
            // The endpoint starts on the first stage's tangent. When a
            // channel crosses cutoff, even a small predictor can miss the
            // entire newly induced current. Correct it at least once.
            // Also correct every extrapolation at least once, even if the
            // extrapolated right hand side cancels the initial residual.
            if (k == 1 && !second) retain_history = false;
            bool predicted = predict_scale || (second && nonlinear && update != 0);
            if (worst <= 1 && update <= 0.1 && (k > 1 || !predicted)) {
                if (polish && update != 0 && k < iterations) {
                    polish = false;
                    continue;
                }
                if ((!linear_charge || plate_charge) && !second) stage_q.swap(delta_q);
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
#ifdef MIRCH_BSIM4
    long long bsim_predictions() const { return plan.bsim_predictions(); }
#endif
#ifdef MIRCH_OSDI
    long long osdi_predictions() const { return plan.osdi_predictions(); }
#endif
    // Both accepted stage increments survive commit() until the next
    // trial. Pass (end, delta2, delta1) so adjoints need not reconstruct
    // a tiny delta2 by subtracting rounded voltage/current samples.
    void observe(double end, const std::function<void(double,const Vec&,const Vec&)>& f) const {
        f(end, last, first);
    }

    // After commit, observed_last holds the old state. Use projected
    // increments only on algebraic outputs, retaining the low bits of
    // every storage increment for shooting drift and adjoint replay.
    void projected_increments(const SlopeCorners& limits, const Vec& x) {
        for (auto [row,i] : limits.projected_outputs()) {
            first[i] = observed_first[i] - observed_last[i];
            last[i] = x[i] - observed_last[i];
        }
    }

    Integrator(const Circuit& circuit, Stats& counters, bool projects, StageCharge* quadrature, Profile* timing,
               const vector<BehaviorRate>& known_rates, double start = 0,
               std::optional<sdirk::Feedback> history = {})
        : c(circuit), stats(counters), profile(timing), first(c.size()), last(c.size()), rhs(c.size()),
          state(c.size()), forcing(c.size()), scale(c.size()), stage_q(c.size()),
          charge(quadrature), dynamic(c.size()), rates(known_rates) {
        if (!rates.empty()) time_varying_charge = nonlinear = true;
        bool integral = false;
        auto track = [&](int p, int n) {
            if (p >= 0 && n >= 0 && p != n) drops.emplace_back(p,n);
        };
        sine_steps.spectrum(c.queries);
        for (const auto& q : c.queries) {
            if (q.area() && (q.device_current < 0 || dc_source_power(c,q))) solved_integrals = true;
            // A terminal current can jump when a charge derivative changes.
            if (q.current || q.thermal) continue;
            track(q.index, q.negative);
            double offset = c.offset(q.index,q.negative);
            if (q.metric == Metric::Rise || q.metric == Metric::Cross)
                crossings.push_back({&q,Metric::Rise,q.level-offset});
            if (q.metric == Metric::Fall || q.metric == Metric::Cross)
                crossings.push_back({&q,Metric::Fall,q.level-offset});
            if (q.metric == Metric::Settled) {
                if (q.lower != -infinity) crossings.push_back({&q,Metric::Rise,q.lower-offset});
                if (q.upper != infinity) crossings.push_back({&q,Metric::Fall,q.upper-offset});
            }
        }
        for (const auto& d : c.devices) {
            if (capacitor_device(d) && d.pin[0]>=0 && d.pin[1]>=0) floating_cap = true;
            if (d.kind == Kind::R || capacitor_device(d))
                track(d.pin[0], d.pin[1]);
            if (d.kind == Kind::G || d.kind == Kind::E || d.control >= 0) controlled = true;
            // Sampling an integer number of cycles can alias to a steady state.
            if (d.source.wave == Wave::Sin)
                sine_steps.add(d.source,driven_storage(d) ? .03125 : .0625);
            if (junction_diode(d) && junction_storage(d) && !junction_resistance(d,c.opt.temp_c+273.15))
                zero_rs.push_back(&d);
            if (projects && d.branch >= 0 && d.physics && d.physics->behavior &&
                d.physics->guarded && !d.physics->reads_time)
                behavior_rows.push_back(d.branch);
            if (d.physics && d.physics->reads_time) {
                if (d.branch < 0 || d.physics_count) clock_laws.push_back(&d);
                // The time-dependent stamp path evaluates both SDIRK
                // stages at their own clock, including Newton retries.
                time_varying_charge = nonlinear = true;
            }
            if (d.physics && !d.physics->current_inputs.empty()) controlled = true;
            // A linear idt law can close a regenerative path on its
            // own, even with no G/E source or nonlinear device.
            if (d.physics_count && d.physics && d.physics->behavior) {
                auto law = d.physics->model->build.target<BehaviorLaw>();
                integral |= std::ranges::any_of(law->states,[](const auto& s) { return !s.differentiate; });
            }
            if (nonlinear_coil(d)) coils.push_back(&d);
            if (driven_storage(d)) {
                time_varying_charge = nonlinear = true;
                linear_charge = false;
                if (d.source.wave == Wave::Tone || d.source.wave == Wave::Sin) {
                    const auto& a = d.source.args;
                    if (!(a[0] > std::abs(a[1]) && a[2] > 0))
                        throw Error("E_RANGE", d.name + " requires positive storage and frequency.");
                    if (d.source.wave == Wave::Tone) motion_step = std::min(motion_step, .03125/a[2]);
                    else storage_sources.push_back(&d);
                } else storage_sources.push_back(&d);
            } else if (d.source.wave != Wave::DC) stimuli.push_back({&d,start});
            if (!direct && d.physics) {
                const auto& model = *d.physics->model;
                const auto& props = physics_model_props(model);
                nonlinear |= !props.is_linear || props.has_time_varying_charge;
                linear_charge &= !props.has_nonlinear_charge;
                time_varying_charge |= props.has_time_varying_charge;
                if (model.breakpoints) model.breakpoints(d.physics->params, extra_breaks);
            }
#ifdef MIRCH_OSDI
            if (d.kind == Kind::OSDI) {
                nonlinear = true;
                linear_charge = false;
            }
            if (d.model.uses_osdi()) osdi_contact_charges(d, contact_charges);
#endif
            if (d.kind == Kind::V || d.kind == Kind::E || d.kind == Kind::H ||
                (d.kind == Kind::R && d.branch >= 0))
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
                    cmg_contacts.push_back({d.pin[0], d.osdi_start, d.osdi_start+2});
                    cmg_contacts.push_back({d.pin[2], d.osdi_start+1, d.osdi_start+3});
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
            linear_charge &= !cp.has_nonlinear_charge();
            cp.breakpoints(extra_breaks);
        }
        if (time_varying_charge) linear_charge = false;
        if (floating_cap && !projects && sdirk::prescribed_bridge(c)) prepare_filters();
        // A floating differential port can amplify a single ulp of
        // common-mode voltage into an apparent step that persists for
        // every smaller h. Keep the tail for affine laws only.
        if (controlled && !projects && !nonlinear && std::any_of(c.devices.begin(),c.devices.end(),[](const auto& d) {
            return (d.kind == Kind::E || d.kind == Kind::G) && d.pin[2]>=0 && d.pin[3]>=0;
        })) {
            linear_tail.resize(c.size());
            if (iterate_stages()) trial_tail.resize(c.size());
        }
        if (!projects && linear_tail.empty() && std::any_of(c.devices.begin(),c.devices.end(),
                [](const auto& d) { return bool(d.model.relay); }) && weak_winding_return(c))
            prepare_filters(true);
        std::sort(extra_breaks.begin(), extra_breaks.end());
        if (!linear_charge) {
            prepare_charge_ports();
            if (!projects) prepare_current_tests();
            delta_q.resize(c.size());
            // Apply fixed storage to the stage increments on both stamp
            // paths. Subtracting absolute C*V in the compiled path can
            // swamp the junction charge behind a coupling capacitor.
            // A law reading time requires fresh stage stamps. It does
            // not make the other devices' C or L depend on time. Keep
            // M*di and L*di together even with a clocked source. Only
            // explicitly driven C(t) or L(t) requires absolute products.
            if (!std::ranges::any_of(c.devices,driven_storage)) {
                plan.split_storage();
                if (direct) plan.compiled() = CompiledPlan(c,CompiledPlanOptions{.split_storage=true});
            }
        }
        // Coarse steps rarely save a refactor in the compact chain sweep.
        if (c.opt.rtol < .01 && !direct && !projects && !time_varying_charge && !linear_charge &&
            std::any_of(c.devices.begin(), c.devices.end(), [](const Device& d) {
                return d.model.level == 54 || d.model.uses_osdi();
            })) {
            current_defect_history.resize(c.nodes);
            charge_defect_history.resize(c.nodes);
        }
        if (history) {
            feedback.emplace(std::move(*history));
            feedback->restart();
        } else if (nonlinear || controlled || integral) {
            feedback.emplace(c, linear_charge, !quadrature && !projects, integral);
            if (!feedback->active() || driven.stable(c,stats)) feedback.reset();
        } else if (!projects && !iterate_stages() &&
                   std::ranges::any_of(stimuli,[](const Stimulus& drive) {
                       return drive.device->source.wave == Wave::Sin;
                   })) {
            // A stiff passive pole also benefits from the known SIN
            // derivative. Near a crest the true lag can be much smaller
            // than the stage error from differencing the excitation.
            driven.stable(c,stats);
        }
        // Projection needs both stage states and their static residuals.
        nonlinear |= !diodes.empty() || projects;
        if (direct || !diodes.empty()) linear.prepare(c,true);
        // An affine behavioral control also takes the two-solve
        // linear path. Its compiled stamp still needs the floating
        // capacitor basis when an event probe shrinks the step.
        // Filtered windings iterate. Repeated solves must use the new
        // KCL correction, not the cached static drive of linear_step.
        if (!nonlinear && (!direct || (!iterate_stages() && linear_tail.empty())))
            linear.prepare_floating(c,!switched_windings);
        else if (nonlinear) linear.prepare_floating(c);
        // C/h times the individual plate motions can bury the entire
        // return current. Form C * (dx_p - dx_n) before scaling by 1/h,
        // just as for fixed capacitors mixed with nonlinear storage.
        // Keep the original linear charge tests and endpoint check.
        if (nonlinear && linear_charge && linear.has_plates()) {
            plate_charge = true;
            delta_q.resize(c.size());
            plan.split_storage();
            if (direct) plan.compiled() = CompiledPlan(c,CompiledPlanOptions{.split_storage=true});
        }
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

    // Land on a clipped window edge instead of interpolating an exempted
    // component there. A full SDIRK interval then supplies its own area.
    // Also retry charge-controlled point currents as before.
    double corner_probe(double t, double end) const {
        if (exempted.empty()) return infinity;
        double target = infinity;
        double point = infinity;
        auto consider = [&](double s) {
            if (s > t && s < end && s < target && std::isfinite(1/(gamma*(s-t)))) target = s;
        };
        for (const auto& q : c.queries) {
            auto affected = [&](int i) {
                return i >= 0 && std::find(exempted.begin(),exempted.end(),i) != exempted.end();
            };
            if (q.metric == Metric::Value && q.current && !charge_floor.empty()) {
                if (affected(q.index) && charge_floor[q.index] > 0 && q.at > t && q.at < end &&
                    std::isfinite(1/(gamma*(q.at-t)))) point = std::min(point,q.at);
            } else if ((q.metric == Metric::Min || q.metric == Metric::Max ||
                        q.metric == Metric::PeakToPeak || (q.area() && q.from < q.to)) &&
                       (affected(q.index) || affected(q.negative))) {
                consider(q.from);
                consider(q.to);
            }
        }
        // Keep the valid step if a retry would lose the drive increment
        // to roundoff. Current drives difference rounded endpoints. For
        // affine voltage drives we use the exact slope, but must resume
        // from a rounded potential that may feed a dependent source.
        // Check that drive over the span we will try on resumption.
        if (target >= point) return point;
        for (const auto& drive : stimuli) {
            const auto& d = *drive.device;
            double start = d.source.at(t,d.value);
            double change = d.source.at(end,d.value)-start;
            if (change == 0) continue;
            if (d.kind != Kind::V || d.source.wave == Wave::Sin)
                change = d.source.at(target,d.value)-start;
            if (2*eps*std::abs(start) > c.opt.rtol*std::abs(change)) return point;
        }
        return target;
    }

    void report_unresolved(double end, const Vec& x, const UnresolvedSample& unresolved, bool corner) const {
        if ((!corner || exempted.empty()) && unresolved_ramps.empty()) return;
        Vec changes(c.size());
        if (corner) for (int i : exempted) changes[i] = last[i];
        for (int i : unresolved_ramps) changes[i] = last[i];
        Vec mean;
        if (solved_integrals && unresolved_ramps.empty()) {
            mean.resize(c.size());
            for (int i=0; i<c.size(); ++i)
                mean[i] = std::lerp(x[i]+first[i],x[i]+last[i],gamma);
        }
        unresolved(end,changes,mean);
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
            if ((q.area() || q.metric == Metric::Rms || q.metric == Metric::Fourier) && q.from < end && q.to > t) return false;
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
        if (try_average || linear_charge) return false;
        for (int i=0; i<c.nodes; ++i)
            if (std::abs(state[i]-x[i]) > std::sqrt(eps)*std::max(1.,std::abs(x[i])))
                return false;
        retry_average = true;
        return true;
    }

    template<class Events, class... Options>
    double switch_boundary(Events& switches, const Vec& x, double t, double end, Options... options) const {
        if (!observed_last.empty())
            return switches.boundary(x,observed_first,observed_last,true,t,end,options...);
        return switches.boundary(x,first,last,false,t,end,options...);
    }

    // With constant independent drives an unperturbed DC bias solves
    // both stages with zero increments. Keep the original rounded state
    // instead of amplifying its last Newton residual through regeneration.
    bool hold_start(const Vec& x, double t) {
        if (!feedback || linear_charge) return false;
        if (t == 0) evaluate(x, 0, 0, accepted, &currents);
        if (!bias_hold(c, stats, accepted, currents, nullptr, t)) return false;
        // Cache the next edge of every independent drive, including
        // those whose initial plateau outlasts the first corner.
        excitation(t,t);
        if (charge) charge->mean = x;
        return true;
    }

    void disable_lift() { driven = {}; }
    auto take_feedback() { return std::move(feedback); }
    bool has_feedback() const { return feedback.has_value(); }
    bool needs_projection_check() const { return time_varying_charge || !coils.empty(); }

    double maxstep(double t) const { return sine_steps.limit(t,std::min(c.opt.maxstep,motion_step)); }

    double boundary(double t) const {
        double end = c.opt.stop;
        for (auto& drive : stimuli) end = std::min(end, drive.device->source.next(t));
        for (auto d : storage_sources) end = std::min(end, d->source.next(t));
        auto next = std::upper_bound(extra_breaks.begin(),extra_breaks.end(),t);
        if (next != extra_breaks.end()) end = std::min(end,*next);
        return end;
    }

    sdirk::EndpointError endpoint;
    Vec arrival;

    void prepare_endpoint(const Switches* switches, bool projected) {
        if (!switches && feedback && !feedback->integral_outputs().empty())
            return endpoint.prepare_smooth(c,false,&feedback->integral_outputs());
        if (projected) return;
        if (!switches && bipolar_ports) return endpoint.prepare_smooth(c,true);
#ifdef MIRCH_BSIM4
        // Independent sinusoids are smooth drives too. Estimate the
        // endpoint error on unobserved contact and terminal voltages.
        if (!switches && !compact_driver &&
            std::ranges::any_of(c.devices,[](const Device& d) { return d.bsim_count; }) &&
            std::ranges::any_of(c.devices,[](const Device& d) { return d.source.wave==Wave::Sin; }) &&
            std::ranges::all_of(c.devices,[](const Device& d) {
                if (d.bsim || (d.kind==Kind::R && d.branch<0) || (d.kind==Kind::C && !driven_storage(d))) return true;
                return (d.kind==Kind::V || d.kind==Kind::I) &&
                       (d.source.wave==Wave::DC || d.source.wave==Wave::Sin);
            })) return endpoint.prepare_smooth(c);
#endif
        if (switches || !compact_driver) return endpoint.prepare(c,switches);
        // Leave lifted contact drops, changing storage, event surfaces
        // and sensed currents on their original interpolation tests.
        for (const auto& d : c.devices) {
            if (d.model.level == 54 || d.kind == Kind::I || d.kind == Kind::V ||
                (d.kind == Kind::R && d.branch < 0) ||
                (d.kind == Kind::C && !driven_storage(d))) continue;
            if (!d.physics || !d.physics->behavior || d.branch < 0 ||
                d.physics->guarded || !d.physics->current_inputs.empty()) return;
            auto law = d.physics->model->build.target<BehaviorLaw>();
            if (!law || std::ranges::any_of(law->states, [](const auto& s) {
                return s.differentiate;
            })) return;
        }
        endpoint.prepare_smooth(c);
    }

    Profile::Test dominant = Profile::Zero;
    int state_row = -1;
    string failed_test(double h, double error, const Vec& x) const {
        string test = string(Profile::names[dominant]) + " test";
        if (dominant == Profile::State && state_row >= 0) test += " at " + c.names[state_row];
        string message = "The " + test + " has scaled error " + number(error) +
                         " with h=" + number(h) + " s.";
        if (dominant == Profile::Feedback && feedback) {
            if (auto d = feedback->limiting_vcvs(error)) {
                auto [p,n,u,v] = d->pin;
                message += " At the last accepted point " + d->name +
                           " has differential input " + number(get(x,u)-get(x,v)) +
                           " V and output " + number(get(x,p)-get(x,n)) +
                           " V. Check feedback polarity and output limits on the ideal source.";
            }
        }
        return message;
    }

    double attempt(const Vec& x, double t, double end, bool polish, bool allow_jump,
                   SlopeCorners& limits, [[maybe_unused]] bool allow_repeat, bool can_report) {
        const double alpha = 1 / (gamma * (end - t));
        if (!std::isfinite(alpha)) throw Error("E_TIME_RESOLUTION", "Step is too small for 1/h.");
        excitation(t, end);
        cutset = limits.fixes_current() && end-t <= std::sqrt(eps)*c.opt.stop ? &limits : nullptr;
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
        arrival.clear();
        if (iterate_stages() && !repeat) {
            if (accepted.f.empty()) {
                evaluate(x, t, t, accepted);
                add_linear_tail(accepted,linear_tail);
            }
            short_law = !behavior_rows.empty() && end-t <= std::sqrt(eps)*t;
            try_average = !linear_charge &&
                          (retry_average || short_storage_step(t,end-t,x));
            retry_average = false;
            stage(x, t, end, alpha, first, false);
            if (!current_test.empty()) {
                // Recover the first-stage static residual with excitation
                // evaluated at t + gamma*h, as in the Newton residual.
                auto& f = flow_defect;
                f = sys.f;
                for (int i=0; i<c.nodes; ++i) f[i] += (1-gamma)*forcing[i];
                for (auto [i,delta] : curvature) f[i] -= delta;
            }
            if (limits.projects()) {
                observed_first = state;
                for (int i=0; i<c.size(); ++i) rhs[i] = sys.f[i] + (1-gamma)*forcing[i];
                for (auto [i,delta] : curvature) rhs[i] -= delta;
#ifdef MIRCH_BSIM4
                if (can_report && limits.prescribed_rate() && std::nextafter(t,end)==end) {
                    auto incoming=bsim_kink(c,x,state,*limits.prescribed_rate(),rhs);
                    if (!incoming.empty()) rhs.swap(incoming);
                }
#endif
                limits.project(t+gamma*(end-t),observed_first,sys,stats,&rhs);
            }
            stage(x, t, end, alpha, last, true, nonlinear && polish);
            if (limits.projects()) {
                observed_last = state;
                limits.project(end,observed_last,sys,stats);
#ifdef MIRCH_BSIM4
                // On a one-tick interval compare the arriving limits.
                // Keep both raw charge stages and the departing sample.
                if (can_report && limits.prescribed_rate() && std::nextafter(t,end)==end) {
                    auto incoming=bsim_kink(c,x,state,*limits.prescribed_rate(),sys.f);
                    if (!incoming.empty()) {
                        arrival=state;
                        limits.project(end,arrival,sys,stats,&incoming);
                    }
                }
#endif
            }
            // A nonlinear model can have continuous Q but a jump in dQ/dV
            // on terminal reversal. For algebraic voltage-source currents,
            // control the error in charge delivered over h. Shrinking h
            // cannot remove a genuine one-sided current difference.
            if (!linear_charge && !limits.projects()) {
                if (!current_test.empty()) {
                    // F = sign*i_source + F_other = -dQ/dt. Remove the
                    // F defect from the source-current defect to retain
                    // the conduction test. Include both sides of each
                    // internal contact so its current cancels as in Q.
                    auto& f = flow_defect;
                    rhs = accepted.f;
                    scale = sys.f;
                    sum_contacts(rhs,f,scale);
                    // A conducting switch can lose the last bits of Vds
                    // as it crosses zero. Propagate voltage rounding to
                    // the unmeasured source's conduction defect through
                    // its local Jacobian. The two stage weights sum to
                    // one, giving two samples' worth of roundoff.
                    if (endpoint.prescribed()) {
                        flow_roundoff.assign(c.size(),0);
                        for_each_df(sys,[&](int i,int j,double g) {
                            if (i < c.nodes && j < c.nodes) flow_roundoff[i] += std::abs(g*state[j]);
                        });
                    }
                    for (const auto& d : charge_ports) if (current_test[d.branch] != Ordinary) {
                        auto port = [&](const Vec& v) { return get(v,d.pin[0]) - get(v,d.pin[1]); };
                        int i = d.branch;
                        if (!flow_roundoff.empty() && i >= c.nodes)
                            flow_roundoff[i] = 2*eps*(get(flow_roundoff,d.pin[0])+get(flow_roundoff,d.pin[1]));
                        f[i] = port(f) - std::lerp(port(rhs),port(scale),gamma);
                        conduction[i] = std::max(std::abs(x[i] - port(rhs)),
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
                // Add the intrinsic KCL to the external one. Contact
                // current cancels exactly, leaving the charge seen by
                // the source. Keep both original KCLs for Newton and
                // endpoint checks, even across a 1 mOhm contact.
                sum_contacts(rhs,scale);
                // Opposing junction charges at a base or gate charges
                // on a CMOS pair can cancel while capacitance remains
                // finite. Bound the displacement defect by the local
                // charge Jacobian times differential voltage tolerances
                // for unsampled ports. Retain the conduction test.
                // Grounded terms without an off-diagonal retain |Q|.
                if (!differential_budget.empty()) {
                    std::fill(differential_budget.begin(),differential_budget.end(),0);
                    for_each_dq(sys,[&](int row, int col, double value) {
                        if (row < c.nodes && col < c.nodes && row != col)
                            differential_budget[row] += std::abs(value) * tolerance(row,std::abs(state[row]-state[col]));
                    });
                    sum_contacts(differential_budget);
                }
                if (!junction_contacts.empty() || !junction_floor.empty()) {
                    // A private junction row has exactly one charge derivative.
                    junction_capacitance.assign(c.nodes,0);
                    for_each_dq(sys,[&](int row, int col, double value) {
                        if (row == col && row < c.nodes) junction_capacitance[row] += value;
                    });
                }
                if (!junction_floor.empty()) {
                    // At Vj = 0, relative charge alone gives no budget for
                    // displacement. Propagate the absolute voltage tolerance
                    // through dQ/dVj to unsampled zero-Rs branches and their
                    // drivers. Errors add in either junction orientation.
                    std::fill(junction_floor.begin(),junction_floor.end(),0);
                    for (auto d : zero_rs) if (d->branch >= 0 && current_test[d->branch] == Both) {
                        int j = d->physics_start;
                        junction_floor[j] = c.opt.atol * junction_capacitance[j];
                    }
                    sum_contacts<true>(junction_floor);
                }
                for (const auto& d : charge_ports) if (d.contact != ContactTest::Sample) {
                    for (int k : d.pin) {
                        double q = std::max(std::abs(get(rhs,k)), std::abs(get(scale,k)));
                        double budget = c.opt.rtol*q;
                        if (!junction_floor.empty() && current_test[d.branch] == Both)
                            budget = std::max(budget,get(junction_floor,k));
                        if (!current_test.empty() && current_test[d.branch] == DifferentialPort)
                            budget = std::max(budget,get(differential_budget,k));
                        charge_floor[d.branch] += 0.25 * budget / (end - t);
                    }
                    // A large stationary Q can dwarf the charge delivered
                    // during the window. Also cap a sampled integral by a
                    // quarter of the feedback slope scale on local current.
                    if (d.contact == ContactTest::Integral) {
                        int i = d.branch;
                        double current = std::max({std::abs(x[i]), std::abs(x[i]+first[i]),
                                                   std::abs(x[i]+last[i])});
                        double slope = 0.2 * std::sqrt(c.opt.rtol);
                        charge_floor[i] = std::min(charge_floor[i], 0.25*slope*current);
                    }
                }
                // At a channel reversal dQ/dV can jump. The next step
                // starts at a weighted derivative. Even without a detected
                // reversal, both new stages may agree on a fresh value
                // after resolving a tiny charge increment. Transfer the
                // sensor's displacement allowance through H, retaining
                // a separate voltage-scale test on amplified conduction.
                for (const auto& h : senses) {
                    current_test[h.node] = Ordinary;
                    if (!charge_floor[h.branch]) continue;
                    if (!h.crossed && !differential.reversal(h.pin) &&
                        !(differential(h.pin) && std::abs(first[h.node]-last[h.node]) <=
                            factor*tolerance(h.node,std::abs(state[h.node])))) continue;
                    current_test[h.node] = Both;
                    charge_floor[h.node] = std::abs(h.gain)*charge_floor[h.branch];
                    flow_defect[h.node] = h.gain*flow_defect[h.branch];
                    conduction[h.node] = std::abs(h.gain)*conduction[h.branch];
                }
            }
        } else if (!iterate_stages()) {
            linear_step(x, t, end, alpha);
        }
        exempted.clear();
        unresolved_ramps.clear();
        if (allow_jump) {
            std::fill(dynamic.begin(), dynamic.end(), false);
            for_each_dq(sys, [&](int, int col, double) { dynamic[col] = true; });
            driven_kcl.continuous(dynamic);
        }
        double error = 0;
        // Compare once per test family, outside the per-node reductions.
        // Ties belong to the first test that attained the final maximum.
        // Track accepted tests only for profiling or near the step cap.
        bool track = profile || StepBudget::near_limit(c,stats);
        double prior_error = track ? 0 : 1;
        auto mark = [&](Profile::Test test) {
            if (error > prior_error) {
                dominant = test;
                prior_error = error;
            }
        };
        if (track) dominant = Profile::Zero;
        auto check_state = [&](int i, double candidate) {
            if (candidate > error) {
                error = candidate;
                state_row = i;
            }
        };
        // A small difference of large winding currents can set the
        // entire post-switch voltage. While the relay is closed the
        // voltage floor can hide that difference. Test the return
        // current itself. Allow one current tolerance per winding,
        // using the net return as the relative scale.
        if (switched_windings) for (const auto& f : filters) {
            detail::ProductSum initial{0}, a{0}, b{0};
            int count = 0;
            for (auto [j,sign] : f.boundary) if (j >= c.nodes) {
                ++count;
                initial.add(sign*x[j],sign*filter_tail[j]);
                a.add(sign*first[j]);
                b.add(sign*last[j]);
            }
            double start = initial.value(), change = b.value();
            double magnitude = std::max(std::abs(start),std::abs(start+change));
            double budget = count*tolerance(c.nodes,magnitude);
            check_state(f.neutral,std::abs(a.value()-gamma*change)/(factor*budget));
        }
        auto abrupt = [&](int i) {
            return std::abs(first[i] - last[i]) <= 0.001 * std::abs(last[i]);
        };
        for (int i = 0; i < c.size(); ++i) {
            if (limits.projects()) {
                // Check interpolation of instantaneous algebraic values, but
                // leave both raw stages intact for the charge residual.
                const auto& arriving = arrival.empty() ? observed_last : arrival;
                double a = observed_first[i] - x[i], b = arriving[i] - x[i];
                if (!std::isfinite(a) || !std::isfinite(b))
                    throw Error("E_NONFINITE", "Nonfinite projected state at " + c.names[i]);
                double magnitude = std::max(std::abs(x[i]), std::abs(arriving[i]));
                double tol = tolerance(i, contact_scale.magnitude(i,x,arriving,magnitude));
                check_state(i, endpoint.defect(end-t,a-gamma*b,i) / (factor * tol));
                continue;
            }
            double y = x[i] + last[i];
            if (!std::isfinite(first[i]) || !std::isfinite(y))
                throw Error("E_NONFINITE", "Nonfinite transient state at " + c.names[i]);
            // Ideal voltage sources driving capacitance can change current
            // discontinuously at a slope break. Only exempt an algebraic
            // jump on a short post-corner step when both stages agree.
            double defect = std::abs(first[i] - gamma * last[i]);
            double magnitude = std::max(std::abs(x[i]), std::abs(y));
            double tol = tolerance(i, contact_scale.magnitude(i,x,state,magnitude));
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
                if (!current_test.empty() && current_test[i] != Ordinary) {
                    // A large stored charge need not correspond to any
                    // change in current. Scale on conduction alone.
                    double limit = tolerance(i,conduction[i]) + 32*eps*
                        (std::abs(x[i]) + std::abs(first[i]) + std::abs(last[i]));
                    double flow = first[i] - gamma * last[i] - flow_defect[i];
                    if (!std::isfinite(flow) || !std::isfinite(limit))
                        throw Error("E_NONFINITE", "Nonfinite current defect at " + c.names[i]);
                    if (!junction_contacts.empty() && junction_contacts[i].resistance > 0) {
                        // Here i is an unobserved algebraic copy of the
                        // contact drop divided by Rs. Its displacement
                        // term uses stage slopes, not point samples. Test
                        // the drop in volts and Q as a storage state.
                        auto [j,r] = junction_contacts[i];
                        double voltage = tolerance(j,std::max(std::abs(x[j]),std::abs(state[j])));
                        double q = std::max(std::abs(accepted.q[j]),std::abs(sys.q[j]));
                        double budget = std::max(c.opt.rtol*q,junction_capacitance[j]*voltage);
                        if (budget > 0 && std::isfinite(budget)) {
                            double dq = stage_q[j]-gamma*delta_q[j];
                            double di = first[i]-gamma*last[i];
                            check_state(i,endpoint.contact(end-t,i,j,di,dq,
                                                         factor*std::max(tol,voltage/r),factor*budget));
                            // Retain a separate test on conduction J.
                            // SDIRK and trapezoid differ in transferred
                            // charge by h*(1-gamma)*(J1-lerp(J0,J2,gamma)).
                            double area = budget/((1-gamma)*(end-t));
                            check_state(i,std::abs(flow)/std::max(factor*limit,area));
                            continue;
                        }
                    }
                    double allowance = endpoint.unobserved(i) ? flow_roundoff[i] : 0;
                    check_state(i, endpoint.flow(end-t,i,flow) / (factor * limit + allowance));
                    if (current_test[i] == Conduction) continue;
                }
                if (charge_floor[i] > 0) {
                    auto at = std::upper_bound(source_points.begin(),source_points.end(),std::pair{i,t});
                    if (at == source_points.end() || at->first != i || at->second > end)
                        tol += charge_floor[i];
                }
            }
            // An implicit ddt(V) inside a smooth current law is a
            // stage rate. Even a quadratic voltage gives an O(h)
            // interpolation defect in that private coordinate. Test
            // its integrated defect in volts as well. Terminal states
            // and physical KCL retain their own limits.
            if (!rate_inputs.empty()) {
                auto [p,n] = rate_inputs[i];
                if (p >= 0 || n >= 0) {
                    double drop = std::abs(get(x,p)-get(x,n));
                    tol = std::max(tol,(c.opt.atol + c.opt.rtol*drop)/(end-t));
                }
            }
            if (defect > factor*tol && can_report && std::nextafter(t,end) == end &&
                ramp_junction(i,t,end)) {
                unresolved_ramps.push_back(i);
                error = std::max(error, 0.75); // stay on consecutive timestamps
                continue;
            }
            check_state(i, endpoint.defect(end-t,first[i]-gamma*last[i],i) / (factor * tol));
        }
        // A weakly loaded G output can hide a large voltage error
        // inside a small KCL remainder. Project only algebraic rows.
        // Including the storage rows would let a correction smaller
        // than one ulp of common-mode motion cancel this output error.
        if (!trial_tail.empty() && error <= 1) {
            std::copy_n(sys.f.begin(),c.nodes,rhs.begin());
            std::fill(rhs.begin()+c.nodes,rhs.end(),0);
            for_each_dq(sys,[&](int i,int,double) { rhs[i] = 0; });
            bool above_roundoff = false;
            for (int i=0; i<c.nodes; ++i)
                above_roundoff |= std::abs(rhs[i]) > 64*eps*currents[i];
            if (above_roundoff) {
                // Match the Newton update budget, reusing the stage factor.
                Timer timer(profile ? &profile->linear : nullptr);
                linear.resolve(rhs,stats,&state);
                for (int i=0; i<c.size(); ++i)
                    check_state(i,std::abs(rhs[i])/(.1*tolerance(i,std::abs(state[i]))));
            }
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
            error = std::max(error, endpoint.defect(end-t,a-gamma*b,p,n) / (factor * tol));
        }
        mark(Profile::Difference);
        if (feedback) {
            // An F/H control in a capacitor loop senses instantaneous
            // current. Its raw stage average can have an O(h) bias even
            // for quadratic charge. Test and retain the same projected
            // increments, keeping both raw stages for charge integration.
            if (limits.projects_controls()) {
                control_first.resize(c.size());
                control_last.resize(c.size());
                for (int i=0; i<c.size(); ++i) {
                    control_first[i] = observed_first[i]-x[i];
                    control_last[i] = observed_last[i]-x[i];
                }
            }
            error = feedback->check({t,end,x,feedback_first(),feedback_last(),forcing,nonlinear},error);
            if (controlled) error = std::max(error, current_defect(x));
        }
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
                // Compare at fixed clock as well as fixed independent
                // excitation. For the initial tangent use F(x1,t0) in
                // place of F(x1,t1), and conversely for the final one.
                for (const auto& r : rates)
                    rhs[r.row] -= r.at(end) - r.at(t,true);
                for (auto d : clock_laws) {
                    const auto& data = *d->physics;
                    auto law = data.model->build.target<BehaviorLaw>();
                    auto value = [&](double now) {
                        return law->sample(data,sptr == &accepted ? state : x,nullptr,
                                           now,clock_values,clock_distances);
                    };
                    double start = value(t);
                    if (!law->states.empty()) clock_start.swap(clock_values);
                    double explicit_change = value(end) - start;
                    if (!std::isfinite(explicit_change))
                        throw Error("E_DEVICE",d->name + " nonfinite clock chord.");
                    if (d->branch < 0) {
                        if (d->pin[0] >= 0) rhs[d->pin[0]] += explicit_change;
                        if (d->pin[1] >= 0) rhs[d->pin[1]] -= explicit_change;
                    }
                    // An integral stamps -input in its own private row.
                    for (size_t i=0; i<law->states.size(); ++i) {
                        auto& s = law->states[i];
                        if (!s.differentiate)
                            rhs[d->physics_start+i] -= clock_values[s.input] - clock_start[s.input];
                    }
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

    // A held-current event can satisfy the DC convergence test yet
    // leave a neutral imbalance larger than the first stage's budget.
    // The single-node filter contains only shunts and held windings.
    // Recover the unique neutral voltage before publishing the jump.
    void project_neutral(Vec& x) const {
        for (const auto& f : filters) if (f.rows.size()==1) {
            detail::ProductSum current{0}, g{0};
            for (auto [j,v] : f.boundary) {
                if (j<c.nodes) g.add(v);
                else current.add(-v*x[j]);
            }
            if (!(g.value()>0)) continue;
            double voltage = current.value()/g.value();
            if (std::isfinite(voltage)) x[f.rows.front()] = voltage;
        }
    }

    // Opening a neutral can leave a differential L/R decay shorter
    // than the absolute clock permits at the requested tolerance.
    // Apply the same SDIRK stages, error tests and endpoint checks in
    // elapsed time. Only prescribed relays inside an affine segment are
    // eligible. Refuse an interior excursion invisible at the two ends.
    bool winding_tick(const Vec& x, double t, double end, Vec& y, Vec& changes, Vec& mean) {
        if (filters.empty()) return false;
        Circuit local = c;
        const double h = end-t;
        for (auto& d : local.devices) if (d.source.wave != Wave::DC) {
            if ((d.kind != Kind::V && d.kind != Kind::I) ||
                (d.source.wave != Wave::PWL && d.source.wave != Wave::Pulse)) return false;
            double a = d.source.at(t,d.value), b = d.source.at(end,d.value);
            d.source = {Wave::PWL,{0,a,h,b}};
        }
        SlopeCorners local_limits(local);
        if (local_limits.projects()) return false;
        Integrator inner(local,stats,false,nullptr,nullptr,rates);
        inner.filter_tail = filter_tail;
        y = x;
        Vec lo = x, hi = x;
        if (solved_integrals) mean.resize(x.size());
        for (double u=0, dt=h/2; u<h;) {
            double finish = std::min(u+dt,h);
            // At a winding-current zero the absolute tolerance alone
            // can require much finer steps than the neutral voltage.
            if (!(finish>u) || (finish-u)*65536 < h) return false;
            if (inner.attempt(y,u,finish,false,false,local_limits,false,false)>1) {
                dt *= .5;
                continue;
            }
            // Keep the SDIRK quadrature for complete voltage/current
            // integrals. Do not interpolate an unresolvable crossing.
            for (int i=0; i<c.size(); ++i) {
                double stage = y[i]+inner.first[i];
                lo[i] = std::min(lo[i],stage);
                hi[i] = std::max(hi[i],stage);
                if (solved_integrals)
                    mean[i] += ((finish-u)/h)*std::lerp(stage,y[i]+inner.last[i],gamma);
            }
            inner.commit(y,u,finish,false);
            for (int i=0; i<c.size(); ++i) {
                lo[i] = std::min(lo[i],y[i]);
                hi[i] = std::max(hi[i],y[i]);
            }
            u = finish;
        }
        changes.resize(x.size());
        for (int i=0; i<c.size(); ++i) {
            double tol = tolerance(i,std::max(std::abs(x[i]),std::abs(y[i])));
            if (std::min(x[i],y[i])-lo[i] > tol || hi[i]-std::max(x[i],y[i]) > tol)
                return false;
            if (std::abs(y[i]-x[i])>tol) changes[i] = y[i]-x[i];
        }
        filter_tail.swap(inner.filter_tail);
        const char* note = " Refined switched winding decay inside one time tick with SDIRK2.";
        if (stats.dispatch.find(note)==string::npos) stats.dispatch += note;
        return true;
    }

    void commit(Vec& x, double t, double end, bool at_corner) {
        // A tiny voltage difference across a large conductance can round
        // to zero even when the linear solve has small backward error.
        // Verify the actual terminal balance at the rounded endpoint.
        if (!nonlinear) {
            if (linear_tail.empty()) {
                // Filter stages already included the low part of each
                // winding current when rounding the candidate state.
                if (filters.empty())
                    for (int i = 0; i < c.size(); ++i) state[i] = x[i] + last[i];
                for (auto [node,value] : prescribed) state[node] = value;
            } else update_linear(x,last,linear_tail,true);
            evaluate(state, end, end, sys, &currents);
            for (auto d : voltage_branches) {
                bool amplifier = !linear_tail.empty() && d->kind == Kind::E;
                if (d->kind != Kind::V && d->kind != Kind::R && !amplifier) continue;
                double scale = std::abs(get(state,d->pin[0])) + std::abs(get(state,d->pin[1]));
                double limit = c.opt.atol + 64 * eps * scale;
                double residual = sys.f[d->branch];
                if (amplifier) residual += vcvs_error(*d,linear_tail);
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
        driven.residual(rhs);
        std::fill(scale.begin(), scale.end(), 0);
        if (linear_charge && !plate_charge) {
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
                auto [current,subtraction] = endpoint_charge(i,alpha);
                rhs[i] += current;
                currents[i] += std::abs(current);
                scale[i] = subtraction;
            }
        }
        for (int i = 0; i < c.nodes; ++i) {
            double limit = endpoint_limit(currents[i],scale[i]);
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
        for (auto& h : senses) h.crossed = differential.reversal(h.pin);
        if (charge) charge->capture(x,first,last);
        // Reuse only on a smooth continuation, after acceptance. A large
        // swing, an excitation corner or differential-charge arithmetic
        // invalidates this local expansion. Charge includes split storage.
        if (retain_history && !at_corner && differential.empty()) {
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
        if (!observed_last.empty())
            endpoint.commit_projected(at_corner ? 0 : end-t,x,observed_first,observed_last);
        else endpoint.commit(at_corner ? 0 : end-t,first,last,stage_q,delta_q);
        // Carry the low word through accepted steps only. Otherwise
        // rounding each update drifts off the filter constraint.
        for (int i : filter_variables)
            filter_tail[i] = (detail::DoubleDouble(x[i],filter_tail[i])+last[i]).lo;
        if (iterate_stages()) {
            add_linear_tail(sys,linear_tail);
            std::swap(accepted, sys);
        }
        if (feedback) feedback->commit(feedback_first(),feedback_last(),end-t,at_corner);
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
                      const Sample& jump, const UnresolvedSample& unresolved, InitialTangent* tangent,
                      StageCharge* charge = nullptr, Profile* profile = nullptr, Switches* switches = nullptr,
                      const Vec* restart_state = nullptr, MosSamples* mos = nullptr,
                      std::span<const Device> histories = {}, std::span<const double> grid = {},
                      const TickObserver& local = {}, double strobe = 0) {
    if (original.opt.projected())
        throw Error("E_OPTION", "Projected methods require a direct transient run. "
                    "Use tran.method=auto for this workflow.");
    std::unique_ptr<Circuit> released;
    Vec x;
    {
        Timer timer(profile ? &profile->initial : nullptr);
        if (restart_state) x = *restart_state;
        else if (switches) x = switches->start(stats);
        else if (original.prebias) {
            if (tangent || observer)
                throw Error("E_SENSITIVITY","Prebias needs derivatives of the solved clamp currents.");
            released = std::make_unique<Circuit>(original);
            x = prebias_start(*released,stats);
        } else if (original.opt.given) x = initial(original, stats, tangent);
        else x = transient_bias(original, stats);
        if ((observer || tangent) && !stats.dc_floating.empty())
            throw Error("E_SENSITIVITY","An algebraic floating stack has no unique voltage derivative.");
        if (tangent && !stats.neutral_stack.empty())
            throw Error("E_SENSITIVITY","A floating stack start needs derivatives of the initial charge balance.");
    }
    // For sensitivity, take ddt of the underlying increments when
    // a unity voltage copy would lose them to rounding. At every stage
    // this is elimination of an algebraic identity. Reverse keeps the
    // original equation, including the partial of an editable unity gain.
    auto mode = tangent ? BehaviorRate::Mode::Adjoint :
                observer || (switches && !histories.empty()) ? BehaviorRate::Mode::Replay :
                switches ? BehaviorRate::Mode::Switched : BehaviorRate::Mode::Direct;
    vector<BehaviorRate> mixed;
    auto rates = BehaviorRate::prepare(original,released,mode,&mixed);
    if (!rates.empty() && (observer || tangent)) {
        const auto& state = original.names.at(rates.front().row);
        throw Error(restart_state ? "E_PSS" : "E_SENSITIVITY",
                    string(restart_state ? "PSS" : "Transient sensitivity") +
                    " cannot replay the prescribed ddt rate at " + state +
                    ". Use a direct transient for the waveform.");
    }
    if (!rates.empty() && switches)
        throw Error("E_OPTION","Prescribed ddt rates require a direct transient without switch projection.");
    // A switched solve owns its circuit already. Install the rate taps
    // there too, so an event and the following smooth stages see the
    // same differentiated voltage. Keep the live latch resistances.
    if (switches && released) {
        for (size_t i=0; i<released->devices.size(); ++i)
            switches->network.devices[i].physics = std::move(released->devices[i].physics);
        released.reset();
    }
    if (BehaviorEvents::latched(original,!tangent && !observer)) {
        if (observer || tangent)
            throw Error("E_SENSITIVITY","Behavioral predicates require an event-time derivative.");
        if (!released && !switches) released = std::make_unique<Circuit>(original);
        auto& private_circuit = switches ? switches->network : *released;
        for (auto& d : private_circuit.devices) if (d.physics && d.physics->guarded)
            d.physics = std::make_shared<PhysicsDeviceData>(*d.physics);
    }
    const Circuit& c = released ? *released : original;
    vector<const Device*> modulated;
    if (restart_state && observer)
        for (const auto& d : c.devices)
            if (continuous_switch(d) && d.physics->params[0]!=d.physics->params[1])
                modulated.push_back(&d);
    BehaviorEvents behavior;
    stats.method = charge ? "sdirk2-charge" : "sdirk2";
    SlopeCorners limits(c,restart_state ? SlopeCorners::Use::Shooting :
                          tangent || observer ? SlopeCorners::Use::Adjoint :
                          charge ? SlopeCorners::Use::StageCharge : SlopeCorners::Use::Transient);
    const bool replay_outputs = observer && (tangent || restart_state) && limits.replayable();
    const bool project_outputs = replay_outputs && limits.projects();
    behavior.start(c,x,limits.projects() && !tangent && !observer);
    const bool sensor_projection = !limits.supported() && sensed_capacitor_loop(c);
    std::optional<Integrator> solver;
    solver.emplace(c,stats,limits.projects(),charge,profile,rates);
    auto prepare_endpoint = [&] {
        // The reverse replay needs parameter derivatives of the lift.
        // Stage-charge quadrature requires unmodified stage equations.
        if ((observer && !restart_state) || tangent || charge || switches || !histories.empty())
            solver->disable_lift();
        if (histories.empty() && !observer && !tangent && !restart_state)
            solver->prepare_endpoint(switches,limits.projects());
    };
    prepare_endpoint();
    auto verify = solver->has_feedback() ? regeneration_check(c,stats) : Sample{};
    if (solver->needs_projection_check() && !limits.supported()) check_open_motion(c);
    if (observer && limits.projects() && !replay_outputs)
        throw Error("E_SENSITIVITY", "This storage constraint needs an instantaneous algebraic output derivative.");
    bool observed_output = false;
    if (tangent && replay_outputs)
        for (auto [row,i] : limits.projected_outputs()) for (const auto& q : c.queries)
            observed_output |= q.index == i || q.negative == i;
    if (observed_output && project_outputs && !limits.can_pull_back_outputs())
        throw Error("E_SENSITIVITY","Projected source current derivatives need fixed capacitors, "
                    "DC initialization and DC or undelayed SIN voltage drives.");
    if (mos) mos->start(c,x);
    sample(0, x);
    double t = 0, corner = solver->boundary(t);
    double h = std::min(solver->maxstep(t), corner);
    bool holding = !observer && !tangent && !switches && !restart_state && !sensor_projection &&
                   !limits.projects() && !original.prebias;
    double jump_span = h, previous_corner = 0;
    double probe = infinity, probe_span = 0;
    bool restart = true, marker = false, right_pending = false;
    int retries = 0;
    BsimStall stall;
    int events = 0;
    double predicted_error = 0;
    auto record_predictions = [&] {
#ifdef MIRCH_BSIM4
        if (profile && solver.has_value())
            profile->bsim_predictions += solver.value().bsim_predictions();
#endif
#ifdef MIRCH_OSDI
        if (profile && solver.has_value())
            profile->osdi_predictions += solver.value().osdi_predictions();
#endif
    };
    auto project = [&] { return project_event(c,x,t,stats,rates); };
    const bool prescribed_windings = switches && winding_storage_only(c) && weak_winding_return(c)
                                    && switches->affine_controls();
    auto transition = [&](bool knot = false) {
        if (++events > 64)
            throw Error("E_SWITCH", "Repeated switching at " + number(t) + " s. Check hysteresis.");
        record_predictions();
        // Selecting a one-sided voltage slope rebuilds the device
        // stamps. Keep the motion scale of the feedback controls. A
        // held capacitor can arrive a few ulps beyond the exact knee,
        // leaving a constant KVL correction as the next step shrinks.
        solver.emplace(c,stats,limits.projects(),charge,profile,rates,t,
                       knot ? solver->take_feedback() : std::nullopt);
        prepare_endpoint();
        if (prescribed_windings) solver->project_neutral(x);
        if (jump) right_pending = true;
        else marker = true;
        predicted_error = 0;
        restart = false; // the post-switch state already includes the right slopes
        retries = 0;
    };
    StepBudget budget;
    while (t < c.opt.stop) {
        if (stats.steps >= c.opt.maxsteps)
            throw Error("E_STEPS", budget.explain(c,stats,t,"SDIRK2"));
        // At coincident source and switch events process the source slopes
        // first. A W control can jump here. Publish a single right limit.
        bool slope = restart && !retries && (restart_state && project_outputs && !t
            ? limits.restart_outputs(x,stats) : limits.update(t,x,stats));
        auto jumps = [t](const BehaviorRate& r) { return r.at(t) != r.at(t,true); };
        if (restart && !retries && (std::ranges::any_of(rates,jumps) ||
            ((sensor_projection || std::ranges::any_of(mixed,jumps)) && (t > 0 || !c.opt.given)))) {
            // A source driving a capacitor loop can change the current
            // read by I(V) instantaneously. A smooth trial would keep
            // bisecting toward the arriving limit at this same time.
            x = project();
            slope = true;
        }
        if (switches && !retries && switches->update(x,t,stats)) transition();
        else if (slope) {
            solver->invalidate_limit();
            if (tangent && (!replay_outputs || (observed_output && (!project_outputs || t != 0))))
                throw Error("E_SENSITIVITY","Source slope change at " + number(t) + " s requires a one-sided derivative.");
            if (jump && (!tangent || observed_output)) right_pending = true;
            else if (!replay_outputs) marker = true;
        }
        auto& step = *solver;
        if (holding && restart) holding = !slope && step.hold_start(x,t);
        // Avoid leaving a tiny trailing interval immediately before an edge.
        double span = corner - t;
        double end = t+h >= corner ? corner : t + (span < 1.1*h ? 0.5*span : h);
        // A shooting replay proposes the previous trial's accepted
        // times. Preserve corner clipping, all error tests and retries.
        while (!grid.empty() && grid.front()<=t) grid = grid.subspan(1);
        if (!grid.empty() && !retries && grid.front()<=t+step.maxstep(t))
            end = grid.front();
        end = std::min({end, corner, probe});
        // A sampled periodic output needs a real accepted endpoint.
        // It introduces no physical corner or derivative discontinuity.
        if (strobe>t && end>strobe) end = strobe;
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
        // Distinct delayed paths can arrive only one ulp apart.
        // Keep both knots, but don't propagate the clipped interval
        // as a new bandwidth constraint down every subsequent line.
        // A retry still discards the proposal. Physical steps, control
        // crossings and the next history knot keep their usual checks.
        double clipped = 0;
        if (!retries && end == corner && h > end-t)
            for (const auto& d : histories) if (d.source.next(t) == corner) {
                clipped = h;
                break;
            }
        h = end - t;
        const bool one_tick = std::nextafter(t,end)==end && end<corner && !observer &&
            !charge && !tangent && !restart_state && !holding && unresolved && histories.empty();
        auto accept_tick = [&](Vec& trial, const Vec& changes, const Vec& mean) {
            if (right_pending) {
                jump(t,x);
                right_pending = false;
            }
            marker = false;
            if (unresolved) unresolved(end,changes,mean);
            x.swap(trial);
            step.invalidate_limit();
            if (verify) verify(end,x);
            sample(end,x);
            if (StepBudget::near_limit(c,stats)) budget.accept(end-t,Profile::Zero);
            t = end;
            ++stats.steps;
            retries = 0;
            restart = false;
            predicted_error = 0;
            events = 0;
        };
        const bool orbit_tick = local && std::nextafter(t,end)==end && end<corner && !holding;
        if ((one_tick || orbit_tick) && !switches && !right_pending) {
            Vec trial,changes;
            CommutationTape tape;
            if (commutation_tick(c,x,t,end,stats,trial,changes,nullptr,nullptr,orbit_tick ? &tape : nullptr)) {
                if (orbit_tick) local(end,std::move(tape));
                accept_tick(trial,changes,{});
                h *= 2;
                continue;
            }
        }
        double jump_limit = restart ? std::max(c.opt.rtol * jump_span, 16 * eps * t) : 0;
        auto* log = profile ? profile->log : nullptr;
        if (log) log->trial = {};
        auto report = [&](std::string_view reason, double defect=0) {
            if (log) log->report(c,"sdirk2",2,t,end,retries,reason,defect);
        };
        double error;
        try {
            // Adding a line delay can round two adjacent corners to one
            // arrival. A leftover Newton correction at either endpoint
            // can masquerade as a real edge. Polish both endpoints of
            // intervals narrow enough to collapse anywhere in this run.
            double gap = eps * c.opt.stop;
            bool polish = !histories.empty() && (h <= gap ||
                (end == corner && end < c.opt.stop && step.boundary(end)-end <= gap));
            error = holding ? 0 : step.attempt(x, t, end, polish, h <= jump_limit, limits,
                !charge && !observer && !tangent && !restart && !retries, bool(unresolved));
        } catch (const Error& e) {
            report(e.code);
            if (e.code != "E_NEWTON" && e.code != "E_DEVICE" && e.code != "E_SINGULAR" &&
                e.code != "E_BACKWARD" && e.code != "E_NONFINITE") throw;
            ++stats.rejected;
            if (profile) {
                if (e.code == "E_NEWTON") ++profile->newton_retries;
                else ++profile->other_solve_retries;
            }
            // Quartering two ticks can round to zero advance even though
            // one interior timestamp remains. Try it under the same tests.
            const double next = std::nextafter(t,end);
            bool exhausted = ++retries >= 24 || next == end;
            stall.check(c,x,t,h,exhausted,e);
            if (exhausted)
                throw Error(e.code, "At " + number(t) + " s with h=" + number(h) + " s. " + e.what() +
                            bsim_stall_context(c,x,-1));
            if (e.code == "E_NEWTON" && step.retry_storage(x)) continue;
            h = std::max(h * 0.25, next - t);
            continue;
        }
        // A kink inside a rejected trial can itself be the reason
        // for failure. Probe it before repeatedly shrinking the span.
        // Only an otherwise acceptable step may select a new branch.
        if (!behavior.empty()) {
            double event = step.switch_boundary(behavior,x,t,end,error <= 1);
            if (event != end && (event > t || error <= 1)) {
                report("behavior");
                ++stats.rejected;
                if (profile) ++profile->probe_retries;
                if (event == t) {
                    bool knot;
                    if (!behavior.depart(knot))
                        throw Error("E_SWITCH","Unresolved behavioral predicate at " + number(t) + " s.");
                    x = project();
                    transition(knot);
                } else {
                    if (++retries > 80)
                        throw Error("E_SWITCH","Cannot locate behavioral event at " + number(t) + " s.");
                    probe = event;
                    probe_span = std::max(probe_span,h);
                    h = std::max(h,event-t);
                }
                continue;
            }
        }
        // A zero-current switch can change resistance by decades while
        // the state error is exactly zero. Resolve its control interval
        // on the shooting tape used by both transfer and noise analysis.
        if (!modulated.empty() && error<=1) {
            step.observe(end,[&](double, const Vec& last, const Vec& first) {
                for (auto d : modulated) {
                    const auto& p = d->physics->params;
                    auto drop = [&](const Vec& v) { return get(v,d->pin[2])-get(v,d->pin[3]); };
                    double start = drop(x)-p[3];
                    auto fraction = [&](double delta) {
                        return std::clamp((start+delta)/(p[2]-p[3]),0.,1.);
                    };
                    double a = fraction(0), b = fraction(drop(first)), c = fraction(drop(last));
                    double span = 64*(std::max({a,b,c})-std::min({a,b,c}));
                    error = std::max(error,span*span);
                }
            });
        }
        if (error > 1) {
            if (log) report(Profile::names[step.dominant],error);
            ++stats.rejected;
            if (profile) ++profile->rejected[step.dominant];
            // A quiet bias can have sub-ulp motion. Give the first
            // rejected interval one chance to resolve its curvature
            // before making the charge subtraction still smaller.
            if (!retries && step.has_feedback() && step.retry_storage(x)) {
                ++retries;
                continue;
            }
            if (one_tick && prescribed_windings && !mos && !limits.projects() &&
                step.switch_boundary(*switches,x,t,end)==end) {
                Vec trial,changes,mean;
                if (step.winding_tick(x,t,end,trial,changes,mean)) {
                    accept_tick(trial,changes,mean);
                    continue;
                }
            }
            if (std::nextafter(t,end) == end) {
                auto context=bsim_stall_context(c,x,step.dominant==Profile::State ? step.state_row : -1);
                throw Error("E_TIME_RESOLUTION", "Transient error test needs a time between " +
                            number(t) + " and " + number(end) + " s. " + step.failed_test(h,error,x) +
                            (context.empty() ? " Widen source edges or shorten the run." : context));
            }
            if (++retries >= 32)
                throw Error("E_STEP", "Transient error test failed at " + number(t) +
                            " s. " + step.failed_test(h,error,x) + " Check source slopes and tolerances." +
                            bsim_stall_context(c,x,step.dominant==Profile::State ? step.state_row : -1));
            // A post-corner algebraic displacement just above tolerance
            // can keep the same error as h shrinks. A quadratic controller
            // can then exhaust all retries before the short-step jump test.
            double shrink = std::max(0.1, 0.85 / std::sqrt(error));
            if (jump_limit > 0 && h > jump_limit && !limits.supported() &&
                retries >= 8 && shrink > 0.5)
                h = std::max(0.1*h, 0.9*jump_limit);
            else {
                // A fast contact mode can be nearly settled at both stages
                // even without an algebraic jump. Its error then barely
                // changes until h reaches the contact time constant.
                if (restart && retries >= 8) shrink = std::min(shrink, 0.25);
                h *= shrink;
            }
            // A fractional reduction of a two-ulp step can round back
            // to the same rejected endpoint. Always try a strict interior
            // timestamp before declaring that the grid is exhausted.
            if (!(t+h < end)) h = std::nextafter(end,t)-t;
            if (!(t+h > t)) h = std::nextafter(t,end)-t;
            continue;
        }
        if (restart && !limits.supported()) {
            probe = step.corner_probe(t,end);
            if (probe < end) {
                report("probe");
                probe_span = h;
                ++stats.rejected;
                if (profile) ++profile->probe_retries;
                ++retries;
                continue;
            }
        }
        if (switches) {
            double event = step.switch_boundary(*switches,x,t,end);
            if (event < end) {
                report("switch");
                ++stats.rejected;
                if (profile) ++profile->probe_retries;
                if (event == t) {
                    retries = 0; // depart from an exact threshold at this accepted time
                } else {
                    if (++retries > 80)
                        throw Error("E_SWITCH", "Cannot locate switch event at " + number(t) + " s.");
                    probe = event;
                    probe_span = std::max(probe_span,h);
                }
                continue;
            }
        }
        // One event can flip another predicate at this same instant.
        // Intermediate iterates have no physical duration and would
        // create spurious extrema or extra crossings in the meter.
        if (mos) {
            // The event projection can move a storage-free gate or a
            // private contact. Start the departing segment from its new
            // conduction current, leaving the arriving sample intact.
            if (right_pending) mos->start(c,x);
            step.observe(end,[&](double, const Vec& last, const Vec& first) {
                right_pending |= mos->step(c,x,first,last,end-t,restart || right_pending,
                                           limits.prescribed_rate());
            });
        }
        if (right_pending) {
            jump(t,x);
            right_pending = false;
        }
        if (unresolved) step.report_unresolved(end,x,unresolved,restart && !limits.supported());
        if (marker) {
            // A flat sample consumer requires strictly increasing times.
            double after = std::nextafter(t,end);
            if (after < end) sample(after,x);
            marker = false;
        }
        if (!holding) step.commit(x, t, end, end == corner);
        if (restart_state && project_outputs) step.projected_increments(limits,x);
        if (mos) mos->commit();
        if (verify) verify(end,x);
        if (observer) step.observe(end, observer);
        report("accepted",error);
        if (StepBudget::near_limit(c,stats))
            budget.accept(end-t,holding ? Profile::Zero : step.dominant,step.state_row);
        ++stats.steps;
        const bool smooth = !restart && !retries && !holding && probe_span == 0;
        if (profile) ++profile->accepted[step.dominant];
        retries = 0;
        t = end;
        if (!step.arrival.empty() && jump) {
            sample(t,step.arrival);
            jump(t,x);
        } else sample(t, x);
        restart = t == corner;
        if (restart && t < c.opt.stop) {
            corner = step.boundary(t);
            jump_span = std::min(corner - t, t - previous_corner);
            previous_corner = t;
        }
        // The interpolation defect scales as h² on a smooth arc.
        // When that prediction held, reserve 10% plus the observed
        // miss. Fall back to the usual safety factor after retries,
        // corners and probes. This only proposes the next trial.
        double target = 0.85*0.85;
        if (smooth && predicted_error > 0)
            target = std::max(target, 0.9 - std::abs(error-predicted_error));
        // A cubic estimate needs comparable consecutive steps. Keep
        // smooth proposals within its history window to avoid oscillating
        // between endpoint and straight-line error on every other trial.
        double growth = 5;
        if (error > 0) {
            growth = step.endpoint.active() ? std::clamp(std::cbrt(target/error),.5,1.5)
                                            : std::clamp(std::sqrt(target/error),.5,5.);
        }
        predicted_error = smooth ? error*growth*growth : 0;
        if (step.endpoint.active()) predicted_error *= growth;
        // A requested sample can be only one tick past a corner. Retry
        // the previously viable span with the usual error checks. Growing
        // from one tick can amplify roundoff in a biased storage variable.
        h = std::min(step.maxstep(t), std::max({h * growth,probe_span,clipped}));
        probe_span = 0;
        events = 0;
    }
    record_predictions();
}

void shooting_stages(const Circuit& c, const Vec& start, const Sample& sample,
                     const Sample& jump, const StageObserver& observe, Stats& stats, const Vec& grid, const TickObserver& local, double strobe) {
    integrate(c,sample,stats,observe,jump,{},nullptr,nullptr,nullptr,nullptr,&start,nullptr,{},grid,local,strobe);
}

void delayed_transient(const Circuit& network, std::span<const Device> histories, Switches* switches,
                       const Sample& sample, Stats& stats, const Sample& jump, const UnresolvedSample& unresolved) {
    integrate(network,sample,stats,{},jump,unresolved,nullptr,nullptr,nullptr,switches,nullptr,nullptr,histories);
}

void switched_transient(Switches& switches, const Sample& sample, Stats& stats,
                        const Sample& jump, const UnresolvedSample& unresolved, TransientProfile* profile,
                        MosSamples* mos) {
    integrate(switches.network,sample,stats,{},jump,unresolved,nullptr,nullptr,profile,&switches,nullptr,mos);
}

Results stage_charge(const Circuit& c, Stats& stats) {
    StageCharge charge(c);
    Meter meter(c,&stats);
    integrate(c, [&](double t, const Vec& x) { meter.sample(t,x,&charge.mean); }, stats, {},
              [&](double t, const Vec& x) { meter.jump(t,x); },
              [&](double t, const Vec& x, const Vec& mean) { meter.unresolved(t,x,mean); }, nullptr, &charge);
    return meter.finish();
}

void transient_stages(const Circuit& c, const Sample& sample, Stats& stats,
                      const std::function<void(double,const Vec&,const Vec&)>& observer,
                      InitialTangent* tangent, const UnresolvedSample& unresolved, const Sample& jump) {
    integrate(c, sample, stats, observer, jump, unresolved, tangent);
}

void transient(const Circuit& c, const Sample& sample, Stats& stats,
               const Sample& jump, const UnresolvedSample& unresolved) {
    transient(c,sample,stats,jump,unresolved,nullptr);
}

void transient(const Circuit& c, const Sample& sample, Stats& stats,
               const Sample& jump, const UnresolvedSample& unresolved, TransientProfile* profile,
               MosSamples* mos) {
    integrate(c, sample, stats, {}, jump, unresolved, nullptr, nullptr, profile, nullptr, nullptr, mos);
}
} // namespace mirch
