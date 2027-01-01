#include "winding_kcl.hpp"
#include "channel_seed.hpp"
#include "junction_diode.hpp"
#include "behavior_events.hpp"
#include "event_charge.hpp"
#include "vswitch.hpp"
#include "analysis.hpp"
#include "level1_bias.hpp"
#include "rc_contact.hpp"
#include "stack_charge.hpp"
#include "stamp.hpp"
#include "magnetics.hpp"
#include "storage.hpp"
#include "compiled_plan.hpp"
#include "dc_balance.hpp"
#include "device_plan.hpp"
#include "initial_tangent.hpp"
#include "bipolar_base.hpp"
#include "nodal_linear.hpp"
#include "diagnose.hpp"
#include "dc_failure.hpp"
#include "dc_sweep.hpp"
#include "voltage_reference.hpp"
#include "probe.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <sstream>
#include <tuple>

namespace mirch {
namespace {

// Weighted union-find. Each parent link holds the voltage and slope
// difference to the parent. Slot zero represents ground.
struct Offset {
    int root;
    double volts = 0, rate = 0;
};
class Forest {
    const Circuit& c;
    bool given;
    vector<Offset> link;
    vector<int> size;
public:
    Forest(const Circuit& c, bool given)
        : c(c), given(given), link(c.nodes+1), size(c.nodes+1, 1) {
        for (int i=0; i<=c.nodes; ++i) link[i].root = i;
    }
    Offset find(int i) {
        auto& a = link[i];
        if (i != a.root) {
            auto r = find(a.root);
            a.root = r.root;
            a.volts += r.volts;
            a.rate += r.rate;
        }
        return a;
    }
    // Returns the representative absorbed by this constraint, or -1
    // for a consistent redundant capacitor voltage.
    int join(const Device& d, double value, double slope = 0) {
        auto a = find(1+d.pin[0]), b = find(1+d.pin[1]);
        double diff = value - (a.volts - b.volts);
        if (a.root == b.root) {
            double scale = std::abs(value) + std::abs(a.volts) + std::abs(b.volts);
            if (!std::isfinite(diff) || std::abs(diff) > 64*std::numeric_limits<double>::epsilon()*scale) {
                throw Error(capacitor_device(d) ? "E_IC" : "E_CONFLICT",
                            diagnostic::constraints(c,given,d,value,a.volts-b.volts,true));
            }
            if (capacitor_device(d)) return -1;
            throw Error("E_SINGULAR",diagnostic::constraints(c,given,d,value,a.volts-b.volts,false));
        }
        double rate = slope - (a.rate - b.rate);
        if (size[a.root] > size[b.root]) {
            std::swap(a, b);
            diff = -diff;
            rate = -rate;
        }
        link[a.root] = {b.root, diff, rate};
        size[b.root] += size[a.root];
        return a.root;
    }
};

double slope(const Source& src) {
    auto& a = src.args;
    if (src.wave == Wave::Sin) return src.sin_slope();
    if (src.wave == Wave::Pulse && a.size() == 7 && a[2] == 0) return (a[1]-a[0])/a[3];
    if (src.wave == Wave::PWL && a.size() >= 4 && a[0] == 0) return (a[3]-a[1])/(a[2]-a[0]);
    return 0;
}

double diode_step(const Device& d, double v) {
    double ideality = d.model.diode().n;
    return std::max(0.1*ideality, 0.6*ideality-v);
}

// Across a sweep only the independent drives change. Reassemble every
// physical Jacobian. Linear checks its pattern and coefficients before
// reusing a factor, and checks the original residual for every RHS.
struct DCWorkspace {
    Vec previous;
    bool screen_contacts = false;
    int point = 0, substeps = 0;
    NodalLinear linear;
    std::unique_ptr<CompiledPlan> plan;
};

// For init=given, V sources fix relative voltages AND relative slopes.
// Contract each source tree for the purpose of computing slopes. On that
// graph each C forest edge gives one independent IC and one extra unknown,
// a relative dV/dt scaled by capacitance. KCL uses ALL capacitors, including
// cycle edges. This also computes source current when C is parallel to V.
struct Problem {
    const Circuit& c;
    bool nonlinear = false;
    vector<const Device*> static_laws; // populated only if these are all nonlinearities
    bool given;
    int n;
    Vec seed;
    DCWorkspace* workspace = nullptr;
    const Vec* anchor = nullptr; // only for implicit relaxation
    Vec reference;
    bool midpoint = false; // retry for unresolved wide contact currents
    DCNodes* refined = nullptr;
    bool wide_result = false;
    double rmin = infinity;
    bool current_drive = false, controlled_drive = false;
    bool screen_contacts = false;
    vector<std::pair<int,double>> driven;
    vector<const Device*> ic, inductors, diodes, bipolars, physics_devs, mos, contacts;
    vector<bool> fixed_current;
    vector<std::pair<const Device*,double>> slope_laws;
    Entries slope_terms;
    struct Capacitor {
        int p, m, a, b;
        double g, bias;
    };
    vector<Capacitor> dynamic;
    vector<Device> charge_constraints, bridges;
    const Vec* left = nullptr;

    // A valid event projection can leave the same tiny algebraic
    // displacement at both stages, no matter how far h shrinks. Reuse
    // the guarded bias polish before publishing the departing state.
    bool event = false;
    Problem(const Circuit& c, bool given, const Vec* rates = nullptr,
            const EventCharge* arrival = nullptr) : c(c), given(given), n(c.size()), seed(n),
            left(arrival ? &arrival->left : nullptr) {
        event = rates && std::any_of(c.devices.begin(), c.devices.end(), [](const Device& d) {
            return d.physics && d.physics->guarded;
        });
        double rmax = 0;
        Forest network(c,given);
        auto winding = [&](const Device& d) {
            if (given) {
                if (fixed_current.empty()) fixed_current.resize(c.size());
                fixed_current[d.branch] = true;
                inductors.push_back(&d);
                seed[d.branch] = d.ic;
            } else network.join(d, 0);
        };
        int nonlinear_devices = 0;
        vector<const Device*> caps;
        for (auto& d : c.devices) {
            switch (d.kind) {
            case Kind::R:
                rmin = std::min(rmin,d.value);
                rmax = std::max(rmax,d.value);
                if (!given && d.branch < 0 && d.pin[0] >= 0 && d.pin[1] >= 0 &&
                    d.pin[0] != d.pin[1])
                    contacts.push_back(&d);
                break;
            case Kind::G:
                if (d.value && d.pin[0] != d.pin[1] && d.pin[2] != d.pin[3])
                    controlled_drive = true;
                break;
            case Kind::I: {
                if (given || d.pin[0] == d.pin[1]) break;
                double amps = std::abs(d.source.at(0,d.value));
                if (!amps) break;
                current_drive = true;
                if (d.pin[0] >= 0) driven.emplace_back(d.pin[0],amps);
                if (d.pin[1] >= 0) driven.emplace_back(d.pin[1],amps);
                break;
            }
            case Kind::V: {
                double volts = d.source.at(0,d.value);
                network.join(d,volts,rates ? rates->at(d.branch) : given ? slope(d.source) : 0);
                if (!given && volts)
                    driven.emplace_back(d.branch,std::abs(volts));
                break;
            }
            case Kind::L: winding(d); break;
            case Kind::C:
                if (given) caps.push_back(&d);
                break;
            case Kind::NPN:
            case Kind::PNP: {
                if (given && !arrival && d.model.bipolar->stores_charge())
                    throw Error("E_IC", d.origin + " " + d.name +
                                " has internal charge without explicit initial data. Use a DC or prebias start.");
                bipolars.push_back(&d);
                ++nonlinear_devices;
                break;
            }
            case Kind::D:
                diodes.push_back(&d);
                ++nonlinear_devices;
                break;
            case Kind::NMOS:
            case Kind::PMOS:
                ++nonlinear_devices;
                if (d.physics) physics_devs.push_back(&d);
                mos.push_back(&d);
                if (given && !arrival && (d.model.level != 1 || d.model.cgs || d.model.cgd))
                    throw Error("E_IC", d.origin + " " + d.name +
                                " has internal charge without explicit initial data. Use a DC or prebias start.");
                break;
            case Kind::OSDI:
                if (given && !arrival) throw Error("E_IC",d.name + " requires DC or prebias initialization.");
                ++nonlinear_devices;
                break;
            case Kind::Physics:
                if (flux_coil(d)) { winding(d); break; }
                if (capacitor_device(d)) {
                    if (given) caps.push_back(&d);
                    break;
                }
                if (d.physics && d.physics->model) {
                    const auto& props = physics_model_props(*d.physics->model);
                    if (!props.is_linear) {
                        ++nonlinear_devices;
                        if (d.physics->behavior && !d.physics_count) static_laws.push_back(&d);
                    }
                    if (given && !arrival && props.has_charge && (!junction_diode(d) || junction_storage(d)))
                        throw Error("E_IC", d.origin + " " + d.name +
                                    " has internal charge without explicit initial data. Use a DC or prebias start.");
                    if (!given && d.physics->model->id == "sat_inductor" && d.physics->params[2] == 0.0)
                        network.join(d, 0);
                    physics_devs.push_back(&d);
                }
                break;
            default: break;
            }
        }
        nonlinear = nonlinear_devices != 0;
        if (given || int(static_laws.size()) != nonlinear_devices) static_laws.clear();
        screen_contacts = rmin < std::sqrt(std::numeric_limits<double>::epsilon()) * rmax;
        if (!caps.empty() || (arrival && !arrival->flows.empty())) {
            vector<Offset> sources;
            sources.reserve(c.nodes+1);
            for (int i=0; i<=c.nodes; ++i) sources.push_back(network.find(i));
            vector<int> aux(c.nodes+1, -1);
            Vec scale(c.nodes+1);
            auto initial_cap = [](const Device& d) {
                return voltage_cap(d) ? differential_cap(d,d.ic) : storage(d,0);
            };
            for (auto d : caps) {
                int k = network.join(*d, d->ic);
                if (k < 0) continue;
                aux[k] = n++;
                ic.push_back(d);
            }
            // The arriving nonlinear charge coordinates and ordinary
            // capacitors share one voltage forest. Duplicate constraints
            // do not introduce duplicate rates or duplicate KCL rows.
            if (arrival) {
                charge_constraints.reserve(std::min(size_t(c.nodes),arrival->flows.size()));
                for (auto [row,p,m,g,device] : arrival->flows) {
                    if (network.find(p+1).root == network.find(m+1).root) continue;
                    auto& d = charge_constraints.emplace_back();
                    d.kind = Kind::C;
                    d.pin = {p,m,-1,-1};
                    d.origin = device->origin;
                    d.name = device->name + " charge";
                    d.ic = get(arrival->left,p) - get(arrival->left,m);
                    int k = network.join(d,d.ic);
                    aux[k] = n++;
                    ic.push_back(&d);
                }
            }
            // Find redundant voltage rows only after joining ALL stored
            // differences. For example, ddt(V(out)) holds the arriving
            // V(out) just as a parallel capacitor would. When the drive
            // and its controls are fixed, check its value and impose its
            // derivative on the slopes. EventCharge supplies idt rates.
            // Pure voltage-source loops still need the original rank test.
            auto fixed = [&](int a,int b) { return network.find(a+1).root == network.find(b+1).root; };
            bool cascade = false;
            vector<const Device*> pending;
            for (auto d : physics_devs) {
                if (!d->physics->behavior || d->branch < 0 || (d->physics_count && !arrival)) continue;
                const auto& pins = d->physics->resolved_pins;
                if (sources[pins[0]+1].root == sources[pins[1]+1].root) continue;
                if (fixed(pins[0],pins[1])) {
                    if (BehaviorSlope::constrained(*d,fixed)) {
                        slope_laws.emplace_back(d,0);
                        continue;
                    }
                    cascade = true;
                }
                if (arrival) pending.push_back(d);
            }
            // A smooth behavioral voltage driven by held differences
            // may in turn control a loaded output through more sources.
            // Carry the intermediate rates through KVL' in either deck
            // order. Hold only voltages already satisfying their law on
            // arrival. A jumping algebraic output needs its original KVL.
            if (cascade) bridges.reserve(pending.size());
            while (cascade && !pending.empty()) {
                auto count = pending.size();
                std::erase_if(pending,[&](const Device* d) {
                    if (!BehaviorSlope::constrained(*d,fixed)) return false;
                    const auto& pins = d->physics->resolved_pins;
                    int p = pins[0], m = pins[1];
                    if (!fixed(p,m)) {
                        auto law = d->physics->model->build.target<BehaviorLaw>();
                        if (law->dynamic_condition) return false;
                        Vec scratch, distances;
                        double value = law->sample(*d->physics,arrival->left,nullptr,0,scratch,distances);
                        double held = get(arrival->left,p)-get(arrival->left,m);
                        double round = 64*std::numeric_limits<double>::epsilon()*(std::abs(value)+std::abs(held));
                        // The scalar replay and a compiled KVL stamp can round
                        // a nearly cancelled output differently. Apply the same
                        // voltage residual floor as the held row below.
                        if (!law->piecewise_constant()) round += 1e-12;
                        if (!(std::abs(value-held) <= round)) return false;
                        double cap = std::max(scale[network.find(p+1).root],scale[network.find(m+1).root]);
                        int k = network.join(*d,held);
                        scale[network.find(p+1).root] = cap ? cap : 1.;
                        aux[k] = n++;
                        auto& edge = bridges.emplace_back();
                        edge.kind = Kind::C;
                        edge.name = d->name;
                        edge.origin = d->origin;
                        edge.pin = {p,m,-1,-1};
                        edge.ic = held;
                        ic.push_back(&edge);
                    }
                    slope_laws.emplace_back(d,0);
                    return true;
                });
                if (count == pending.size()) break;
            }
            // Normalize rates coupled by a difference together. A source
            // tree without a free rate (usually ground) cannot couple
            // them. Otherwise a bulk capacitor can amplify a junction's
            // roundoff by Cbulk/Cj in the auxiliary update test. Preserve
            // the common normalization for coupled behavioral slope laws.
            bool split = arrival && slope_laws.empty();
            vector<int> groups(split ? c.nodes+1 : 0);
            std::iota(groups.begin(),groups.end(),0);
            auto group = [&](int i) {
                int root = sources[i+1].root;
                while (groups[root]!=root) {
                    groups[root] = groups[groups[root]];
                    root = groups[root];
                }
                return root;
            };
            auto link = [&](int i,int j) {
                if (aux[sources[i+1].root] >= 0 && aux[sources[j+1].root] >= 0)
                    groups[group(i)] = group(j);
            };
            if (split) {
                for (auto d : caps) link(d->pin[0],d->pin[1]);
                for (const auto& f : arrival->flows) link(f.p,f.m);
            }
            auto index = [&](int p,int m) {
                if (!split) return network.find(p+1).root;
                return group(aux[sources[p+1].root] >= 0 ? p : m);
            };
            if (arrival) for (const auto& f : arrival->flows) {
                auto& s = scale[index(f.p,f.m)];
                s = std::max(s,std::abs(f.slope));
            }
            for (auto d : caps) {
                auto& s = scale[index(d->pin[0],d->pin[1])];
                s = std::max(s, initial_cap(*d));
            }
            if (!slope_laws.empty())
                prepare_slope_laws(network,sources,aux,scale,arrival);
            for (auto d : caps) {
                int p = d->pin[0], m = d->pin[1];
                auto a = sources[p+1], b = sources[m+1];
                const double c0 = initial_cap(*d);
                double g = c0 / scale[index(p,m)];
                // At an imposed v(0), Q' = C v' + C' v(0).
                double bias = c0*(a.rate-b.rate) + storage_rate(*d,0)*d->ic;
                dynamic.push_back({p, m, aux[a.root], aux[b.root], g, bias});
            }
            if (arrival) for (auto [row,p,m,g,device] : arrival->flows) {
                auto a = sources[p+1], b = sources[m+1];
                double coefficient = g/scale[index(p,m)];
                if (coefficient == 0 || !std::isfinite(coefficient))
                    throw Error("E_SWITCH",device->name + " unresolved differential charge scale.");
                dynamic.push_back({row,-1,aux[a.root],aux[b.root],coefficient,g*(a.rate-b.rate)});
            }
            seed.resize(n);
        }
        if (arrival && !arrival->terminals.empty()) {
            std::copy(arrival->left.begin(),arrival->left.end(),seed.begin());
            return;
        }
        // A PNP emitter connected directly to a positive supply may
        // otherwise start dozens of thermal voltages above its free base.
        // Ramp from zero under the same junction damping used in Newton.
        if (!bipolars.empty()) return;
        // Voltage constraints already prescribe these junction biases.
        // They cannot be changed by damping a free voltage update.
        auto imposed = [&](const Device* d) {
            return network.find(d->pin[0]+1).root == network.find(d->pin[1]+1).root;
        };
        std::erase_if(diodes, imposed);
        seed_voltages(network,seed);
        seed_domains(network);
        if (overbiased()) {
            // A free terminal can start hundreds of volts from its local
            // reference. Shift entire source trees together, trying zero
            // bias across a spanning forest of the free junctions. These
            // extra joins affect only the guess, never the equations.
            for (auto d : diodes) if (!imposed(d)) network.join(*d, 0);
            seed_voltages(network,seed);
            // Loops can obstruct zero bias. In that case ramp from zero
            // like the bipolar path before evaluating any exponential.
            if (overbiased()) std::fill_n(seed.begin(), c.nodes, 0.);
        }
    }

    void prepare_slope_laws(Forest& network, const vector<Offset>& sources, const vector<int>& aux,
                            const Vec& scale, const EventCharge* arrival) {
        if (!arrival) seed_voltages(network,seed);
        if (fixed_current.empty()) fixed_current.resize(c.size());
        for (auto& [d,bias] : slope_laws) {
            const Vec& imposed = arrival ? arrival->left : seed;
            BehaviorSlope slope(*d);
            slope.evaluate(*d,imposed,0);
            const auto& pins = d->physics->resolved_pins;
            const auto* law = d->physics->model->build.target<BehaviorLaw>();
            double demand = slope.value[law->root];
            if (!std::isfinite(demand))
                throw Error("E_DEVICE",d->name + " has nonfinite imposed voltage.");
            double held = get(imposed,pins[0])-get(imposed,pins[1]);
            double limit = 64*std::numeric_limits<double>::epsilon()*(std::abs(demand)+std::abs(held));
            // A latched event can sit one timestamp beyond the
            // predicate root. Use the ordinary voltage residual
            // floor only when an arm can move with that endpoint.
            if (arrival && std::abs(demand-held) > limit && !law->piecewise_constant()) limit += 1e-12;
            if (!(std::abs(demand-held) <= limit))
                throw Error(arrival ? "E_SWITCH" : "E_IC",d->name + " requires " +
                    diagnostic::quantity(demand,"V") + " across a capacitor path held at " +
                    diagnostic::quantity(held,"V") + ". A voltage jump would require an impulse "
                    "of current. Use a finite slew or series resistance." +
                    (law->states.empty() ? "" : " An idt() in an inactive arm still integrates."
                        " To gate integration, put the condition inside idt()."));
            // Multiply KVL' by the component's capacitance scale.
            // Like the winding IC equations this row now tests amps.
            int row = d->branch;
            fixed_current[row] = true;
            double cap = scale[network.find(pins[0]+1).root];
            bias = -cap*slope.value[slope.clock];
            auto term = [&](int pin, double gain) {
                auto source = sources[pin+1];
                bias += cap*gain*source.rate;
                if (aux[source.root] >= 0)
                    slope_terms.push_back({row,aux[source.root],gain*cap/scale[network.find(pin+1).root]});
            };
            term(pins[0],1.);
            term(pins[1],-1.);
            for (size_t i=0; i<slope.partial.size(); ++i)
                term(pins[i+2],-slope.value[slope.partial[i]]);
        }
    }

    // A high-side circuit may be tied to ground only through a voltage
    // source. Seed its free nodes at that reference, including electrical
    // nodes inside compact models. Otherwise a 1 V device may see the
    // entire bus voltage on its very first Newton evaluation.
    void seed_domains(Forest& network) {
        if (given || mos.empty() || !c.nodeset.empty() ||
            std::none_of(mos.begin(),mos.end(),[&](auto d) {
                return d->pin[3] >= 0 && seed[d->pin[3]] != 0 &&
                       std::ranges::min(d->pin) >= 0;
            })) return;
        reference = voltage_references(c);
        if (reference.empty()) return;
        int fixed = network.find(0).root;
        for (int i=0; i<c.nodes; ++i)
            if (network.find(i+1).root != fixed) seed[i] += reference[i];
    }

    void seed_voltages(Forest& network, Vec& state) const {
        auto ground = network.find(0);
        for (int i=0; i<c.nodes; ++i) {
            auto a = network.find(i+1);
            if (a.root == ground.root) state[i] = a.volts - ground.volts;
            else state[i] = a.volts + (reference.empty() ? 0 : reference[i]);
        }
    }

    // With cold or tiny junctions the zero-bias conductance can round
    // away next to a contact. Translate each free, current-driven tree
    // to the first forward junction that could carry its net injection.
    // This preserves the source constraints even on a high common mode.
    void seed_bases(Forest& network, Vec& state) const {
        auto root = [&](int node) { return network.find(node+1).root; };
        Vec current(c.nodes+1), shift(c.nodes+1,infinity);
        for (const auto& d : c.devices) if (d.kind == Kind::I) {
            double amps = d.source.at(0,d.value);
            current[root(d.pin[0])] -= amps;
            current[root(d.pin[1])] += amps;
        }
        int ground = root(-1);
        for (auto d : bipolars) {
            auto [col,b,e,sub] = d->pin;
            int tree = root(b);
            double sign = d->kind == Kind::NPN ? 1 : -1;
            double amps = sign*current[tree];
            if (tree == ground || !(amps > 0)) continue;
            const auto& m = *d->model.bipolar;
            auto junction = [&](int pin, double is, double emission, double gain) {
                if (!is || root(pin) != ground) return;
                double v = emission*m.vt*std::log1p((amps/d->value)*(gain/is));
                double move = sign*(get(state,pin)-get(state,b))+v;
                if (std::isfinite(move)) shift[tree] = std::min(shift[tree],move);
            };
            junction(e,m.is,m.nf,m.bf);
            junction(e,m.ise,m.ne,1);
            junction(col,m.is,m.nr,m.br);
            junction(col,m.isc,m.nc,1);
        }
        for (int i=0; i<c.nodes; ++i) {
            int tree = root(i);
            if (std::isfinite(shift[tree])) state[i] += current[tree] > 0 ? shift[tree] : -shift[tree];
        }
    }

    // A drain behind a wire may start hundreds of volts away from its
    // rail. After an unsuccessful solve, try the zero-load voltage of a
    // minimum-resistance forest. Preserve all ideal voltage constraints.
    // These extra joins affect only the guess and carry no current.
    bool contact_seed(Vec& state) const {
        const bool base = current_drive && !bipolars.empty();
        if (given || (mos.empty() && bipolars.empty()) || (!base && !std::isfinite(rmin))) return false;
        Forest network(c,false);
        vector<const Device*> wires;
        for (const auto& d : c.devices) {
            if (d.kind == Kind::V) network.join(d,d.source.at(0,d.value));
            if (d.kind == Kind::L) network.join(d,0);
            if (d.kind == Kind::R || spreading_contact(d)) wires.push_back(&d);
        }
        std::stable_sort(wires.begin(),wires.end(),[](auto a,auto b) { return a->value < b->value; });
        for (auto wire : wires)
            if (network.find(wire->pin[0]+1).root != network.find(wire->pin[1]+1).root)
                network.join(*wire,0);
        state = seed;
        seed_voltages(network,state);
        if (base) seed_bases(network,state);
        return state != seed;
    }

    bool overbiased() const {
        for (auto d : diodes)
            if (get(seed,d->pin[0]) - get(seed,d->pin[1]) > diode_step(*d,0)) return true;
        return false;
    }

    void evaluate(const Vec& x, System& s, double shunt, Vec& scale, DCBalance* dc = nullptr,
                  Vec* model_scale = nullptr) const {
        if (dc) dc->begin();
        stamp_dc(c,x,refined && !refined->v.empty() ? refined : nullptr,s,scale,dc,model_scale);
        // At an event the junction charge holds vj. Rounding vp-vn
        // before subtracting vj can toggle the inferred series current
        // by ulp(vj)/Rs on every Newton step. Form the contact drop
        // first, keeping the same KVL row, Jacobian and update test.
        if (left) for (auto d : physics_devs) if (junction_diode(*d) && junction_storage(*d)) {
            int p = d->pin[0], m = d->pin[1], i = d->branch;
            double r = junction_resistance(*d,c.opt.temp_c+273.15);
            if (!r) continue;
            double drop = refined && !refined->v.empty() ?
                double(refined->wide_drop(p,m) - x[d->physics_start]) :
                double(detail::DoubleDouble::sum(get(x,p),-get(x,m)) - x[d->physics_start]);
            s.f[i] = std::fma(-r,x[i],drop);
        }
        if (!fixed_current.empty()) {
            std::erase_if(s.df, [&](Entry e) {
                return fixed_current[e.row];
            });
            for (auto [d,bias] : slope_laws) s.f[d->branch] = bias;
            for (auto e : slope_terms) {
                s.f[e.row] += e.value*x[e.col];
                s.df.push_back(e);
            }
            for (auto d : inductors) {
                int k = d->branch;
                s.f[k] = x[k] - d->ic;
                s.df.push_back({k,k,1});
            }
        }
        if (!dynamic.empty()) {
            s.f.resize(n);
            for (auto [p, m, a, b, g, bias] : dynamic) {
                double i = bias + g*(get(x,a)-get(x,b));
                auto add = [&](int row, double sign) {
                    if (row < 0) return;
                    if (dc && row<c.nodes) dc->flow(s.f,row,-1,sign*i);
                    else s.f[row] += sign*i;
                    scale[row] += std::abs(i);
                    if (a >= 0) s.df.push_back({row,a,sign*g});
                    if (b >= 0) s.df.push_back({row,b,-sign*g});
                };
                add(p, 1);
                add(m, -1);
            }
            int k = c.size();
            for (auto d : ic) {
                int p = d->pin[0], m = d->pin[1];
                // Reimpose the arriving differences without rounding
                // their offsets a second time at high common mode.
                if (left && k >= n-static_cast<int>(charge_constraints.size()))
                    s.f[k] = (get(x,p)-get(*left,p)) - (get(x,m)-get(*left,m));
                else s.f[k] = get(x,p) - get(x,m) - d->ic;
                if (p >= 0) s.df.push_back({k,p,1});
                if (m >= 0) s.df.push_back({k,m,-1});
                ++k;
            }
        }
        if (dc) dc->finish(s);
        if (shunt) {
            for (int i=0; i<c.nodes; ++i) {
                double base = anchor ? (*anchor)[i] : (reference.empty() ? 0 : reference[i]);
                double correction = shunt*(x[i] - base);
                s.f[i] += correction;
                scale[i] += std::abs(correction);
                s.df.push_back({i,i,shunt});
            }
        }
    }
};

// A component exchanging only prescribed currents with the rest of the
// circuit has a dependent sum of KCL rows, even at zero net current.
void check_ground(const Circuit& c, bool given, const vector<Device>& storage = {}) {
    vector<int> parent(c.nodes+1);
    std::iota(parent.begin(), parent.end(), 0);
    auto root = [&](int k) {
        while (k != parent[k]) {
            parent[k] = parent[parent[k]];
            k = parent[k];
        }
        return k;
    };
    auto connect = [&](int p, int m) { parent[root(p+1)] = root(m+1); };
    for (const auto& d : storage) connect(d.pin[0],d.pin[1]);
    for (auto& d : c.devices) {
        if (d.kind == Kind::I || (!given && d.kind == Kind::C) || (given && d.kind == Kind::L)) continue;
        if (d.kind == Kind::NPN || d.kind == Kind::PNP) {
            connect(d.pin[0],d.pin[1]);
            connect(d.pin[0],d.pin[2]);
            if (d.model.bipolar->iss) connect(d.pin[0],d.pin[3]);
        } else if (d.kind == Kind::NMOS || d.kind == Kind::PMOS) {
            connect(d.pin[0], d.pin[2]);
            if (d.model.level != 1 && d.model.level != 2) {
                connect(d.pin[0], d.pin[1]);
                connect(d.pin[0], d.pin[3]);
#ifdef MIRCH_BSIM4
                for (int i = 0; i < d.bsim_count; ++i) connect(d.pin[0], d.bsim_start+i);
#endif
#ifdef MIRCH_OSDI
                for (int i = 0; i < d.osdi_count; ++i) connect(d.pin[0], d.osdi_start+i);
#endif
            }
#ifdef MIRCH_OSDI
        } else if (d.kind == Kind::OSDI) {
            // A descriptor can refer to implicit ground. The Jacobian
            // solve, not this structural precheck, determines its rank.
            for (int p : d.osdi_binding->pins) connect(p,-1);
            for (int j = 0; j < d.osdi_count; ++j) connect(d.osdi_start+j,-1);
#endif
        } else if (d.kind == Kind::Physics && d.physics && d.physics->model) {
            const auto& m = *d.physics->model;
            if (d.physics->behavior)
                for (int i = 0; i < d.physics_count; ++i) connect(d.physics_start+i,-1);
            if (int sink = thermal_sink_pin(d); sink >= 0) {
                // Heat can leave through Rth, but charge cannot.
                if (m.id != "thermal_case") connect(d.pin[0], d.pin[1]);
                connect(d.physics_start, d.pin[sink]);
            } else if (junction_diode(d)) {
                connect(d.pin[0],d.pin[1]);
                connect(d.physics_start,-1); // local difference, independent of common mode
            } else if (capacitor_device(d)) {
                if (given) connect(d.pin[0], d.pin[1]);
            } else if (d.physics->behavior && d.branch >= 0) {
                // An imposed voltage ties the two outputs even when
                // the controlling expression has zero derivative.
                connect(d.pin[0], d.pin[1]);
            } else if (nonlinear_coil(d)) {
                if (!given) connect(d.pin[0], d.pin[1]);
            } else {
                const auto& props = physics_model_props(m);
                std::vector<int> pins = d.physics->resolved_pins;
                if (pins.empty()) resolve_physics_pins(d, pins);
                for (auto [r, col] : props.df_sparsity) {
                    if (r < int(pins.size()) && col < int(pins.size()) &&
                        pins[r] < c.nodes && pins[col] < c.nodes)
                        connect(pins[r], pins[col]);
                }
                // Internal thermal/self-damped nodes connect to reference ground via their self-path.
                for (int p = 0; p < m.num_ports(); ++p) {
                    if (m.ports[p].is_internal && p < int(pins.size()) && pins[p] >= 0 && pins[p] < c.nodes)
                        connect(pins[p], -1);
                }
            }
        } else connect(d.pin[0], d.pin[1]);
    }
    for (int i=0; i<c.nodes; ++i) {
        if (root(i+1) == root(0)) continue;
        vector<bool> island(c.nodes);
        for (int j=i; j<c.nodes; ++j) island[j] = root(j+1) == root(i+1);
        throw Error("E_SINGULAR",diagnostic::isolated(c,given,i,island));
    }
}

struct Residual {
    int row = -1;
    double scaled = 0;
    double physical = 0;
    bool amps = false;
    double limit = 0;
    enum Scope { Equation, Drive, WeakReturn } scope = Equation;
};

double voltage_limit(double scale) {
    return 1e-12 + 128*std::numeric_limits<double>::epsilon()*scale;
}

double update_limit(const Problem& p, int i, double x) {
    return (i < p.c.nodes ? 1e-11 : 1e-13) + 1e-10*std::abs(x);
}

bool moving_output(const Device& d, const Vec& x, const Vec& dx, DCCheck* check = nullptr) {
    int a = d.pin[0], b = d.pin[1];
    double scale = std::max(std::abs(get(x,a)),std::abs(get(x,b)));
    double limit = std::sqrt(std::numeric_limits<double>::epsilon())*scale;
    double change = get(dx,a)-get(dx,b);
    if (std::abs(change) <= limit) return false;
    if (check) *check = {d.name,"output","V",change,limit,limit ? std::abs(change)/limit : infinity};
    return true;
}

// A correction proportional to a vanishing output may never pass a
// relative test. Probe the exact zero without introducing an absolute
// acceptance floor, which could hide an inconsistent feedback branch.
bool zero_output_trial(const Problem& p, const Device& d, Vec& x, const Vec& dx) {
    Vec trial = x;
    // Include intermediate nodes and source currents. A split lead
    // or a voltage source under load can shrink with the output.
    for (int i=0; i<p.n; ++i) {
        double limit = i < p.c.nodes ? voltage_limit(0) : update_limit(p,i,0);
        if (std::abs(x[i]) <= limit && std::abs(x[i]+dx[i]) < std::abs(x[i]))
            trial[i] = 0;
    }
    int a = d.pin[0], b = d.pin[1];
    if (get(trial,a) == get(x,a) && get(trial,b) == get(x,b)) return false;
    // Opposite arms of a discontinuity can have identical slopes.
    for (auto source : p.static_laws) {
        auto law = source->physics->model->build.target<BehaviorLaw>();
        if (!law || law->dynamic_condition) return false;
    }
    System probe;
    try {
        // A tiny nonzero root can coexist with a zero root, even a
        // singular one. Stay on the same rounded Jacobian. Compare
        // individual stamps before summation in either solver path.
        stamp(p.c,x,0,probe);
        auto before = std::move(probe.df);
        auto residual = std::move(probe.f);
        stamp(p.c,trial,0,probe);
        // Do not erase an unrelated tiny signal. Every changed row
        // and every affected balance must vanish at the trial.
        for (int i=0; i<p.n; ++i)
            if (probe.f[i] && (trial[i] != x[i] || probe.f[i] != residual[i])) return false;
        if (!std::equal(before.begin(),before.end(),probe.df.begin(),probe.df.end(),
                        [](Entry a, Entry b) {
                            return a.row == b.row && a.col == b.col && a.value == b.value;
                        })) return false;
    } catch (const Error& e) {
        if (e.code == "E_DEVICE") return false; // zero outside the law's domain
        throw;
    }
    if (p.refined && !p.refined->v.empty())
        for (int i=0; i<p.c.nodes; ++i) if (trial[i] != x[i]) p.refined->v[i] = 0;
    x.swap(trial);
    return true;
}

Residual worst(const Problem& p, const Vec& x, const System& s, Vec& scale) {
    scale.resize(p.n, 0);
    if (s.csc && s.csc->pattern) {
        const auto& pat = *s.csc->pattern;
        const auto& fa = s.csc->df_abs;
        for (int j = 0; j < pat.n; ++j) {
            double ax = std::abs(x[j]);
            for (int t = pat.col[j]; t < pat.col[j + 1]; ++t)
                if (pat.row[t] >= p.c.nodes) scale[pat.row[t]] += fa[t] * ax;
        }
    } else {
        for (auto e : s.df)
            if (e.row >= p.c.nodes) scale[e.row] += std::abs(e.value*x[e.col]);
    }
    Residual r;
    for (int i=0; i<p.n; ++i) {
        bool amps = i < p.c.nodes || (i < p.c.size() && !p.fixed_current.empty() && p.fixed_current[i]);
        // A 1 V common mode across a tiny resistor can make |J| |x|
        // arbitrarily large while true branch currents remain small.
        double limit = amps ? 1e-15 + 1e-10*scale[i]
                            : voltage_limit(scale[i]);
        if (!std::isfinite(s.f[i]) || !std::isfinite(limit))
            throw Error("E_NONFINITE", "Nonfinite initial balance. Check initial voltages and device values.");
        double ratio = std::abs(s.f[i])/limit;
        if (ratio > r.scaled) r = {i, ratio, s.f[i], amps, limit};
    }
    return r;
}

string row_name(const Problem& p, int row) {
    return row < p.c.size() ? p.c.names[row] : p.ic[row-p.c.size()]->name;
}

DCCheck residual_check(const Problem& p, Residual r) {
    if (r.row < 0) return {};
    const char* kind = r.scope == Residual::WeakReturn ? "weak_return" :
                       r.scope == Residual::Drive ? "drive" : "equation";
    const char* unit = is_thermal_node(p.c,r.row) ? "W" : r.amps ? "A" : "V";
    return {row_name(p,r.row),kind,unit,r.physical,r.limit,r.scaled};
}

[[noreturn]] void rounding_failure(bool given, const string& state, const string& name,
                                    const char* unit, double value, double limit) {
    auto dc = std::make_shared<DCFailure>();
    dc->code = "E_RESIDUAL";
    dc->given = given;
    dc->stage = "rounding";
    dc->failed_test = "residual";
    double ratio = limit > 0 && std::isfinite(limit) ? std::abs(value)/limit : infinity;
    dc->residual = {name,"equation",unit,value,limit,ratio};
    throw Error(dc->code, "Rounding the " + state + " leaves " +
        diagnostic::quantity(value,unit) + " at " + name + ", limit " +
        diagnostic::quantity(limit,unit) + ". Check small voltage differences and conditioning.", dc);
}

// Only revisit the last rejected correction. A large residual need not
// belong to the variable that prevented the update test from passing.
DCCheck update_check(const Problem& p, const Vec& x, const Vec& dx) {
    int row = 0;
    double worst = -1;
    bool small = true;
    for (int i=0; i<p.n; ++i) {
        double limit = update_limit(p,i,x[i]);
        if (std::abs(dx[i]) > limit) small = false;
        double ratio = std::abs(dx[i])/limit;
        if (ratio > worst) { worst = ratio; row = i; }
    }
    bool node = row < p.c.nodes;
    DCCheck check{row_name(p,row),node ? "node" : row < p.c.size() ? "current" : "slope",
                  is_thermal_node(p.c,row) ? "K" : node ? "V" : "A",
                  dx[row],update_limit(p,row,x[row]),worst};
    if (small) for (auto d : p.diodes) {
        int a = d->pin[0], b = d->pin[1];
        double limit = voltage_limit(std::abs(get(x,a)) + std::abs(get(x,b)));
        double dv = get(dx,a)-get(dx,b);
        double ratio = std::abs(dv)/limit;
        if (ratio > check.ratio) check = {d->name,"junction","V",dv,limit,ratio};
    }
    return check;
}

[[noreturn]] void failure(const Problem& p, Residual r, int iterations, double shunt,
                          std::shared_ptr<DCFailure> detail) {
    auto& c = p.c;
    std::ostringstream msg;
    msg << (p.left ? "Event projection" : p.given ? "Initialization" : "DC bias")
        << " failed after " << iterations << " iterations";
    bool thermal = is_thermal_node(c,r.row);
    if (shunt) msg << " with a temporary shunt of " << diagnostic::quantity(shunt,thermal ? "W/K" : "S");
    if (r.row >= 0) {
        string name = row_name(p,r.row);
        string where = r.row < c.size() ? diagnostic::connected(c,r.row)
                                       : p.ic[r.row-c.size()]->origin;
        msg << ". Largest residual " << (r.scope == Residual::WeakReturn ? "across weak returns around " : "at ")
            << name << " is "
            << diagnostic::quantity(r.physical,thermal ? "W" : r.amps ? "A" : "V")
            << " (" << r.scaled << " times the limit).";
        if (!where.empty()) msg << " Check " << where << ".";
        if (thermal) msg << " Verify thermal paths and bias. Try a transient with a load ramp.";
        else if (p.nonlinear) msg << " Verify bias and connectivity.";
        else msg << " Check for small voltage drops lost to rounding.";
    } else msg << ". Newton updates stalled. Check bias and connectivity.";
    if (detail) {
        detail->endpoint_residual = residual_check(p,r);
        const auto& u = detail->update;
        msg << " The last full Newton check failed "
            << (detail->failed_test == "both" ? "both tests" : "the " + detail->failed_test + " test")
            << ". Largest scaled update at " << u.name << " was "
            << diagnostic::quantity(u.value,u.unit) << " (" << u.ratio << " times the limit).";
    } else {
        detail = std::make_shared<DCFailure>();
        detail->residual = residual_check(p,r);
        detail->failed_test = "residual";
    }
    throw Error("E_CONVERGENCE", msg.str(), std::move(detail));
}

// The Level 1 current is affine along a step if both channel ends
// remain off, or if the source overdrive is fixed and the other end
// stays pinched off. In saturation only the linear lambda term moves.
// Test both endpoints since overdrive is affine without body effect.
bool affine_channel(const Device& d, const Vec& x, const Vec& dx) {
    if (d.model.level != 1 || d.model.gamma) return false;
    auto [a,g,b,body] = d.pin;
    double sign = d.kind == Kind::NMOS ? 1 : -1;
    auto off = [&](int node) {
        double over = sign*(get(x,g)-get(x,node)-d.model.vto);
        return over <= 0 && over + sign*(get(dx,g)-get(dx,node)) <= 0;
    };
    return (off(a) && (off(b) || get(dx,g) == get(dx,b))) ||
           (off(b) && get(dx,g) == get(dx,a));
}

#ifdef MIRCH_OSDI
// CMG 107 and PSP off currents can change by a few zeptoamperes from one
// evaluation to the next. A sub-pS stack then jitters by nanovolts even
// with a solvable Jacobian. Never infer this from the worst residual:
// the larger ddrop/sdrop residuals are local voltage constraints.
struct StackCheck {
    vector<unsigned char> signs;
    int trials = 0, consecutive = 0;
    Vec positive, negative;

    double check(const Problem& p, const Vec& x, const Vec& dx, const System& s, int balanced) {
        constexpr double amps = 1e-17; // 1% of the smallest KCL budget
        double peak = 0;
        const int n = p.c.nodes;
        auto moving = [&](int i) {
            return i >= 0 && std::abs(dx[i]) > update_limit(p,i,x[i]);
        };
        // Start after two balanced iterations. Require five more tiny
        // corrections and a direction reversal on each unsettled node.
        // Keep checking original KCL, drive and linear-solve limits.
        if (balanced == 3) trials = 0;
        if (!trials) {
            signs.assign(n,0);
            positive.assign(n,-infinity);
            negative.assign(n,infinity);
        }
        bool crossed = true, bracketed = true;
        for (int i=0; i<p.n; ++i) if (moving(i)) {
            if (i >= n || std::abs(dx[i]) > 1e-6) {
                trials = 0;
                return 0;
            }
            signs[i] |= dx[i] > 0 ? 1 : 2;
            crossed &= signs[i] == 3;
            if (dx[i] > 0) positive[i] = x[i];
            else negative[i] = x[i];
            double gap = negative[i]-positive[i];
            bracketed &= gap > 0 && gap <= update_limit(p,i,x[i]);
            peak = std::max(peak,std::abs(dx[i]));
        }
        if (++trials < 5 || !crossed) return 0;
        // Only allow weak drain/source stacks, possibly wired through
        // resistors. Exclude body controls, imposed drives, and
        // all local auxiliary drops. A small net conductance obtained by
        // cancellation in a controlled circuit is not sufficient.
        vector<bool> intrinsic(n);
        vector<int> paired(n,-1);
        bool stack = false;
        for (const auto& d : p.c.devices) {
            switch (d.kind) {
            case Kind::C: break;
            case Kind::R:
                if ((moving(d.pin[0]) || moving(d.pin[1])) &&
                    std::abs(get(dx,d.pin[0])-get(dx,d.pin[1])) > amps*d.value) return 0;
                break;
            case Kind::I:
            case Kind::V:
                if (moving(d.pin[0]) || moving(d.pin[1])) return 0;
                break;
            case Kind::NMOS:
            case Kind::PMOS:
                // PSP can expose the weak channel directly at D and S.
                // Require every private voltage to have settled, including
                // any series contacts. Bound all four terminal currents
                // and every private row, not just the moving terminals.
                if (d.model.psp()) {
                    if (moving(d.pin[1]) || moving(d.pin[3])) return 0;
                    for (int pin : d.pin) if (pin >= 0) intrinsic[pin] = true;
                    for (int k=0; k<d.osdi_count; ++k) {
                        int i = d.osdi_start+k;
                        if (moving(i)) return 0;
                        intrinsic[i] = true;
                    }
                    stack |= moving(d.pin[0]) || moving(d.pin[2]);
                    break;
                }
                if (d.model.level != 107 || d.osdi_count != 4 || moving(d.pin[3])) return 0;
                // An off transmission gate can drive a CMG gate. Require
                // opposing full corrections pointing inward within one
                // ordinary update limit. Include the gate derivative in
                // the intrinsic current bounds below.
                if (moving(d.pin[1])) {
                    if (!bracketed) return 0;
                    intrinsic[d.pin[1]] = true;
                }
                // Module::check_mos verifies di, si, ddrop, sdrop.
                for (int k=0; k<2; ++k) {
                    int i = d.osdi_start+k;
                    if (moving(i+2)) return 0;
                    intrinsic[i] = true;
                    int peer = d.osdi_start+1-k;
                    if (moving(i) && moving(peer)) paired[i] = peer;
                    stack |= moving(i);
                }
                break;
            default: return 0;
            }
        }
        if (!stack) return 0;
        // A conducting channel between two off devices can translate
        // with almost no change in Vds. Only for its private di/si pair
        // bound each current in common and differential coordinates:
        // |(Jii + Jij) ui| + |Jij (uj - ui)|. Keep the two effects
        // separate and include roundoff in the common derivative.
        Vec effect(n), common(n);
        auto add = [&](int row, int col, double g, double magnitude) {
            if (row >= n || !intrinsic[row] || !moving(col)) return;
            if (paired[row] >= 0 && (row == col || paired[row] == col)) {
                common[row] += g;
                constexpr double rounding = 8*std::numeric_limits<double>::epsilon();
                effect[row] += magnitude * (std::abs(dx[col]-dx[row]) +
                                             rounding*std::abs(dx[row]));
            } else effect[row] += magnitude * std::abs(dx[col]);
        };
        if (s.csc && s.csc->pattern) {
            const auto& pat = *s.csc->pattern;
            for (int j=0; j<pat.n; ++j)
                for (int t=pat.col[j]; t<pat.col[j+1]; ++t)
                    add(pat.row[t],j,s.csc->df_val[t],s.csc->df_abs[t]);
        } else for (auto e : s.df) add(e.row,e.col,e.value,std::abs(e.value));
        for (int i=0; i<n; ++i) {
            if (paired[i] >= 0 && !(std::abs(s.f[i]) <= amps)) return 0;
            if (!(effect[i] + std::abs(common[i]*dx[i]) <= amps)) return 0;
        }
        return peak;
    }
};

// A weak stack correction can translate a whole wire by nanovolts,
// disturbing drops many orders smaller. For one trial, hold each
// intrinsic bias fixed and solve just for the routing and local series
// drops. Retain the drop Jacobian but omit its rounded V(di,d) offset.
// Never accept this step without a fresh unmodified Newton check.
void refine_wires(const Problem& p, const System& s, const Vec& x, Vec& dx, Stats& stats) {
    if (s.csc || p.mos.empty()) return;
    for (auto d : p.mos)
        if (d->model.level != 107 || d->osdi_count != 4) return;
    Vec step = s.f;
    for (auto& a : step) a = -a;
    // Verified CMG 107 layout is di, si, ddrop, sdrop.
    vector<bool> fixed(p.n);
    for (auto d : p.mos) for (int k=0; k<2; ++k) {
        int i = d->osdi_start+k;
        fixed[i] = true;
        step[i] = step[i+2] = 0;
    }
    Entries jac;
    jac.reserve(s.df.size());
    for (auto e : s.df) if (!fixed[e.row]) jac.push_back(e);
    for (int i=0; i<p.n; ++i) if (fixed[i]) jac.push_back({i,i,1.});
    Linear local;
    try {
        local.solve(jac,step,stats);
        for (int i=0; i<p.n; ++i)
            if (!(std::abs(step[i]) <= update_limit(p,i,x[i]))) return;
        dx.swap(step);
    } catch (LinearFailure&) {
        // Keep the physical correction if this trial cannot be solved.
    }
}
#endif

// A high-gain feedback source may put both Newton endpoints deep
// in saturation. Their midpoint need not be near the narrow interval
// where the source responds. If the worst row brackets a crossing, use
// its estimated root along this step as a trial. Linear equations remain
// balanced along a segment between two balanced states. Always check
// the full system and its undamped Newton correction before acceptance.
double feedback_trial(const Problem& p, const Vec& x, const Vec& dx,
                      const Residual& worst, double step) {
    const double half = step*0.5;
    if (p.given || !worst.physical || worst.scope != Residual::Equation) return half;
    for (auto d : p.physics_devs) {
        if (!d->physics->behavior) continue;
        int sign = (d->pin[0] == worst.row) - (d->pin[1] == worst.row);
        if (d->branch >= 0 ? d->branch != worst.row : !sign) continue;
        const auto& data = *d->physics;
        const auto* law = data.model->build.target<BehaviorLaw>();
        if (!law || law->dynamic_condition || data.resolved_pins.empty()) continue;
        Vec trial(x.size()), scratch, distances;
        auto value = [&](double u) {
            for (int i : data.resolved_pins)
                if (i >= 0) trial[i] = x[i]+u*dx[i];
            return law->sample(data,trial,nullptr,0,scratch,distances);
        };
        // For a current source, approximate the KCL row along the step.
        // Keep the Newton prediction for the other terms. Replace this
        // source's tangent by its sampled value. This predicts only
        // a trial even when other nonlinear currents use the same node.
        double initial = 0, slope = 0;
        if (d->branch < 0) {
            System source;
            source.f.resize(x.size());
            DeviceOutput out(source);
            const auto* wide = p.refined && !p.refined->v.empty() ? p.refined : nullptr;
            stamp_physics_device(*d,p.c.opt.temp_c,x,0,out,nullptr,wide);
            initial = source.f[worst.row];
            for (auto e : source.df)
                if (e.row == worst.row) slope += e.value*dx[e.col];
        }
        auto residual = [&](double u) {
            double output = value(u);
            if (d->branch < 0)
                return (1-u)*worst.physical + (sign*output-initial-u*slope);
            return get(trial,d->pin[0])-get(trial,d->pin[1]) - output;
        };
        double lo = 0, hi = step;
        double start = residual(lo), end = residual(hi);
        if (!std::isfinite(start) || !std::isfinite(end) || !start) return half;
        if (std::signbit(start) == std::signbit(end)) {
            // Positive feedback can drive Newton back across a clamp,
            // with no root on the segment. For one static law in a
            // linear network the other equations stay balanced along
            // the extended line. Hold the law at its sampled value
            // and solve just the remaining affine row for the next u.
            if (step != 1 || p.static_laws.size() != 1 || d != p.static_laws.front() ||
                !p.c.nodeset.empty() ||
                (p.workspace && !p.workspace->previous.empty())) return half;
            // For KCL subtract the source tangent before extending
            // the line. Large u can magnify cancellation in the sum.
            double offset = d->branch < 0 ? worst.physical-initial
                                          : get(x,d->pin[0])-get(x,d->pin[1]);
            double linear = d->branch < 0 ? -worst.physical-slope
                                          : get(dx,d->pin[0])-get(dx,d->pin[1]);
            if (!linear || !std::isfinite(linear)) return half;
            double u = step;
            for (int k=0; k<48; ++k) {
                double target = (d->branch < 0 ? -sign : 1)*value(u);
                double next = (target-offset)/linear;
                if (!std::isfinite(next)) return half;
                if (std::abs(next-u) <= 1e-10*std::abs(u))
                    return next ? next : half;
                u = next;
            }
            return half;
        }
        double best = 0, error = std::abs(start);
        // At most 32 scalar law samples refine a bracket to a
        // fraction 2^-32 of the original step. This only seeds Newton.
        for (int k=0; k<32; ++k) {
            double mid = std::midpoint(lo,hi);
            double value = residual(mid);
            if (!std::isfinite(value)) return half;
            if (std::abs(value) < error) {
                best = mid;
                error = std::abs(value);
                if (error <= worst.limit) break;
            }
            if (std::signbit(value) == std::signbit(start)) lo = mid;
            else hi = mid;
        }
        return best ? best : half;
    }
    return half;
}

bool coupled_trial(const Problem&, Vec&, Stats&);

constexpr int normal_iterations = 100;

void newton(const Problem& p, Vec& x, Stats& stats, double shunt, bool diagnose,
            int max_iterations = normal_iterations) {
    System s;
    std::optional<DCWorkspace> local;
    auto& work = p.workspace && !shunt ? *p.workspace : local.emplace();
    auto& linear = work.linear;
    if (!p.diodes.empty() || !p.physics_devs.empty()) linear.prepare(p.c,!shunt);
    std::unique_ptr<DCBalance> dc;
    if (p.given && !shunt && winding_storage_only(p.c) && weak_winding_return(p.c)) {
        // Holding inductor branch currents replaces only branch rows.
        // All terminal flows still participate in the summed KCL.
        dc = DCBalance::held_windings(p.c);
    } else if (p.given && !shunt && !p.dynamic.empty() && weak_winding_return(p.c)) {
        // At a switch projection, currents through held storage can
        // cancel ampere-scale flows at a weak return. Include the slope
        // currents in the compensated sum before checking KCL.
        dc = DCBalance::node_sums(p.c.nodes);
    } else if (!p.given && !shunt) {
        // A controlled current can nearly cancel a passive conductance.
        // Rounding the individual currents can give a false zero residual.
        dc = DCBalance::make(p.c,p.screen_contacts,p.current_drive || p.controlled_drive);
        if (dc) dc->refine_linear = p.controlled_drive;
    }
    // A tiny net conductance can amplify even an acceptable KCL error.
    // Check the correction on those linear networks too.
    const bool check_updates = p.nonlinear || (dc && dc->refine_linear);
    Vec scale, dx, previous, rest, model_scale;
    Vec before_polish;
    int balanced = 0, stalled = 0, corrections = 0, shrinking = 0;
    bool allow_hold = true, held = false, tried_coupled = false;
#ifdef MIRCH_OSDI
    StackCheck stack;
#endif
    // DC cuts need individual terminal flows and unmerged Jacobian
    // stamps. The compiled scatter can merge or omit these contributions.
    const bool direct = !(dc && dc->has_groups()) && use_compiled_plan(p.c) &&
                        shunt == 0 && !p.given && p.inductors.empty() && p.dynamic.empty();
    auto& plan = work.plan;
    if (direct) {
        if (plan) plan->refresh_drives();
        else plan = std::make_unique<CompiledPlan>(p.c);
    }
    auto* wide = p.refined;
    if (wide) wide->v.clear();
    std::shared_ptr<DCFailure> detail;
    for (int iteration=0;; ++iteration) {
        // The compiled path consumes absolute binary64 node voltages.
        // Once a retry starts, use the scalar stamps for refined drops.
        const bool packed = direct && !(wide && !wide->v.empty());
        if (packed) {
            if (dc) dc->begin();
            plan->evaluate_direct(x, 0, 0, s, &scale, false, dc.get(), linear.needs_stamps());
            if (dc) dc->finish(s);
        } else p.evaluate(x, s, shunt, scale, dc.get(),
                          wide && !wide->v.empty() && !p.contacts.empty() && !p.mos.empty()
                              ? &model_scale : nullptr);
        auto residual = worst(p, x, s, scale);
        // A fixed absolute tolerance must not accept the loss of an
        // entire source. Compare each nonzero voltage drive to its
        // imposed offset, and a driven KCL row to its actual flows.
        // Divide before applying the relative tolerance for tiny inputs.
        if (!shunt) for (auto [row,signal] : p.driven) {
            bool amps = row < p.c.nodes;
            double reference = amps ? std::max(signal,scale[row]) : signal;
            double ratio = std::abs(s.f[row]/reference)/std::sqrt(std::numeric_limits<double>::epsilon());
            if (ratio > residual.scaled) residual = {row,ratio,s.f[row],amps,
                reference*std::sqrt(std::numeric_limits<double>::epsilon()),Residual::Drive};
        }
        // At a biased contact the *load* can be smaller than the
        // absolute floor, even without a prescribed current source.
        // Check both sides, including a possible series ammeter.
        bool original_balanced = residual.scaled <= 1;
        bool contact_error = false;
        if (!shunt && iteration && p.wide_result) for (auto d : p.contacts) {
            int a = d->pin[0], b = d->pin[1];
            constexpr double eps = std::numeric_limits<double>::epsilon();
            // Subtraction may lose half the significand. Decide from
            // the current bias, including contacts far above one volt.
            double bias = std::max(std::abs(x[a]),std::abs(x[b]));
            // A sweep through zero can leave one ulp of the preceding
            // bias on a free node and a stale current at its supply.
            if (!work.previous.empty())
                bias = std::max({bias,std::abs(work.previous[a]),std::abs(work.previous[b])});
            // The contact can dominate the ordinary KCL residual before
            // losing half the voltage digits. Start a wide correction
            // even if a different off-state voltage is still moving.
            if (!original_balanced && eps*bias > 1e-15*d->value)
                contact_error = true;
            if (std::abs(x[a]-x[b]) > std::sqrt(eps)*bias) continue;
            for (int row : {a,b}) if (scale[row]) {
                // An unloaded node can carry only cancellation noise.
                // Bound this extra test by binary64 epsilon times
                // the absolute KCL budget. Keep drive tests intact.
                double limit = std::max(1e-15*eps,scale[row]*std::sqrt(eps));
                // A wide contact drop does not widen a compact model's
                // binary64 bias. Its last voltage bit can move the load
                // by more than the relative wire check. Bound that check
                // by the local Jacobian scale only after wide refinement.
                // Even then require at least five relative digits, plus
                // the original unmodified physical KCL and drive tests.
                if (!model_scale.empty())
                    limit = std::max(limit,std::min(2*eps*model_scale[row],1e-5*scale[row]));
                double ratio = std::abs(s.f[row])/limit;
                contact_error |= ratio > 1;
                if (ratio > residual.scaled)
                    residual = {row,ratio,s.f[row],true,limit,Residual::Equation};
            }
        }
        // One wide correction need not exhaust the roundoff of a
        // large grid. Reuse the factor while a contact needs refinement.
        bool refine_contact = original_balanced && contact_error && wide && !wide->v.empty();
        if (dc) for (int k : dc->roots) {
            double limit = 1e-15 + 1e-10*dc->magnitude[k];
            double ratio = std::abs(dc->external[k])/limit;
            if (!std::isfinite(limit) || !std::isfinite(ratio))
                throw Error("E_NONFINITE", "Nonfinite DC return current.");
            original_balanced &= ratio <= 1;
            if (ratio > residual.scaled)
                residual = {k,ratio,dc->external[k],true,limit,Residual::WeakReturn};
        }
        if (iteration && !check_updates && residual.scaled <= 1) return;
        if (iteration >= (check_updates || refine_contact ? max_iterations : 2))
            failure(p, residual, iteration, shunt, std::move(detail));
        dx = s.f;
        for (auto& z : dx) z = -z;
        ++stats.newton;
        // Require a solvable original Jacobian even at an exact zero-residual
        // initial guess. A shunt-only solution must never escape to the caller.
        try {
            if (dc && !dc->roots.empty()) dc->solve(s,dx,rest,stats,linear,x);
            else linear.solve(p.c,s,0,dx,stats,x,0);
        } catch (LinearFailure& e) {
            // An auxiliary slope can represent several capacitors. Its
            // pivot cannot be identified by the constraint row's name.
            e.dc = std::make_shared<DCFailure>();
            if (e.index >= 0 && e.index < p.n) {
                if (e.code != "E_SINGULAR") e.dc->equation = row_name(p,e.index);
                else if (e.index < p.c.size()) e.dc->pivot = p.c.names[e.index];
            }
            if (!diagnose) throw;
            if (packed) {
                // Materialize triplets once on diagnostic failure path.
                p.evaluate(x, s, shunt, scale);
            }
            throw Error(e.code, diagnostic::unresolved(p.c,p.given,e,s.df,x,p.ic,shunt), e.dc);
        }
        double damping = 1;
        bool small = true;
        for (int i=0; i<p.n; ++i) {
            if (!std::isfinite(dx[i])) throw Error("E_NONFINITE", "Nonfinite Newton update.");
            double limit = update_limit(p,i,x[i]);
            if (std::abs(dx[i]) > limit) small = false;
        }
        // A tiny output or contact correction can balance a much larger
        // change in current from a moving gate. If holding settled nodes
        // lost that balance, keep the coupled step for the rest of this
        // Newton solve. Otherwise the same trial can keep breaking KCL.
        if (held && residual.scaled > 1) allow_hold = false;
        balanced = !small && residual.scaled <= 1 ? balanced + 1 : 0;
#ifdef MIRCH_OSDI
        // Keep direction history while physical equations balance.
        // An intermittent relative wire check still blocks acceptance.
        stack.consecutive = !small && original_balanced ? stack.consecutive + 1 : 0;
        double update = !p.given && stack.consecutive >= 3
                      ? stack.check(p,x,dx,s,stack.consecutive) : 0;
        if (update && residual.scaled <= 1) {
            if (!shunt) stats.dc_stack_update = std::max(stats.dc_stack_update,update);
            return;
        }
#endif
        // A relative test on absolute node values can discard tens of
        // nanovolts after the first step into deep reverse bias. Require
        // the junction correction to meet the voltage equation limit.
        if (small) for (auto d : p.diodes) {
            int a = d->pin[0], b = d->pin[1];
            double tolerance = voltage_limit(std::abs(get(x,a)) + std::abs(get(x,b)));
            if (std::abs(get(dx,a)-get(dx,b)) > tolerance) {
                small = false;
                break;
            }
        }
        // A small absolute correction can reverse a behavioral output,
        // activating a different feedback branch on the next step.
        // Check each static law against its own terminal scale, even
        // if another law has a much larger output.
        const Device* unresolved = nullptr;
        if (small && iteration && !shunt) for (auto d : p.static_laws) {
            if (!moving_output(*d,x,dx)) continue;
            unresolved = d;
            small = false;
            break;
        }
        // Give ordinary Newton steps a chance to settle first. After
        // the trial, check all equations and the undamped update again.
        if (unresolved && original_balanced && ++shrinking == 4 &&
            iteration+1 < max_iterations && zero_output_trial(p,*unresolved,x,dx)) {
            previous.clear();
            continue;
        }
        // An algebraic feedback control can still move by hundreds of
        // femtovolts at a valid DC solution. Both transient stages then
        // see the same correction, independent of h. Apply one more
        // Newton correction before sampling the initial state. Keep it
        // only after the original residual and update checks pass again.
        if (!before_polish.empty()) {
            if (!small || residual.scaled > 1) x.swap(before_polish);
            return;
        }
        // The Jacobian scale of a feedback equation may contain two
        // large controls whose difference is tiny. If their common
        // mode hides a voltage residual on the actual output, preserve
        // this correction in the wide state and check the law again.
        // One correction can recover the differential input and a
        // second can correct the slope at that updated input.
        bool polish = small && residual.scaled <= 1 && iteration && !shunt && !p.given &&
            p.wide_result && wide && corrections < 2 && iteration+2 < max_iterations &&
            std::any_of(p.physics_devs.begin(),p.physics_devs.end(),[&](auto d) {
                if (d->branch < 0 || !d->physics->behavior) return false;
                double scale = std::abs(get(x,d->pin[0])) + std::abs(get(x,d->pin[1]));
                return std::abs(s.f[d->branch]) > voltage_limit(scale);
            });
        if (polish) ++corrections;
        if (small && residual.scaled <= 1 && iteration && !polish) {
            if ((p.given && !p.event) || shunt || !p.nonlinear ||
                iteration+1 == max_iterations || (wide && !wide->v.empty()) || !rest.empty())
                return;
            // An absolute tolerance can hide the whole output of a
            // nonlinear law after the controls have just settled. Try
            // this correction too, even at a standalone operating point.
            bool law_moves = std::any_of(p.physics_devs.begin(),p.physics_devs.end(),[&](auto d) {
                // The first tangent of a reverse-biased junction can be
                // several times its actual leakage, yet still pass the
                // absolute KCL budget. Recheck the corrected terminal
                // current once, including every dependent source.
                if (!p.given && junction_diode(*d))
                    return std::abs(dx[d->branch]) > 1e-10*std::abs(x[d->branch]);
                return d->physics->behavior && moving_output(*d,x,dx);
            });
            bool control_moves = p.c.opt.analysis == Analysis::Tran &&
                std::any_of(p.c.devices.begin(),p.c.devices.end(),[&](const Device& d) {
                    if (d.control >= 0) return dx[d.control] != 0;
                    return (d.kind == Kind::G || d.kind == Kind::E) &&
                           get(dx,d.pin[2]) != get(dx,d.pin[3]);
                });
            if (!law_moves && !control_moves && !p.event) return;
            before_polish = x;
        }
        // Rounded off currents in weak MOS stacks can keep the gate and
        // its load moving together by nanovolts. If KCL has held for
        // several iterations, finishing this solve can be cheaper than
        // restarting the bias search. Extend only an ordinary unshunted
        // solve, once. Still require the full undamped update checks.
        if (iteration+1 == normal_iterations && max_iterations == normal_iterations &&
            balanced >= 8 && !shunt && !p.given && !p.event && !p.mos.empty()) {
            double peak = 0;
            for (int i=0; i<p.c.nodes; ++i) peak = std::max(peak,std::abs(dx[i]));
            if (peak < 1e-6) max_iterations = 4*normal_iterations;
        }
        // The iteration cap still checks the endpoint residual, but it
        // does not solve for another correction. Keep the last pair intact.
        if (iteration+1 == max_iterations) {
            detail = std::make_shared<DCFailure>();
            detail->failed_test = small ? "residual" : residual.scaled > 1 ? "both" : "update";
            detail->residual = residual_check(p,residual);
            if (unresolved) moving_output(*unresolved,x,dx,&detail->update);
            else detail->update = update_check(p,x,dx);
        }
        // Near a root, rounding the biases of many weakly coupled devices
        // can push a different node outside its update limit on every step.
        // After two balanced steps, hold settled voltages for this trial
        // only. Recompute every residual and the full Newton correction
        // before accepting. Leave compensated return solves intact.
        // A moving behavioral output can be below every absolute
        // update limit. Holding it would erase the entire correction.
        held = allow_hold && !unresolved && balanced > 2 && rest.empty();
        if (held) {
#ifdef MIRCH_OSDI
            // Probe closer biases after repeated balanced reversals.
            // StackCheck always sees the original undamped correction.
            if (stack.trials >= 10 && stack.trials < 50 && !p.given && !p.mos.empty()) {
                for (int i=0; i<p.c.nodes; ++i) {
                    double limit = update_limit(p,i,x[i]);
                    if (std::abs(dx[i]) > limit)
                        damping = std::min(damping,0.5*limit/std::abs(dx[i]));
                }
            }
#endif
            for (int i=0; i<p.c.nodes; ++i)
                if (std::abs(dx[i]) <= update_limit(p,i,x[i])) dx[i] = 0;
        }
#ifdef MIRCH_OSDI
        if (refine_contact && (small || update) && rest.empty())
            refine_wires(p,s,x,dx,stats);
#endif
        // Avoid evaluating exp() at a full Newton jump from reverse bias.
        for (auto d : p.bipolars) damping = std::min(damping,bipolar_damping(*d,x,dx));
        for (auto d : p.diodes) {
            int a = d->pin[0], b = d->pin[1];
            double v = get(x,a)-get(x,b), dv = get(dx,a)-get(dx,b);
            double allowed = diode_step(*d,v);
            if (dv > allowed) damping = std::min(damping, allowed/dv);
        }
        for (auto d : p.physics_devs) {
            if (!d->physics || !d->physics->model || !d->physics->model->damping) continue;
            std::vector<DampingHint> hints;
            d->physics->model->damping(d->physics->params, hints);
            std::vector<int> pins = d->physics->resolved_pins;
            if (pins.empty()) resolve_physics_pins(*d, pins);
            for (const auto& h : hints) {
                int pp = (h.pin_p >= 0 && h.pin_p < int(pins.size())) ? pins[h.pin_p] : -1;
                int pn = (h.pin_n >= 0 && h.pin_n < int(pins.size())) ? pins[h.pin_n] : -1;
                if (h.kind == DampingHint::Kind::Junction) {
                    double v = get(x, pp) - get(x, pn), dv = get(dx, pp) - get(dx, pn);
                    double allowed = std::max(h.scale, h.knee - v);
                    if (dv > allowed) damping = std::min(damping, allowed / dv);
                } else {
                    double dv = std::abs(get(dx, pp) - get(dx, pn));
                    if (dv > h.scale) damping = std::min(damping, h.scale / dv);
                }
            }
        }
        // Bound the span of MOS voltage changes. Only terminal differences
        // affect the model. Neither a linear divider nor a rigid common-mode
        // shift should have to travel two volts at a time.
        for (auto d : p.mos) {
            double lo = get(dx,d->pin[0]), hi = lo;
            auto include = [&](double change) {
                lo = std::min(lo,change);
                hi = std::max(hi,change);
            };
            include(get(dx,d->pin[1]));
            include(get(dx,d->pin[2]));
            if (d->model.level != 1 || d->model.gamma) include(get(dx,d->pin[3]));
#ifdef MIRCH_BSIM4
            for (int k = 0; k < d->bsim_count; ++k) include(dx[d->bsim_start+k]);
#endif
#ifdef MIRCH_OSDI
            for (int k = 0; k < d->osdi_count; ++k) include(dx[d->osdi_start+k]);
#endif
            double limit = d->model.uses_osdi() ? 0.25 : 2;
            if (hi-lo > limit && !affine_channel(*d,x,dx))
                damping = std::min(damping, limit/(hi-lo));
        }
        // A clipped Newton step can bounce indefinitely between two
        // saturation regions. If successive voltage moves cancel almost
        // completely, try their midpoint or a bracketed feedback step.
        // Do not mix branch currents and volts in the distance test.
        if (p.nonlinear && !small && iteration >= 3) {
            if (!previous.empty()) {
                double step = 0, progress = 0;
                for (int i=0; i<p.c.nodes; ++i) {
                    step = std::max(step, std::abs(previous[i]));
                    progress = std::max(progress, std::abs(previous[i] + damping*dx[i]));
                }
                if (step > 0 && progress < 0.125*step) {
                    if (!tried_coupled && p.static_laws.size() > 1 && !shunt &&
                        p.c.nodeset.empty() && work.previous.empty() && rest.empty() &&
                        (!wide || wide->v.empty()) && iteration+1 < max_iterations) {
                        tried_coupled = true;
                        if (coupled_trial(p,x,stats)) {
                            previous.clear();
                            balanced = 0;
                            continue;
                        }
                    }
                    damping = feedback_trial(p,x,dx,residual,damping);
                }
            }
            previous.resize(p.c.nodes);
            for (int i=0; i<p.c.nodes; ++i) previous[i] = damping*dx[i];
        } else previous.clear();
        // Below one ulp of common mode, rounding the node sum can erase
        // an entire branch current. Preserve the correction until after
        // subtraction, using the same device stamps and physical checks.
        if (wide && wide->v.empty() && (shunt || p.wide_result) &&
            (polish || !rest.empty() || contact_error || (iteration && (!p.nonlinear || small) && residual.scaled > 1)))
            wide->v.assign(x.begin(),x.begin()+p.c.nodes);
        // A wide contact correction can keep straddling a rounded
        // compact-model current even after every update is small. Try
        // the midpoint after four such stalls. Recompute the original
        // residual and the full undamped correction before accepting.
        if (p.midpoint && wide && !wide->v.empty() && small && residual.scaled > 1) {
            if (++stalled > 4) damping *= .5;
        } else stalled = 0;
        int i = 0;
        if (wide && !wide->v.empty()) {
            for (; i<p.c.nodes; ++i) {
                wide->v[i] += damping*dx[i];
                if (!rest.empty()) wide->v[i] += damping*rest[i];
                x[i] = double(wide->v[i]);
                if (!std::isfinite(x[i])) throw Error("E_NONFINITE", "Nonfinite DC voltage.");
            }
        }
        for (; i<p.n; ++i) x[i] += damping*dx[i];
    }
}

// Prove an unloaded CMOS bias point in one graph traversal. For a level-1
// channel without body effect, equal terminals and positive overdrive give
// gm=0 and gds>0. Off channels have zero derivatives. If every unknown is
// reached through such conductances from a prescribed voltage, the reduced
// Jacobian is a grounded resistive Laplacian and hence nonsingular.
// A measured OP leaves free coordinates undetermined. A transient can
// instead close their initial charge equations after proving strict cutoff.
bool rails(const Circuit& c, Vec& x, vector<int>* floating, Stats* startup = nullptr) {
    struct Link { const Device* d; int next; };
    vector<Link> links;
    vector<int> head(c.nodes+1, -1), queue;
    vector<bool> known(c.nodes+1);
    auto set = [&](int pin, double value) {
        if (known[pin+1]) return get(x,pin) == value;
        known[pin+1] = true;
        if (pin >= 0) x[pin] = value;
        queue.push_back(pin);
        return true;
    };
    set(-1, 0);
    for (auto& d : c.devices) {
        int p = d.pin[0], n = d.pin[1];
        if (d.kind == Kind::V) {
            if (p >= 0 && n >= 0) return false;
            double v = d.source.at(0, d.value);
            if (!set(std::max(p,n), p >= 0 ? v : -v)) return false;
            continue;
        }
        if (d.kind == Kind::C) continue;
        bool mos = d.kind == Kind::NMOS || d.kind == Kind::PMOS;
        if (!mos && d.kind != Kind::R) return false;
        if (mos && (d.model.level != 1 || d.model.gamma != 0)) return false;
        for (int i=0; i<(mos ? 3 : 2); ++i) {
            int& slot = head[d.pin[i]+1];
            links.push_back({&d,slot});
            slot = int(links.size())-1;
        }
    }
    for (size_t k=0; k<queue.size(); ++k) {
        for (int j=head[queue[k]+1]; j>=0; j=links[j].next) {
            auto& d = *links[j].d;
            int p = d.pin[0], n = d.pin[1];
            if (d.kind == Kind::R) {
                if (p != queue[k]) std::swap(p,n);
                if (!(d.value > 0) || !std::isfinite(1/d.value) || !set(n,get(x,p))) return false;
                continue;
            }
            int gate = n;
            n = d.pin[2];
            if (!known[gate+1]) continue;
            double sign = d.kind == Kind::NMOS ? 1 : -1;
            auto propagate = [&](int a, int b) {
                if (!known[a+1]) return true;
                double over = sign*(get(x,gate) - get(x,a) - d.model.vto);
                if (over <= 0) return true;
                double g = d.model.kp*(d.w/d.l)*over;
                return g > 0 && std::isfinite(g) && set(b,get(x,a));
            };
            if (!propagate(p,n) || !propagate(n,p)) return false;
        }
    }
    vector<int> free;
    if (int(queue.size()) != c.nodes+1) {
        if (!floating && !startup) return false;
        // Two off nMOS channels in series can leave a whole interval of
        // valid stack voltages. Test a witness at the highest known rail
        // (lowest for pMOS). Require strict cutoff at every incident
        // channel, no other DC loads and no gate controlled by this node.
        // Then each free coordinate can move independently in a neighborhood
        // without affecting any DC equation, drain current or resolved node.
        auto [lo,hi] = std::minmax_element(x.begin(),x.begin()+c.nodes);
        double low = std::min(0.,*lo), high = std::max(0.,*hi);
        for (int i=0; i<c.nodes; ++i) {
            if (known[i+1]) continue;
            int channels = 0;
            Kind polarity{};
            for (int j=head[i+1]; j>=0; j=links[j].next) {
                const auto& d = *links[j].d;
                if (d.kind == Kind::R || d.pin[1] == i || d.pin[0] == d.pin[2]) return false;
                if (channels && polarity != d.kind) return false;
                polarity = d.kind;
                ++channels;
            }
            if (channels < 2) return false;
            free.push_back(i);
            x[i] = polarity == Kind::NMOS ? high : low;
        }
        for (int i : free)
            for (int j=head[i+1]; j>=0; j=links[j].next)
                if (!(level1_bias(*links[j].d,x).over < 0)) return false;
        check_ground(c,false);
    }
    System s;
    stamp(c, x, 0, s);
    if (!std::all_of(s.f.begin(), s.f.end(), [](double v){ return v == 0; })) return false;
    if (startup && !free.empty()) neutral_stack_start(c,x,free,s,*startup);
    if (floating) *floating = std::move(free);
    return true;
}

bool retryable(const Error& e) {
    // Even a finite high-gain chain can overflow a Newton correction
    // far from bias. An invalid device must still fail at the final bias.
    return e.code == "E_SINGULAR" || e.code == "E_CONVERGENCE" ||
           e.code == "E_DEVICE" || e.code == "E_BACKWARD" || e.code == "E_NONFINITE";
}

void hold_drive(Device& d) {
    d.kind = d.branch < 0 ? Kind::I : Kind::V;
    d.physics.reset();
    d.pin[2] = d.pin[3] = -1;
    d.value = 0.;
}

// With several feedback laws a root need not lie anywhere on the
// Newton line. Freeze their values, solve the remaining affine network
// and resample all drives together. Only the right hand side changes.
// A singular frozen network or a divergent iteration loses this guess,
// never the original Newton step.
bool coupled_trial(const Problem& p, Vec& x, Stats& stats) {
    Circuit held = p.c;
    for (auto d : p.static_laws) {
        const auto* law = d->physics->model->build.target<BehaviorLaw>();
        if (!law || law->dynamic_condition || d->physics->resolved_pins.empty()) return false;
        hold_drive(held.devices[d-p.c.devices.data()]);
    }
    Linear factor;
    System affine;
    Vec trial = x, rhs, scratch, distances, previous(p.static_laws.size());
    try {
        stamp(held,Vec(p.n),0,affine);
        for (auto& f : affine.f) f = -f;
        for (int k=0; k<48; ++k) {
            rhs = affine.f;
            bool settled = k != 0;
            size_t i = 0;
            for (auto d : p.static_laws) {
                const auto& data = *d->physics;
                auto law = data.model->build.target<BehaviorLaw>();
                double value = law->sample(data,trial,nullptr,0,scratch,distances);
                if (!std::isfinite(value)) return false;
                // Stop early once the drive is close enough to try
                // Newton. This is never a convergence test for DC.
                settled &= std::abs(value-previous[i]) <= 1e-3*std::abs(value);
                previous[i++] = value;
                if (d->branch >= 0) rhs[d->branch] += value;
                else if (d->pin[0] != d->pin[1]) {
                    if (d->pin[0] >= 0) rhs[d->pin[0]] -= value;
                    if (d->pin[1] >= 0) rhs[d->pin[1]] += value;
                }
            }
            if (!k) factor.solve(affine.df,rhs,stats);
            else factor.resolve(rhs,stats);
            trial.swap(rhs);
            if (settled) {
                x.swap(trial);
                return true;
            }
        }
    } catch (const Error& e) {
        if (!retryable(e)) throw;
    }
    return false;
}

// Preserve one physical failure if a later temporary shunt fails. A
// successful return still requires a solve on the original equations.
using History = std::shared_ptr<const DCFailure>;
void attempt(const Problem& p, Vec& x, Stats& stats, History& last_unshunted,
             const char* stage, double shunt, bool diagnose = true, int max_iterations = normal_iterations) {
    auto before = stats.newton;
    if (shunt) ++stats.dc_shunts;
    try {
        newton(p,x,stats,shunt,diagnose,max_iterations);
    } catch (Error& e) {
        if (!e.dc) e.dc = std::make_shared<DCFailure>();
        e.dc->code = e.code;
        e.dc->stage = stage;
        e.dc->given = p.given;
        e.dc->shunt = shunt;
        e.dc->iterations = stats.newton - before;
        if (shunt) e.dc->last_unshunted = last_unshunted;
        else {
            e.dc->message = e.what();
            last_unshunted = e.dc;
        }
        throw;
    }
}

bool relax_bias(const Problem&, const Vec&, Vec&, Stats&, History&, int trials = 128);

// A resistor divider can have a perfectly valid log or reciprocal
// output even though neither its value nor slope exists at the zero
// guess. Solve for the controls with the behavioral drives held. Walk
// a few feed-forward levels when one law drives the next. These are
// guesses only. Require an unmodified Newton solve before returning.
bool behavior_seed(const Problem& p, Vec& x, Stats& stats) {
    if (p.given) return false;
    vector<size_t> drivers;
    for (size_t i=0; i<p.c.devices.size(); ++i) {
        const auto& d = p.c.devices[i];
        if (d.physics && d.physics->behavior) drivers.push_back(i);
    }
    if (drivers.empty()) return false;
    Circuit held = p.c;
    for (auto i : drivers) hold_drive(held.devices[i]);
    Vec guess = p.seed, scratch, distances;
    for (size_t level=0; level<drivers.size() && level<8; ++level) {
        bool changed = false;
        for (auto i : drivers) {
            const auto& data = *p.c.devices[i].physics;
            const auto& law = *data.model->build.target<BehaviorLaw>();
            double value = law.sample(data,guess,nullptr,0,scratch,distances);
            if (!std::isfinite(value)) continue;
            auto& d = held.devices[i];
            changed |= value != d.value;
            d.value = value;
        }
        if (!changed && level) break;
        try {
            newton(Problem(held,false),guess,stats,0,false);
        } catch (const Error& e) {
            // Replacing a controlled voltage with a constant may
            // introduce an inconsistent loop in the guess alone.
            if (e.code != "E_CONFLICT" && !retryable(e)) throw;
            return false;
        }
        Vec trial = guess;
        try {
            newton(p,trial,stats,0,false);
            x.swap(trial);
            return true;
        } catch (const Error& e) {
            if (!retryable(e)) throw;
            if (e.code != "E_DEVICE") return false;
        }
    }
    return false;
}

constexpr double initial_shunt = 1e-3;

void continuation(const Problem& p, Vec& x, Stats& stats, History& last_unshunted) {
    if (last_unshunted && last_unshunted->code == "E_DEVICE" && behavior_seed(p,x,stats)) return;
    if (p.contact_seed(x)) {
        try {
            attempt(p,x,stats,last_unshunted,"contact",0);
            return;
        } catch (const Error& e) {
            if (!retryable(e)) throw;
        }
    }
    x = p.seed;
    double from = initial_shunt;
    attempt(p,x,stats,last_unshunted,"shunt",from);
    // Retain the usual targets, including the unshunted solve. A large
    // drop can switch many devices in a chain at once. Split a failed
    // interval into four equal log steps and restart at the last bias.
    vector<double> pending = {0, 1e-9, 1e-7, 1e-5};
    int splits = 0;
    while (!pending.empty()) {
        double to = pending.back();
        Vec trial = x;
        try {
            attempt(p,trial,stats,last_unshunted,to ? "shunt" : "unshunted",to);
        } catch (const Error& e) {
            if (!retryable(e) || ++splits > 8) throw;
            // A static shunt can pin regenerative feedback to a branch
            // ending at a fold. Try two releases from a moving anchor
            // before repeatedly subdividing that same interval.
            if (splits == 1 && !p.given && !p.mos.empty() &&
                relax_bias(p,p.seed,x,stats,last_unshunted,8)) return;
            if (to == 0) {
                pending.push_back(from/2);
            } else {
                double mid = std::sqrt(from*to);
                pending.insert(pending.end(), {std::sqrt(mid*to), mid, std::sqrt(from*mid)});
            }
            continue;
        }
        x.swap(trial);
        from = to;
        pending.pop_back();
    }
}

// A large input step can send an amplifier to the wrong rail before
// feedback establishes bias. First ramp only isolated grounded inputs.
// After the damped supply ramp stalls, include shared grounded rails
// here too. Unlike that ramp, each accepted step solves the unshunted
// equations at that fraction. Keep floating offsets and current drives.
bool source_seed(const Problem& p, Vec& x, Stats& stats, bool shared = false) {
    if (p.given) return false;
    vector<int> degree(p.c.nodes);
    for (const auto& d : p.c.devices) {
        // A voltmeter across a grounded ideal source cannot change
        // its imposed voltage. Ordinary capacitors are open at DC.
        if (d.kind == Kind::C || (d.kind == Kind::R && std::min(d.pin[0],d.pin[1]) < 0))
            continue;
        for (int i : d.pin) if (i>=0 && i<p.c.nodes) ++degree[i];
    }
    vector<std::pair<size_t,double>> drives;
    bool changed = false;
    for (size_t i=0; i<p.c.devices.size(); ++i) {
        const auto& d = p.c.devices[i];
        if (d.kind != Kind::V || std::min(d.pin[0],d.pin[1]) >= 0) continue;
        int node = std::max(d.pin[0],d.pin[1]);
        if (node<0 || (!shared && degree[node] != 2)) continue;
        double v = d.source.at(0,d.value);
        if (v) {
            drives.emplace_back(i,v);
            changed |= degree[node] != 2;
        }
    }
    if (drives.empty() || (shared && !changed)) return false;
    Circuit ramp = p.c;
    for (auto [i, value] : drives) {
        ramp.devices[i].source = {};
        ramp.devices[i].value = 0;
    }
    Vec previous;
    try {
        Problem start(ramp,false);
        previous = start.seed;
        try {
            newton(start,previous,stats,0,false);
        } catch (const Error& e) {
            if (!retryable(e)) throw;
            History last;
            continuation(start,previous,stats,last);
        }
    } catch (const Error& e) {
        if (!retryable(e)) throw;
        return false;
    }
    double fraction = 0., step = .0625;
    for (int i=0; i<32; ++i) {
        if (shared) ++stats.dc_supply_steps;
        double next = std::min(1., fraction+step);
        Vec trial = previous;
        try {
            if (next == 1.) {
                newton(p,trial,stats,0,true);
                x.swap(trial);
                return true;
            }
            for (auto [index, value] : drives) ramp.devices[index].value = next*value;
            newton(Problem(ramp,false),trial,stats,0,false);
        } catch (const Error& e) {
            if (!retryable(e)) throw;
            step *= .5;
            continue;
        }
        fraction = next;
        step *= 2.;
        previous.swap(trial);
    }
    return false;
}

// At full drive a diode feedback loop can have a nearly open
// small-signal return at the zero guess. Start the external nodes
// at a common forward junction bias. This seed leaves private
// compact coordinates and branch currents untouched. Adapt C/dt
// independently of the rail fraction, trying release after each
// successful pseudo-time step. Never publish a damped solution.
bool junction_seed(const Problem& p, Vec& x, Stats& stats) {
    double knee = infinity;
    for (auto d : p.diodes) knee = std::min(knee,diode_step(*d,0));
    Vec previous = p.seed;
    for (const auto& d : p.c.devices)
        for (int j : d.pin) if (j >= 0 && j < p.c.nodes) previous[j] = knee;
    History history;
    Problem moving = p;
    moving.anchor = &previous;
    double g = 1e-4;
    for (int k=0; k<24; ++k) {
        Vec trial = previous;
        ++stats.dc_supply_steps;
        ++stats.dc_relaxations;
        try {
            attempt(moving,trial,stats,history,"supply-damp",g,false);
        } catch (const Error& e) {
            if (!retryable(e)) throw;
            g *= 4;
            if (g > 1e-1) break;
            continue;
        }
        previous.swap(trial);
        trial = previous;
        try {
            ++stats.dc_supply_steps;
            attempt(p,trial,stats,history,"supply-release",0,false);
            x.swap(trial);
            return true;
        } catch (const Error& e) {
            if (!retryable(e)) throw;
        }
        g *= .5;
    }
    return false;
}

// Zero excitation can leave an entire MOS circuit in cutoff. Start it
// with a temporary conductance, then ramp every independent voltage and
// current source together. Retain the voltage change penalty g*(x-x_old)
// only on intermediate steps. This is pseudo-transient continuation, not
// a time-domain estimate. Accept only the original, undamped problem.
bool supply_seed(const Problem& p, Vec& x, Stats& stats) {
    if (p.given) return false;
    Circuit ramp = p.c;
    vector<std::pair<size_t,double>> drives;
    for (size_t i=0; i<ramp.devices.size(); ++i) {
        auto& d = ramp.devices[i];
        if (d.kind != Kind::V && d.kind != Kind::I) continue;
        double level = d.source.at(0,d.value);
        if (level) drives.emplace_back(i,level);
        d.source = {};
        d.value = 0;
    }
    if (drives.empty()) return false;
    Vec previous(p.n);
    History history;
    double fraction = 0, step = .125;
    for (int k=0; k<32; ++k) {
        double next = std::min(1.,fraction+step);
        Vec trial = previous;
        try {
            ++stats.dc_supply_steps;
            if (next==1) {
                attempt(p,trial,stats,history,"supply-release",0,false);
                x.swap(trial);
                return true;
            }
            for (auto [index,level] : drives) ramp.devices[index].value = next*level;
            Problem moving(ramp,false);
            moving.anchor = &previous;
            ++stats.dc_relaxations;
            double decay = (1-next)*(1-next);
            attempt(moving,trial,stats,history,"supply-ramp",1e-3*decay*decay,false);
        } catch (const Error& e) {
            if (!retryable(e)) throw;
            step *= .5;
            if (step < 1e-6) break;
            continue;
        }
        previous.swap(trial);
        fraction = next;
        step *= 1.5;
    }
    if (source_seed(p,x,stats,true)) return true;

    if (p.diodes.empty()) return false;
    if (junction_seed(p,x,stats)) return true;
    if (p.mos.empty()) return false;
    Problem retry = p;
    retry.midpoint = true;
    return junction_seed(retry,x,stats);
}

// Guide only the preliminary Newton solve. A 1 S pull toward each
// requested voltage also works when an ideal source fixes that voltage
// elsewhere. No extra branch unknown survives, even for compact models
// whose private voltages must settle along with the named nodes.
void nodeset_seed(const Problem& p, Vec& x, Stats& stats) {
    const auto& c = p.c;
    Circuit guided = c;
    guided.devices.reserve(c.devices.size()+2*c.nodeset.size());
    for (const auto& hint : c.nodeset) {
        if (hint.node < 0 || hint.node >= c.nodes || !std::isfinite(hint.volts))
            throw Error("E_IC", hint.origin + " Invalid nodeset node or voltage.");
        for (Kind kind : {Kind::R, Kind::I}) {
            auto& d = guided.devices.emplace_back();
            d.kind = kind;
            d.name = "nodeset(" + c.names[hint.node] + ")";
            d.origin = hint.origin;
            d.pin[0] = hint.node;
            d.value = kind == Kind::R ? 1. : -hint.volts;
        }
    }
    try {
        newton(Problem(guided,false),x,stats,0,false);
    } catch (const Error& e) {
        // A hint cannot make the physical problem invalid. If the
        // guided solve stalls, try its requested voltages directly.
        if (!retryable(e)) throw;
        x = p.seed;
        for (const auto& hint : c.nodeset) x[hint.node] = hint.volts;
    }
}

// Bound cycling on trial steps. The primary unshunted attempt retains
// its ordinary 100-iteration budget and all acceptance tests still apply.
constexpr int trial_iterations = 20;

// Near a fold, Newton can cycle between points on a branch that no
// longer exists. Try implicit relaxation toward a new bias with diagonal
// damping G*(x - anchor). Move the anchor only after a successful solve.
// This is a numerical homotopy, never a model of the switching dynamics.
bool relax_bias(const Problem& p, const Vec& previous, Vec& x, Stats& stats, History& history,
                int trials) {
    Problem guided = p;
    Vec anchor = previous;
    guided.anchor = &anchor;
    double g = 1e-3, last = infinity;
    int accepted = 0;
    for (int i=0; i<trials; ++i) {
        Vec trial = anchor;
        try {
            attempt(guided,trial,stats,history,"anchor",g,false,trial_iterations);
        } catch (const Error& e) {
            if (!retryable(e)) throw;
            g *= 4;
            continue;
        }
        // At a converged trial, the missing physical balance is exactly
        // the temporary current. For one growing mode of rate a, backward
        // Euler amplifies it by g/(g-a). Target at most twofold growth
        // next time. Always reducing g can drive g-a through zero.
        double residual = 0;
        for (int j=0; j<p.c.nodes; ++j)
            residual = std::max(residual,g*std::abs(trial[j]-anchor[j]));
        anchor.swap(trial);
        g *= residual > last ? std::max(0.5,2*(1-last/residual)) : 0.5;
        last = residual;
        if (++accepted % 4) continue;
        trial = anchor;
        try {
            attempt(p,trial,stats,history,"released",0,false,trial_iterations);
            x.swap(trial);
            return true;
        } catch (const Error& e) {
            if (!retryable(e)) throw;
        }
    }
    return false;
}

// A coarse input step can lose Newton's basin even before a fold.
// Bisect from the same history, along the axis that actually moved.
// The intermediate drives never change the requested grid or its plan.
bool retry_sweep(const Problem& p, const Vec& previous, Vec& x, Stats& stats, History& history) {
    const auto& grid = p.c.sweep;
    auto& work = *p.workspace;
    int column = work.point % grid.inner.count;
    const auto& axis = column ? grid.inner : grid.outer;
    int index = column ? column : work.point / grid.inner.count;
    double from = axis.at(index-1), to = axis.at(index);
    Vec bias = previous;
    Circuit ramp = p.c;
    for (int i=0; i<2; ++i) {
        double mid = std::midpoint(from,to);
        if (mid == from || mid == to) break;
        ramp.devices[axis.device].value = mid;
        Vec trial = bias;
        ++work.substeps;
        try {
            attempt(Problem(ramp,false),trial,stats,history,"midpoint",0,false,trial_iterations);
        } catch (const Error& e) {
            if (!retryable(e)) throw;
            to = mid;
            continue;
        }
        bias.swap(trial);
        from = mid;
        to = axis.at(index);
        trial = bias;
        try {
            attempt(p,trial,stats,history,"previous",0,false);
            x.swap(trial);
            return true;
        } catch (const Error& e) {
            if (!retryable(e)) throw;
        }
    }
    return relax_bias(p,bias,x,stats,history);
}

// Give a determined switch-level guess a bounded trial on the original
// equations. A bad guess must leave the direct and homotopy paths intact.
bool channel_bias(const Problem& p, Vec& x, Stats& stats) {
    if (p.given || p.mos.empty() || p.mos.front()->model.level == 1 ||
        !channel_seed(p.c,x)) return false;
    try {
        newton(p,x,stats,0,false,2*trial_iterations);
        return true;
    } catch (const Error& e) {
        if (!retryable(e)) throw;
        x = p.seed;
        return false;
    }
}

// At a loaded gate Newton can converge just inside conduction at the
// boundary of a whole interval of zero-current stack solutions. Probe
// for an interior witness without changing any exterior coordinate.
void check_cutoff_boundary(const Problem& p, Vec& x, Stats& stats) {
    if (p.mos.size()<2 || !p.c.nodeset.empty() || (p.refined && !p.refined->v.empty())) return;
    Vec trial;
    for (auto d : p.mos) {
        if (d->model.level!=1 || d->model.gamma) continue;
        auto b=level1_bias(*d,x);
        const int i=d->pin[b.vds<0 ? 0 : 2];
        if (i<0 || b.over<0) continue;
        const double step=std::sqrt(std::numeric_limits<double>::epsilon())*
                          std::max(std::abs(x[i]),std::abs(b.threshold));
        if (b.over>=step) continue;
        if (trial.empty()) trial=x;
        trial[i]=x[i]+(d->kind==Kind::NMOS ? step : -step);
    }
    if (trial.empty()) return;
    auto free=stack_candidates(p.c,trial);
    std::erase_if(free,[&](int i){ return trial[i]==x[i]; });
    if (free.empty()) return;
    Vec candidate=x;
    for (int i : free) candidate[i]=trial[i];
    if (outside_cutoff(p.c,candidate,free)) return;
    // Require isolated pairs without storage. Do not replace a successful
    // bias with a different charge assumption or another DC root.
    try {
        AlgebraicStacks pairs(p.c,free);
    } catch (const Error& e) {
        if (e.code=="E_SINGULAR") return;
        throw;
    }
    System s;
    Vec currents;
    stamp(p.c,candidate,0,s,&currents);
    for (auto [i,j,q] : s.dq)
        if (i<p.c.nodes && candidate[i]!=x[i] && q) return;
    if (worst(p,candidate,s,currents).scaled>1) return;
    neutral_stack_start(p.c,candidate,free,s,stats);
    x.swap(candidate);
}

// For a loaded gate the ordinary DC solve may determine every coordinate
// except the off stack. Remove only those singular directions by fixing
// their trial voltages. The auxiliary OP is never the transient start.
bool loaded_stack(const Problem& p, Vec& x, Stats& stats) {
    const auto& c=p.c;
    if (!c.nodeset.empty()) return false;
    auto free=stack_candidates(c,x);
    if (free.empty()) return false;
    Circuit proof=c;
    for (int i : free) {
        auto& hold=proof.devices.emplace_back();
        hold.kind=Kind::V;
        hold.name="cutoff("+c.names[i]+")";
        hold.pin[0]=i;
        hold.value=x[i];
        hold.branch=proof.size();
        proof.names.push_back("i("+hold.name+")");
    }
    Vec trial;
    try {
        trial=op(proof,stats);
    } catch (const Error& e) {
        if (!retryable(e)) throw;
        return false;
    }
    trial.resize(c.size());
    if (outside_cutoff(c,trial,free)) return false;
    // No clamp can be carrying the DC load. Require the actual branch
    // equations and KCL including all supply currents to pass on removal.
    System s;
    Vec currents;
    stamp(c,trial,0,s,&currents);
    if (worst(p,trial,s,currents).scaled>1) return false;
    neutral_stack_start(c,trial,free,s,stats);
    if (p.refined) p.refined->v.clear();
    x.swap(trial);
    return true;
}

} // namespace

// DC uses the prescribed initial value of an integrator and zero
// derivative of a stationary input. Use a separate compiled equation so
// the transient and AC plans always see the actual storage derivatives.
std::unique_ptr<Circuit> behavior_bias(const Circuit& c) {
    std::unique_ptr<Circuit> bias;
    for (size_t i = 0; i < c.devices.size(); ++i) {
        const auto& d = c.devices[i];
        if (!d.physics_count || !d.physics || !d.physics->behavior) continue;
        auto law = d.physics->model->build.target<BehaviorLaw>();
        if (!law || law->states.empty() || law->initializing) continue;
        if (!bias) bias = std::make_unique<Circuit>(c);
        auto model = std::make_shared<PhysicsModel>(*d.physics->model);
        model->id = "initial " + model->id;
        model->build.target<BehaviorLaw>()->initializing = true;
        auto& data = bias->devices[i].physics;
        data = std::make_shared<PhysicsDeviceData>(*data);
        data->behavior = model;
        data->model = model.get();
    }
    return bias;
}

namespace {
Vec solve(const Circuit& c, Stats& stats, bool given, InitialTangent* tangent = nullptr,
          DCNodes* refined = nullptr, const Vec* rates = nullptr, bool measured = false,
          DCWorkspace* workspace = nullptr, bool startup = false,
          const EventCharge* arrival = nullptr) {
    // At events, reimpose the arriving charges and solve the new
    // algebraic state. The initial conditions only apply at startup.
    // A sweep owns its bias circuit for the entire workspace lifetime.
    // Its compiled plan borrows device pointers across drive updates.
    if (!arrival && !workspace) {
        if (auto bias = behavior_bias(c))
            return solve(*bias,stats,given,tangent,refined,rates,measured,nullptr,startup);
    }
    Problem p(c, given, rates, arrival);
    p.workspace = workspace;
    const Vec* previous = workspace && !workspace->previous.empty() ? &workspace->previous : nullptr;
    // Refinement requires every device to consume the extra voltage bits.
    // Temporary shunt stages only provide a guess for the next solve.
    // A final wide result needs a consumer that retains the extra bits.
    // Junction diodes consume the refined terminal drop. Their private
    // junction voltage is already differential and independent of bias.
    DCNodes preview;
    if (std::all_of(p.physics_devs.begin(), p.physics_devs.end(), [](auto d){
            return thermal_sink_pin(*d) >= 0 || d->physics->behavior ||
                   continuous_switch(*d) || junction_diode(*d) || spreading_contact(*d);
        }) &&
        std::all_of(p.mos.begin(), p.mos.end(), [](auto d){
            return d->model.level == 1 || d->model.level == 54 || d->model.uses_osdi();
        })) {
        p.refined = refined ? refined : &preview;
        p.wide_result = refined != nullptr;
    }
    if (workspace && workspace->screen_contacts) p.screen_contacts = true;
    auto initial = [&](Vec& x, History& history) {
        try {
            attempt(p,x,stats,history,previous ? "previous" : "direct",0,previous || !p.nonlinear);
        } catch (const Error& e) {
            // A transistor or a controlled source can be the only
            // return, even when all wires have the same resistance.
            // Screen with the Jacobian before adding shunts. Keep
            // this basis on the rest of a sweep if it succeeds.
            if (p.screen_contacts || p.contacts.empty() ||
                (e.code != "E_SINGULAR" && e.code != "E_CONVERGENCE" && e.code != "E_BACKWARD")) throw;
            bool controlled = p.controlled_drive ||
                std::any_of(p.physics_devs.begin(),p.physics_devs.end(),
                            [](auto d) { return bool(d->physics->behavior); });
            if (p.mos.empty() && (given || !c.nodeset.empty() || !controlled)) throw;
            Problem retry = p;
            retry.screen_contacts = true;
            x = previous ? *previous : p.seed;
            attempt(retry,x,stats,history,"contact",0);
            if (workspace) workspace->screen_contacts = true;
        }
    };
    if (previous) {
        // The first point checked topology. Problem still rechecks ideal
        // constraints and refreshes the drive-dependent residual scales.
        // A stalled solve can retry from this bias, never a cold restart.
        Vec trial = *previous;
        History history;
        try {
            initial(trial,history);
        } catch (const Error& e) {
            if (p.nonlinear && e.code == "E_CONVERGENCE" &&
                retry_sweep(p,*previous,trial,stats,history)) return trial;
            if (e.code != "E_SINGULAR") throw;
            // A previously conducting stack may now have a free voltage.
            // Require the full cutoff proof before dropping that coordinate.
            trial = p.seed;
            if (!rails(c,trial,&stats.dc_floating) || stats.dc_floating.empty()) throw;
            if (refined) refined->v.clear();
        }
        return trial;
    }
    Vec x = p.seed;
    if (!given && p.nonlinear) {
        if (c.nodeset.empty() && rails(c, x, measured ? &stats.dc_floating : nullptr,
                                       startup ? &stats : nullptr)) return x;
        x = p.seed;
    }
    check_ground(c, given, p.charge_constraints);
    if (p.n == 0) return x;
    if (!given && p.nonlinear && !c.nodeset.empty()) nodeset_seed(p,x,stats);
    History last_unshunted;
    try {
        if (!channel_bias(p,x,stats)) initial(x,last_unshunted);
    } catch (const Error& err) {
        if (!p.nonlinear || !retryable(err)) throw;
        try {
            continuation(p,x,stats,last_unshunted);
        } catch (const Error& e) {
            if (!retryable(e)) throw;
            if (startup && e.code == "E_SINGULAR" && loaded_stack(p,x,stats)) return x;
            if (!source_seed(p,x,stats) && (e.code == "E_SINGULAR" || !supply_seed(p,x,stats))) {
                // After a failed shunt reduction, x still holds the last
                // converged static bias. Let it move at full supply. Wait
                // until both ramps fail to preserve their choice of root.
                bool stalled = e.code == "E_CONVERGENCE" && e.dc &&
                               e.dc->shunt < initial_shunt;
                if (!stalled || p.given || p.mos.empty() ||
                    !relax_bias(p,x,x,stats,last_unshunted)) throw;
            }
        }
    }
    if (startup) check_cutoff_boundary(p,x,stats);
    // Recheck each original KVL at the rounded solution. A large
    // common mode can obscure a control difference or alter a guard.
    for (auto [d,bias] : p.slope_laws) {
        Vec scratch, distances;
        auto law = d->physics->model->build.target<BehaviorLaw>();
        double demand = law->sample(*d->physics,x,nullptr,0,scratch,distances);
        double actual = get(x,d->pin[0])-get(x,d->pin[1]);
        if (!(std::abs(actual-demand) <= voltage_limit(std::abs(actual)+std::abs(demand))))
            throw Error("E_RESIDUAL",d->name + " cannot preserve its voltage at the rounded initial state.");
    }
    if (given && refined && !refined->v.empty()) {
        // Both stored initial conditions and event projections can need
        // wider contact drops. Check the rounded state, including all C
        // slope currents, against the ordinary transient endpoint budget.
        p.refined = nullptr;
        System rounded;
        Vec currents;
        p.evaluate(x,rounded,0,currents);
        for (int i=0; i<p.n; ++i) {
            bool held = i < c.size() && !p.fixed_current.empty() && p.fixed_current[i];
            double limit = i < c.nodes ? 0.5*(1e-3*c.opt.atol + c.opt.rtol*currents[i]) :
                           held ? 1e-3*c.opt.atol : c.opt.atol;
            if (!std::isfinite(limit) || !(std::abs(rounded.f[i]) <= limit)) {
                const char* unit = is_thermal_node(c,i) ? "W" : i < c.nodes || held ? "A" : "V";
                rounding_failure(true,rates ? "switch event" : "initial state",
                                 row_name(p,i),unit,rounded.f[i],limit);
            }
        }
    }
    if (tangent) {
        if (!p.slope_laws.empty())
            throw Error("E_SENSITIVITY","Behavioral voltage slope constraints need initial derivatives.");
        // Retain the actual independent constraint equations. For partials
        // the auxiliary slope normalization is fixed at its nominal value.
        // The contribution from log(C) to KCL is the physical C current,
        // including on dependent cycle edges without their own unknown.
        System sys;
        Vec scale;
        p.evaluate(x, sys, 0, scale);
        auto& moving = tangent->moving;
        if (!moving.empty()) {
            if (p.ic.size() < p.dynamic.size()) {
                // Insert fixed constraints first. A changing capacitor
                // voltage in any cycle could invalidate another imposed
                // voltage, even if its own row survived elimination.
                Forest fixed(c,true);
                for (const auto& d : c.devices)
                    if (d.kind == Kind::V && !moving.contains(&d)) fixed.join(d,d.source.at(0,d.value));
                for (const auto& d : c.devices)
                    if (d.kind == Kind::C && !moving.contains(&d)) fixed.join(d,d.ic);
                for (const auto& d : c.devices) if (moving.contains(&d)) {
                    if (fixed.find(1+d.pin[0]).root == fixed.find(1+d.pin[1]).root)
                        throw Error("E_SENSITIVITY",d.name +
                            " has a moving initial voltage tied to another imposed voltage.");
                    fixed.join(d,d.kind == Kind::V ? d.value : d.ic);
                }
            }
            int row = c.size();
            for (const auto* d : p.ic) {
                if (auto it = moving.find(d); it != moving.end()) it->second = row;
                ++row;
            }
        }
        tangent->size = p.n;
        tangent->jacobian = std::move(sys.df);
        tangent->capacitor_currents.clear();
        for (auto& d : p.dynamic)
            tangent->capacitor_currents.push_back(d.bias + d.g * (get(x,d.a)-get(x,d.b)));
    }
    x.resize(c.size());
    return x;
}

} // namespace
Vec op_refined(const Circuit& c, Stats& stats, DCNodes& wide) {
    return solve(c,stats,false,nullptr,&wide);
}

Vec transient_bias(const Circuit& c, Stats& stats, Vec* channel_tail) {
    if (auto bias = behavior_bias(c)) return transient_bias(*bias,stats,channel_tail);
    DCNodes wide;
    Vec x = solve(c,stats,false,nullptr,&wide,nullptr,false,nullptr,!c.prebias);
    if (wide.v.empty()) return x;
    // Re-evaluate the actual transient state at t=0. Only BDF and
    // trap retain a second word for Level 1 channels and RC contacts.
    // First try the ordinary projection. If it fails, repeat every
    // row test, with the same limits and no charge allowance.
    System s;
    Vec currents;
    stamp(c,x,0,s,&currents);
    auto failed_row = [&]() -> std::pair<int,double> {
        for (int i=0; i<c.size(); ++i) {
            double limit = i<c.nodes ? 0.5*(1e-3*c.opt.atol+c.opt.rtol*currents[i]) : c.opt.atol;
            if (!std::isfinite(limit) || !(std::abs(s.f[i]) <= limit)) return {i,limit};
        }
        return {-1,0};
    };
    auto [i,limit] = failed_row();
    bool rc=channel_tail && RcContact::network(c);
    if (channel_tail && (i>=0 || rc)) {
        channel_tail->assign(c.size(),0.);
        for (int j=0; j<c.nodes; ++j) (*channel_tail)[j] = double(wide.v[j]-x[j]);
        for (const auto& d : c.devices)
            if ((d.kind==Kind::NMOS || d.kind==Kind::PMOS) && d.model.level==1 && !d.physics)
                refine_channel(d,x,*channel_tail,s.f,currents);
        if (rc) for (const auto& d : c.devices)
            if (RcContact::eligible(d)) RcContact(d).refine(x,*channel_tail,s.f,currents);
        std::tie(i,limit) = failed_row();
    }
    if (i>=0) {
        const char* unit = is_thermal_node(c,i) ? "W" : i<c.nodes ? "A" : "V";
        rounding_failure(false,"initial bias",c.names[i],unit,s.f[i],limit);
    }
    return x;
}

Results measure_bias(const Circuit& c, Stats& stats, const Vec& x, const DCNodes& wide) {
    // An open capacitor or shorted winding needs no DC charge stamp.
    // Still validate the constitutive law at each reported operating
    // point, including when the DC sweep uses its previous solution.
    for (const auto& d : c.devices) if (d.physics && d.physics->constitutive) {
        auto [p,n,cp,cn] = d.pin;
        double u = flux_coil(d) ? x[d.branch] : wide.v.empty() ?
                   get(x,p) - get(x,n) : wide.drop(p,n);
        constitutive_slope(d,u);
    }
    if (!wide.v.empty()) stats.method = "op-refined";
    if (!stats.dc_floating.empty()) stats.method = "op-cutoff";
    auto free = [&](int i) {
        return std::binary_search(stats.dc_floating.begin(),stats.dc_floating.end(),i);
    };
    Results out;
    out.reserve(c.queries.size());
    for (const auto& q : c.queries) {
        if (!q.current && q.index != q.negative && (free(q.index) || free(q.negative)))
            out.push_back({unit(q),0,"undetermined_dc"});
        else out.push_back({unit(q),read_probe(c,q,x,0,wide.v.empty() ? nullptr : &wide)});
    }
    return out;
}

static Results measure_point(const Circuit& c, Stats& stats, DCWorkspace* workspace) {
    DCNodes wide;
    stats.method = "op";
    stats.dc_floating.clear();
    Vec x = solve(c,stats,false,nullptr,&wide,nullptr,true,workspace);
    auto out = measure_bias(c,stats,x,wide);
    if (workspace) {
        // The witness used for a free coordinate is never a bias seed.
        if (stats.dc_floating.empty()) workspace->previous = std::move(x);
        else workspace->previous.clear();
    }
    return out;
}

Results measure_op(const Circuit& c, Stats& stats) {
    return measure_point(c,stats,nullptr);
}

DCSeries dc_sweep(const Circuit& circuit, Stats& stats) {
    // Private copy, including any auxiliary T-line branches. A failed
    // solve or a later stream request cannot observe the last drive.
    Circuit c = dc_network(circuit);
    c.opt.analysis = Analysis::Op;
    // Build stationary idt/ddt equations once, before taking any device
    // references. The same circuit must receive every swept source edit.
    if (auto bias = behavior_bias(c)) c = std::move(*bias);
    const auto& grid = c.sweep;
    auto& drive = c.devices.at(grid.inner.device);
    auto* outer = grid.outer.count ? &c.devices.at(grid.outer.device) : nullptr;
    DCSeries series;
    series.points.reserve(grid.size());
    size_t stored = 0;
    DCWorkspace workspace;
    Vec row_start;
    auto& previous = workspace.previous;
    for (int i=0; i<grid.size(); ++i) {
        const int column = i % grid.inner.count;
        drive.value = grid.inner.at(column);
        if (!column && outer) {
            outer->value = grid.outer.at(i / grid.inner.count);
            // Restart at the previous row's first bias. Carrying the end
            // across a large flyback can select a different latch state.
            if (grid.inner.count > 1) previous.swap(row_start);
        }
        // A network of ground-referenced current probes can have zero
        // unknowns. Its empty bias is determined and was never discarded.
        const bool discarded = previous.empty() && c.size() > 0;
        const char* seed = !i ? "initial" : discarded ? "after_cutoff" :
                           column ? "previous" : "previous_row";
        workspace.point = i;
        workspace.substeps = 0;
        auto before = stats.newton, shunts = stats.dc_shunts;
        try {
            auto results = measure_point(c,stats,&workspace);
            if (!column && outer && grid.inner.count > 1) row_start = previous;
            // The CLI returns a single atomic stream row. Bound storage
            // even when a large stack has many free coordinates per point.
            stored += results.size() + stats.dc_floating.size();
            if (stored > 1000000)
                throw Error("E_RESULTS",".dc exceeds one million measurements and floating node names.");
            series.points.push_back({drive.value,outer ? outer->value : 0,seed,
                                     stats.newton-before,stats.dc_shunts-shunts,
                                     workspace.substeps,stats.method,
                                     std::move(stats.dc_floating),std::move(results)});
        } catch (const Error& e) {
            std::ostringstream where;
            where.precision(17);
            where << ".dc point " << i+1 << " (" << drive.name << "=" << drive.value
                  << (drive.kind == Kind::V ? " V" : " A");
            if (outer) where << ", " << outer->name << "=" << outer->value
                             << (outer->kind == Kind::V ? " V" : " A");
            where << ") " << e.what();
            series.failure.emplace(e.code,where.str(),e.dc);
            break;
        }
    }
    stats.dc_floating.clear();
    stats.method = "dc-sweep";
    return series;
}

Vec op(const Circuit& c, Stats& stats) { return solve(c, stats, false); }
Vec initial_with_rates(const Circuit& c, Stats& stats, const Vec& rates, const Vec& left) {
    DCNodes wide;
    EventCharge arrival(c,left);
    auto x = solve(c,stats,true,nullptr,&wide,&rates,false,nullptr,false,&arrival);
    arrival.verify(c,x);
    check_winding_constraints(c,&x);
    return x;
}
Vec initial(const Circuit& c, Stats& stats, InitialTangent* tangent) {
    DCNodes wide;
    auto x = solve(c, stats, true, tangent, &wide);
    check_winding_constraints(c,&x);
    return x;
}
} // namespace mirch
