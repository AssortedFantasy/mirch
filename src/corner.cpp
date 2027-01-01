#include "corner.hpp"
#include "rc_contact.hpp"
#include "bias_hold.hpp"
#include "differential_charge.hpp"
#include "compiled_plan.hpp"
#include "transient_feedback.hpp"
#include "csc.hpp"
#include "dc_balance.hpp"
#include "diagnose.hpp"
#include "junction_diode.hpp"
#include "magnetics.hpp"
#include "storage.hpp"
#include "sine.hpp"
#include "stamp.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <optional>

namespace mirch {
namespace {
struct Islands {
    vector<int> parent;
    explicit Islands(int n): parent(n+1) { std::iota(parent.begin(), parent.end(), 0); }
    int root(int i) {
        while (i != parent[i]) i = parent[i] = parent[parent[i]];
        return i;
    }
    bool join(int a, int b) {
        int p = root(a+1), n = root(b+1);
        parent[std::max(p,n)] = std::min(p,n);
        return p != n;
    }
    bool join(const Device& d) { return join(d.pin[0], d.pin[1]); }
    vector<int> groups() {
        vector<int> result(parent.size());
        for (int i=0; i<int(parent.size()); ++i) result[i] = root(i)-1;
        return result;
    }
};

// Constant gate capacitors are physically the same elements as explicit C.
template<class Callback>
void capacitors(const Circuit& c, const Callback& apply) {
    for (const auto& d : c.devices) {
        if (ramp_cap(d) && d.physics->params[0] == d.physics->params[1])
            apply(d.pin[0],d.pin[1],d.physics->params[0],nullptr);
        else if (capacitor_device(d))
            apply(d.pin[0], d.pin[1], d.value, moving_storage(d) || voltage_cap(d) ? &d : nullptr);
        if (d.kind == Kind::NMOS || d.kind == Kind::PMOS) {
            if (d.model.cgs) apply(d.pin[1], d.pin[2], d.model.cgs,nullptr);
            if (d.model.cgd) apply(d.pin[1], d.pin[0], d.model.cgd,nullptr);
        }
    }
}

bool behavioral_voltage(const Device& d) {
    return d.physics && d.physics->behavior && d.branch >= 0;
}

// A meter sees the accepted branch currents, but it does not own
// the integrator's private predicate latches. At a comparison it must
// keep the solved one-sided B current in KCL, never retest the guard.
bool voltage_law(const Device& d, bool metering) {
    return behavioral_voltage(d) && !(metering && d.physics->guarded);
}

// A VCVS whose control terminals share a C,V component cannot jump
// in voltage. Include its output in that graph too, allowing cascades
// in either declaration order. Return false for unresolved controls.
bool voltage_graph(const Circuit& c, Islands& graph, bool& loop, bool junctions = false,
                   bool external = false, bool metering = false) {
    capacitors(c,[&](int a, int b, double, const Device*) { graph.join(a,b); });
    // Even without a voltage source, another capacitive path can
    // constrain the junction current, e.g. a parallel fixed capacitor.
    if (junctions) for (const auto& d : c.devices)
        if (junction_diode(d)) loop |= !graph.join(d);
    vector<const Device*> pending;
    for (const auto& d : c.devices) {
        if (d.kind == Kind::V) loop |= !graph.join(d);
        if (!external && (d.kind == Kind::E || behavioral_voltage(d))) pending.push_back(&d);
    }
    if (external) {
        // A dependent voltage on a bridge of the C,V graph fixes only
        // relative common-mode slope. Its solved branch current already
        // enters KCL. Omitting its derivative is unsafe on a cycle.
        auto test = graph;
        for (const auto& d : c.devices)
            if ((d.kind == Kind::E || behavioral_voltage(d)) &&
                !test.join(d)) return false;
    }
    while (!pending.empty()) {
        auto count = pending.size();
        std::erase_if(pending,[&](const Device* d) {
            if (d->kind == Kind::E) {
                if (d->value && graph.root(d->pin[2]+1) != graph.root(d->pin[3]+1)) return false;
            } else {
                if (!BehaviorSlope::constrained(*d,[&](int a,int b) {
                    return graph.root(a+1) == graph.root(b+1);
                })) return false;
                if (!voltage_law(*d,metering)) return true;
            }
            loop |= !graph.join(*d);
            return true;
        });
        if (count == pending.size()) return false;
    }
    return true;
}

// A flux law Phi(i,t) contributes dPhi/di to the derivative network.
// Use sech² for the saturating term to retain the slope at high bias.
double incremental(const Device& d, const Vec& x, double t) {
    if (voltage_cap(d)) return differential_cap(d, get(x,d.pin[0])-get(x,d.pin[1]));
    if (flux_coil(d)) return constitutive_slope(d,x[d.branch]);
    if (!saturating_coil(d)) return storage(d,t);
    const auto& a = d.physics->params;
    double sech = 1/std::cosh(x[d.branch]/a[1]);
    double l = a[3] + (a[0]-a[3])*sech*sech;
    if (!(l > 0) || !std::isfinite(1/l))
        throw Error("E_STORAGE", d.name + " has unresolved incremental inductance.");
    return l;
}

void stamp_pair(Entries& matrix, int a, int b, double g) {
    if (a == b) return;
    if (a >= 0) matrix.push_back({a,a,g});
    if (b >= 0) matrix.push_back({b,b,g});
    if (a >= 0 && b >= 0) {
        matrix.push_back({a,b,-g});
        matrix.push_back({b,a,-g});
    }
}
} // namespace

bool sensed_capacitor_loop(const Circuit& c) {
    vector<bool> sensors;
    for (const auto& d : c.devices) if (d.physics)
        for (auto entry : d.physics->current_inputs) {
            if (sensors.empty()) sensors.resize(c.size());
            sensors[entry.second] = true;
        }
    if (sensors.empty()) return false;
    Islands graph(c.nodes);
    capacitors(c,[&](int a, int b, double, const Device*) { graph.join(a,b); });
    // Insert sensed edges last. Closing a cycle earlier, elsewhere
    // on a common ground rail, cannot implicate a tree sensor.
    for (const auto& d : c.devices)
        if (d.kind == Kind::V && !sensors[d.branch]) graph.join(d);
    vector<int> loops;
    for (const auto& d : c.devices)
        if (d.kind == Kind::V && sensors[d.branch] && !graph.join(d)) loops.push_back(d.pin[0]+1);
    if (loops.empty()) return false;
    vector<bool> cyclic(c.nodes+1);
    for (int node : loops) cyclic[graph.root(node)] = true;
    for (const auto& d : c.devices) {
        if (d.kind == Kind::V && d.source.wave != Wave::DC && cyclic[graph.root(d.pin[0]+1)])
            return true;
    }
    return false;
}

double SlopeCorners::Drive::change(double t) {
    if (next != t) return 0;
    const auto& s = d->source;
    next = s.next(t);
    // SIN can start after a delay. Its arriving slope is then zero.
    double before = slope;
    slope = s.wave == Wave::Sin ? s.sin_slope(t) : std::isfinite(next) ?
        (s.at(next,0)-s.at(t,0))/(next-t) : 0;
    return slope-before;
}

// A feedback amplifier can sense a load behind two inductors. Its output
// jumps too, so a rigid shift of the load island alone would violate KVL.
// At a slope change solve for both algebraic jumps and changes of slope.
struct SlopeCorners::Cutset {
    const Circuit& c;
    vector<Drive> drives;
    Entries differentiated;
    vector<int> shift;
    vector<bool> slope_row;

    explicit Cutset(const Circuit& circuit) : c(circuit) {}
    bool prepare(CurrentBalance&);
    bool update(double t, Vec& x, Stats& stats);
    void solve(double t, const Vec& forcing, Vec& x, Stats& stats);
};

SlopeCorners::~SlopeCorners() = default;

SlopeCorners::SlopeCorners(const Circuit& c, vector<int>* mapping, Use use)
    : circuit(c), given(c.opt.given || c.prebias.release_at_zero) {
    // Stage quadrature integrates the raw displacement current. A
    // current integral alone does not need instantaneous interpolation.
    bool stage_charge = use == Use::StageCharge;
    if (stage_charge) use = Use::Transient;
    bool stage_adjoint = use != Use::Transient;
    // Retain the smaller C,V projection and the coupled F/H solve
    // where available. A G current driving L can require a projection
    // even without a time-varying independent current source.
    bool windings = use != Use::Adjoint && std::any_of(c.devices.begin(),c.devices.end(),
            [](const Device& d){ return d.kind == Kind::L; });
    // Retain stage quadrature at interior slope jumps. Smooth affine
    // drives have a unique output derivative on the whole replay grid.
    bool smooth = use == Use::Adjoint && !given &&
        std::all_of(c.devices.begin(),c.devices.end(),[](const Device& d) {
            return d.source.wave == Wave::DC ||
                   (d.source.wave == Wave::Sin && !sine::delay(d.source.args));
        });
    if ((windings || smooth) && affine(c,mapping,use)) {
        complete = coupled = true;
        return;
    }
    if (!mapping && !stage_adjoint && !stage_charge && prescribed_terminals(c)) {
        terminal_projection(c);
        complete = true;
        return;
    }
    passive(c,mapping,stage_adjoint);
    if (!complete && !windings && use != Use::Adjoint &&
        (controlled(c,mapping) || affine(c,mapping,Use::Transient))) {
        complete = coupled = true;
        return;
    }
    // Other stage adjoints differentiate their own jump quadrature.
    if (complete || mapping || stage_adjoint) return;
    // A current-driven inductive island or external voltage control
    // need not prevent instantaneous junction current reconstruction.
    // Keep this distinct from the proof that all slope jumps are known.
    if (std::any_of(c.devices.begin(),c.devices.end(),junction_diode) &&
        std::all_of(c.devices.begin(),c.devices.end(),[&](const Device& d) {
            if (junction_diode(d))
                return junction_storage(d) && !junction_resistance(d,c.opt.temp_c+273.15);
            // Additional charge must have a stamp in the slope
            // network. A current sensor could send a correction
            // straight back into an algebraic drive.
            if (d.control >= 0 || d.kind == Kind::OSDI || d.kind == Kind::T ||
                sdirk::nonlinear_storage(d)) return false;
            if (!d.physics || capacitor_device(d) || nonlinear_coil(d)) return true;
            return d.physics->current_inputs.empty() &&
                   !physics_model_props(*d.physics->model).has_charge;
        })) {
        capacitive.current_network(c,nullptr,true,true);
    }
    if (std::none_of(c.devices.begin(),c.devices.end(),[](const Device& d) {
            return d.kind == Kind::I && d.source.wave != Wave::DC;
        })) return;
    auto candidate = std::make_unique<Cutset>(c);
    if (candidate->prepare(currents)) {
        cutset = std::move(candidate);
        complete = true;
    }
}

bool SlopeCorners::Cutset::prepare(CurrentBalance& currents) {
    Islands fixed(c.nodes);
    bool loop = false;
    voltage_graph(c,fixed,loop);
    for (const auto& d : c.devices) {
        if (moving_storage(d) || d.source.wave == Wave::Sin) return false;
        switch (d.kind) {
        case Kind::V: break;
        case Kind::NMOS: case Kind::PMOS:
            if (d.model.level != 1) return false;
            break;
        case Kind::C: case Kind::L: case Kind::K: case Kind::R: case Kind::I:
        case Kind::E: case Kind::G: case Kind::F: case Kind::H: case Kind::D: break;
        default: return false;
        }
    }
    // C and independent V drops cannot jump. One variable per connected
    // component shifts all of its potentials. Every other variable in
    // that component represents a slope relative to its representative.
    shift.resize(c.size(),-1);
    slope_row.resize(c.size());
    for (int i=0; i<c.nodes; ++i) shift[i] = fixed.root(i+1)-1;
    Islands island = fixed;
    for (const auto& d : c.devices) {
        if (d.kind == Kind::R || d.kind == Kind::E || d.kind == Kind::H) island.join(d);
        if (d.kind == Kind::V || d.kind == Kind::E || d.kind == Kind::H) {
            shift[d.branch] = d.branch;
            if (d.kind == Kind::V || (d.kind == Kind::E &&
                    (!d.value || fixed.root(d.pin[2]+1) == fixed.root(d.pin[3]+1)))) {
                slope_row[d.branch] = true;
                auto term = [&](int pin, double gain) {
                    if (pin >= 0 && shift[pin] != pin)
                        differentiated.push_back({d.branch,pin,gain});
                };
                term(d.pin[0],1);
                term(d.pin[1],-1);
                if (d.kind == Kind::E) {
                    term(d.pin[2],-d.value);
                    term(d.pin[3],d.value);
                }
            }
        }
    }
    // Within an island every static flow must cancel, including
    // controlled outputs. Their control pins need not be on that island.
    for (const auto& d : c.devices) {
        auto group = [&](int k) { return island.root(d.pin[k]+1)-1; };
        int a = group(0), b = group(1);
        if (d.kind == Kind::NMOS || d.kind == Kind::PMOS) {
            if (a != group(2)) return false;
        } else if (d.kind == Kind::G || d.kind == Kind::F || d.kind == Kind::D) {
            if (a != b) return false;
        }
        if (a == b) continue;
        if (d.kind == Kind::I && d.source.wave != Wave::DC)
            drives.push_back({&d,b,a});
    }
    if (drives.empty()) return false;
    if (loop) for (const auto& d : c.devices)
        if (d.kind == Kind::V && d.source.wave != Wave::DC)
            drives.push_back({&d,d.branch,-1});
    currents.prepare(c,island.groups(),drives);
    for (auto e : currents.coils) {
        differentiated.push_back(e);
        slope_row[e.row] = true;
    }
    return true;
}

void SlopeCorners::CurrentBalance::prepare(const Circuit& c, const vector<int>& root,
                                           const vector<Drive>& drives) {
    for (int i=0; i<c.nodes; ++i)
        if (root[i+1] >= 0) members.emplace_back(root[i+1],i);
    for (const auto& d : c.devices) if (d.kind == Kind::L || nonlinear_coil(d)) {
        int a = root[d.pin[0]+1], b = root[d.pin[1]+1];
        if (a == b) continue;
        if (a >= 0) coils.push_back({a,d.branch,1});
        if (b >= 0) coils.push_back({b,d.branch,-1});
    }
    for (const auto& drive : drives) if (drive.d->kind == Kind::I)
        ramps.push_back({&drive,root[drive.d->pin[1]+1],root[drive.d->pin[0]+1]});
}

// At adjacent knots the absolute current may move by less than one
// ulp. Subtracting two rounded KCL sums then creates a fictitious
// L*ulp(I)/h voltage. Preserve the island sum in increments instead,
// without changing the Jacobian or the rounded endpoint KCL checks.
void SlopeCorners::current_constraints(Vec& rhs, const Vec* dx, double dt) const {
    for (auto [root,i] : currents.members) {
        if (i == root) rhs[root] = 0;
        else rhs[root] -= rhs[i];
    }
    if (dx) for (auto [i,j,g] : currents.coils) rhs[i] -= g*(*dx)[j];
    for (auto [drive,p,n] : currents.ramps) {
        if (p >= 0) rhs[p] += drive->slope*dt;
        if (n >= 0) rhs[n] -= drive->slope*dt;
    }
}

bool SlopeCorners::Cutset::update(double t, Vec& x, Stats& stats) {
    Vec forcing;
    const Device* cause = nullptr;
    for (auto& drive : drives) {
        double change = drive.change(t);
        if (change == 0 || (c.opt.given && t == 0)) continue;
        cause = drive.d;
        if (forcing.empty()) forcing.resize(c.size());
        if (drive.plus >= 0) forcing[drive.plus] += change;
        if (drive.minus >= 0) forcing[drive.minus] -= change;
    }
    if (!cause) return false;
    try {
        solve(t,forcing,x,stats);
    } catch (const Error& e) {
        throw Error(e.code, "Inductive cutset at " + diagnostic::quantity(t,"s") + " near " +
            cause->name + ". Check that controlled voltage sources allow continuous capacitor "
            "voltages at this slope change. " + e.what());
    }
    return true;
}

void SlopeCorners::Cutset::solve(double t, const Vec& forcing, Vec& x, Stats& stats) {
    // Integrated KCL fixes capacitor drops and inductor currents.
    // Subtract the arriving equations from their departing counterparts:
    //   F(x + jump) - F(x) + dQ/dx * slope_change = 0.
    // Replace one redundant KCL per floating island by the derivative
    // of its total current. The L rows include any mutual inductance.
    auto balance = DCBalance::currents(c);
    System sys;
    stamp_currents(c,x,t,sys,balance.get());
    const Vec before = sys.f;
    Entries rates = differentiated;
    for (auto [i,j,v] : sys.dq)
        if (!slope_row[i] && shift[j] != j) rates.push_back({i,j,v});
    const auto base = rates.size();
    Linear linear;
    Vec y(c.size()), trial(x), rhs, scale(c.size());
    for (int iter=0; iter<32; ++iter) {
        if (iter) stamp_currents(c,trial,t,sys,balance.get());
        rhs = forcing;
        rates.resize(base);
        for (int i=0; i<c.size(); ++i) {
            if (!slope_row[i]) rhs[i] += before[i]-sys.f[i];
            scale[i] = std::abs(forcing[i]);
        }
        for (auto [i,j,v] : rates) {
            rhs[i] -= v*y[j];
            scale[i] += std::abs(v*y[j]);
        }
        for (auto [i,j,v] : sys.df) if (!slope_row[i] && shift[j] >= 0) {
            rates.push_back({i,shift[j],v});
            scale[i] += std::abs(v)*(std::abs(x[j])+std::abs(trial[j]));
        }
        bool converged = iter > 0;
        for (int i=0; i<c.size(); ++i) {
            double residual = 128 * std::numeric_limits<double>::epsilon() * scale[i];
            if (!slope_row[i]) residual += 1e-5 * c.opt.atol * (i < c.nodes ? .001 : 1);
            if (!(std::abs(rhs[i]) <= residual)) converged = false;
        }
        if (converged) {
            x.swap(trial);
            return;
        }
        linear.solve(rates,rhs,stats);
        ++stats.newton;
        double gain = 1;
        for (const auto& d : c.devices) if (d.kind == Kind::D) {
            int p = d.pin[0], n = d.pin[1];
            auto jump = [&](int k) { return k < 0 ? 0 : get(rhs,shift[k]); };
            double dv = jump(p)-jump(n);
            double ideality = d.model.diode().n;
            double limit = std::max(.1*ideality,.45*ideality-(get(trial,p)-get(trial,n)));
            if (dv > limit) gain = std::min(gain,limit/dv);
        }
        for (int i=0; i<c.size(); ++i) y[i] += gain*rhs[i];
        for (int i=0; i<c.size(); ++i) trial[i] = x[i]+get(y,shift[i]);
    }
    throw Error("E_NEWTON","Failed to resolve the departing state.");
}

// Write the affine DAE as Gx + Cx' = b. The columns of N span ker C:
// one common mode per ungrounded capacitor component, one coordinate
// per storage-free branch. Winding currents are storage coordinates.
// For directions in ker(N'GN) a stage value can be a weighted
// average. Examples are the current through an amplifier clamping a
// capacitor and the voltage across a driven coil.
//
// Replace that common-mode slope by a correction to the coordinate.
// On storage rows solve C x' + G correction = -F. Replace the remaining
// rows by differentiated algebraic constraints N'G x' = N'b'. The
// correction leaves both Cx and N'Gx unchanged. This also differentiates
// the controls through resistor dividers and branch-current sensors.
bool SlopeCorners::affine(const Circuit& c, vector<int>* mapping, Use use) {
    bool dependent = false, cap = false, ind = false, sine = false;
    bool driven = false, current_law = false, magnetic = false;
    for (const auto& d : c.devices) {
        if (d.model.relay || moving_storage(d)) return false;
        switch (d.kind) {
        case Kind::C: cap = true; break;
        case Kind::L: ind = true; break;
        case Kind::K: magnetic = true; break;
        case Kind::I: case Kind::V:
            sine |= d.source.wave == Wave::Sin;
            driven |= d.source.wave != Wave::DC;
            break;
        case Kind::R: break;
        case Kind::Physics:
            if (!d.physics->behavior || d.physics->reads_time || d.physics->guarded ||
                d.physics_count || !physics_model_props(*d.physics->model).is_linear) return false;
            [[fallthrough]];
        case Kind::G: case Kind::E: case Kind::H: case Kind::F:
            dependent = true;
            current_law |= d.branch < 0;
            break;
        default: return false;
        }
    }
    // A continuous ramp through a current law can impose a winding
    // voltage jump even without an independent current source.
    if (!sine && !(driven && ind && current_law)) return false;
    if (!(cap || ind) || !(dependent || (use != Use::Transient && ind))) return false;

    // The flux rows of dQ/dx include all mutual terms. A zero-flux
    // direction, however, need not preserve each winding current.
    if (magnetic && !validate_couplings(c)) return false;

    Islands graph(c.nodes);
    for (const auto& d : c.devices) if (d.kind == Kind::C && d.value) graph.join(d);
    // For voltage shifts contract resistors and voltage constraints.
    // A series R translates with a winding terminal, while even a tiny
    // shunt prevents a jump.
    auto island = graph;
    vector<bool> shifted(c.size());
    for (const auto& d : c.devices) {
        if (d.kind == Kind::R) island.join(d);
        if (d.kind == Kind::V || d.kind == Kind::E || d.kind == Kind::H || behavioral_voltage(d)) {
            island.join(d);
            shifted[d.branch] = true;
        }
    }
    auto components = island.groups();
    auto group = [&](int i) { return i<c.nodes ? components[i+1] : i; };
    bool floating = false;
    for (int i=0; i<c.nodes; ++i) {
        shifted[i] = group(i) == i;
        floating |= shifted[i];
    }
    // A differential control inside a translated island keeps its
    // voltage. Behavioral laws bind each V(p,n) as a pair of pins too.
    auto preserve = [&](int p, int n) {
        int a = group(p), b = group(n);
        if (a == b) return;
        if (a >= 0) shifted[a] = false;
        if (b >= 0) shifted[b] = false;
    };
    for (const auto& d : c.devices) {
        if (d.control >= 0) shifted[d.control] = false;
        if (d.kind == Kind::G || d.kind == Kind::E) preserve(d.pin[2],d.pin[3]);
        if (d.physics) {
            for (auto [pin,branch] : d.physics->current_inputs) shifted[branch] = false;
            const auto& pins = d.physics->resolved_pins;
            for (int i=2; i+1<d.physics->model->num_external_ports(); i+=2)
                preserve(pins[i],pins[i+1]);
        }
    }
    // A circulating correction can pass through several unsensed
    // voltage branches in series. Sum differentiated KCL over each
    // whole C,V component to cancel the unknown branch-current slopes.
    // Every other node keeps its own KCL, which fixes the signs and
    // magnitudes of the branch corrections without a dense cycle basis.
    bool loop = false;
    for (const auto& d : c.devices)
        if (d.branch >= 0 && shifted[d.branch]) loop |= !graph.join(d);
    // A control sensing an absolute island voltage can block the
    // rigid shift. Still solve the differentiated equations: singular
    // constraints here must not fall through to a smooth interpolation
    // across the unresolved jump.
    if (!loop && !floating) return false;
    vector<int> root(c.size());
    for (int i=0; i<c.size(); ++i) root[i] = i<c.nodes ? graph.root(i+1)-1 : i;
    for (const auto& d : c.devices) if (d.kind == Kind::L) root[d.branch] = -1;
    auto row = [&](int i) { return i<0 ? -1 : root[i]; };

    System sys;
    stamp(c,Vec(c.size()),0,sys);
    auto& net = capacitive;
    net.affine = true;
    net.rhs.resize(c.size());
    auto shift = [&](int j) { return group(j)>=0 && shifted[group(j)] ? group(j) : -1; };
    for (int i=0; i<c.size(); ++i) {
        if (root[i]!=i) net.balance.emplace_back(i,i);
        if (shift(i)>=0) net.outputs.emplace_back(shift(i),i);
    }
    for (auto [i,j,g] : sys.df) {
        if (root[i]>=0 && !shifted[j]) net.matrix.push_back({root[i],j,g});
        if (root[i]!=i && shift(j)>=0) net.matrix.push_back({i,shift(j),g});
    }
    for (auto [i,j,g] : sys.dq)
        if (root[i]!=i && !shifted[j]) net.matrix.push_back({i,j,g});
    for (const auto& d : c.devices) {
        if (d.kind == Kind::V) net.input(d,d.branch,-1);
        if (d.kind == Kind::I) {
            int p = row(d.pin[1]), n = row(d.pin[0]);
            if (p!=n) net.input(d,p,n);
        }
    }
    if (use == Use::Adjoint) {
        adjoint = std::make_unique<AffineAdjoint>();
        adjoint->root = std::move(root);
    }
    if (mapping) {
        mapping->assign(c.nodes+1,-1);
        for (int i=0; i<c.nodes; ++i) if (!shifted[i]) (*mapping)[i+1] = i;
    }
    return true;
}

// A sensed voltage-source current can jump through a controlled law to
// an algebraic voltage. Solve for both at once. Each C,V component has
// one common-mode correction and relative slopes at all its other nodes.
// Thus G * correction + C * slope = -F fits the original MNA dimension.
// At a corner the same matrix acts on jumps with a zero static RHS.
bool SlopeCorners::controlled(const Circuit& c, vector<int>* mapping) {
    bool sensor = false;
    for (const auto& d : c.devices) {
        switch (d.kind) {
        case Kind::F: case Kind::H: sensor = true; break;
        case Kind::V: case Kind::I: case Kind::R: case Kind::C:
        case Kind::G: case Kind::E: break;
        default: return false;
        }
        if (moving_storage(d)) return false;
    }
    if (!sensor) return false;
    Islands fixed(c.nodes);
    bool loop = false;
    // voltage_graph joins every E whose control drop cannot jump.
    // A remaining E may buffer a jumping H or F output. Keep its
    // undifferentiated law, just like H. A loop through such a law
    // can require a second derivative. Leave it to the full DAE.
    voltage_graph(c,fixed,loop);
    if (!loop && !mapping) return false;
    vector<bool> differentiated(c.size());
    auto graph = fixed;
    for (const auto& d : c.devices) {
        if (d.kind == Kind::V || (d.kind == Kind::E &&
                (!d.value || fixed.root(d.pin[2]+1) == fixed.root(d.pin[3]+1))))
            differentiated[d.branch] = true;
        else if ((d.kind == Kind::H || d.kind == Kind::E) && !graph.join(d)) return false;
    }

    auto& net = capacitive;
    vector<int> shift(c.size()), slope(c.nodes+1,-1);
    for (int j=0; j<c.size(); ++j) {
        shift[j] = j<c.nodes ? fixed.root(j+1)-1 : j;
        if (j<c.nodes && shift[j]!=j) slope[j+1]=j;
        if (shift[j]>=0) net.outputs.emplace_back(shift[j],j);
    }
    for (const auto& d : c.devices)
        if (d.kind == Kind::V) net.input(d,d.branch,-1);
    System sys;
    stamp(c,Vec(c.size()),0,sys);
    for (auto [i,j,v] : sys.df) {
        int k = differentiated[i] ? slope[j+1] : shift[j];
        if (k>=0) net.matrix.push_back({i,k,v});
    }
    for (auto [i,j,v] : sys.dq)
        if (slope[j+1]>=0) net.matrix.push_back({i,slope[j+1],v});
    for (int i=0; i<c.size(); ++i)
        if (!differentiated[i]) net.balance.emplace_back(i,i);
    net.rhs.resize(c.size());
    if (mapping) *mapping = std::move(slope);
    return true;
}

// When independent voltages form a spanning tree there is no free
// storage coordinate. The same tree determines V' from source slopes
// and every source current from F + Q_V V' = 0. Stamp the full terminal
// Jacobian, including cross terms, at each bias. No adapter-private nodes,
// lifted resistors or feedback through source currents are admissible.
bool SlopeCorners::prescribed_terminals(const Circuit& c) {
    if (c.opt.given || c.prebias.release_at_zero || c.prebias || c.size()-c.nodes != c.nodes ||
        !compact_drives(c,CompactUse::Terminals)) return false;
    Islands tree(c.nodes), fixed(c.nodes);
    int count = 0;
    for (const auto& d : c.devices) if (d.kind == Kind::V) {
        if (!tree.join(d)) return false;
        if (d.source.wave == Wave::DC) fixed.join(d);
        ++count;
    }
    if (!count || count != c.nodes) return false;
    // At a drain reversal dQ/dV can jump inside a segment. Keep the
    // charge-based tests there. Trap already projects these endpoints
    // to suppress its alternating algebraic current recurrence.
    if (c.opt.method != TranMethod::Trap)
        for (const auto& d : c.devices)
            if ((d.model.level == 54 || d.model.uses_osdi()) &&
                fixed.root(d.pin[0]+1) != fixed.root(d.pin[2]+1)) return false;
    return true;
}

void SlopeCorners::terminal_projection(const Circuit& c) {
    auto& net = capacitive;
    for (const auto& d : c.devices) if (d.kind == Kind::V) {
        int j = d.branch;
        for (auto [k,sign] : {std::pair{d.pin[0],1.}, std::pair{d.pin[1],-1.}}) if (k >= 0) {
            net.matrix.push_back({j,k,sign});
            net.matrix.push_back({k,j,sign});
        }
        net.outputs.emplace_back(j,j);
        net.input(d,j,-1);
    }
    net.voltage_entries = net.matrix.size();
    net.rhs.resize(c.size());
    for (int i=0; i<c.nodes; ++i) net.balance.emplace_back(i,i);
}

void SlopeCorners::passive(const Circuit& c, vector<int>* mapping, bool stage_adjoint) {
    bool v = false, i = false, cap = false, ind = false, dependent = false;
    bool junction = false, compact = false, transconductance = false;
    for (const auto& d : c.devices) {
        switch (d.kind) {
        case Kind::E:
            if (stage_adjoint) return;
            dependent = true;
            break;
        case Kind::V: v |= d.source.wave != Wave::DC; break;
        case Kind::I: i |= d.source.wave != Wave::DC; break;
        case Kind::Physics:
            if (behavioral_voltage(d)) {
                if (stage_adjoint || !d.physics->current_inputs.empty()) return;
                if (d.physics_count && (mapping || std::ranges::any_of(
                        d.physics->model->build.target<BehaviorLaw>()->states,
                        &BehaviorLaw::State::differentiate))) return;
                // Voltage knots use one-sided branches when projecting
                // current. Phase and factor probes merely split trials.
                if (d.physics->model->build.target<BehaviorLaw>()->unlatched_condition) return;
                dependent = true;
                break;
            }
            if (nonlinear_coil(d)) { ind = i = true; break; }
            if (junction_diode(d)) {
                // With series resistance Vj is a free state. Check the
                // rank of transit-only branches in current_network.
                if (stage_adjoint || !junction_storage(d) || junction_resistance(d,c.opt.temp_c+273.15))
                    return;
                cap = junction = true;
                break;
            }
            if (!capacitor_device(d)) return;
            [[fallthrough]];
        case Kind::C:
            if (mapping && moving_storage(d)) return; // fixed capacitor probes only
            cap = true;
            v |= moving_storage(d);
            break;
        case Kind::L: ind = true; i |= moving_storage(d); break;
        case Kind::G: transconductance = true; break;
        case Kind::R: case Kind::D: case Kind::K: break;
        case Kind::NMOS: case Kind::PMOS:
#ifdef MIRCH_OSDI
            if (d.model.level == 107 && d.osdi_count == 4) { compact = true; break; }
#endif
            if (d.model.level == 54) { compact = true; break; }
            if (d.model.level != 1) return;
            cap |= d.model.cgs != 0 || d.model.cgd != 0;
            break;
        default: return; // dependent voltage constraints or nonlinear charge
        }
    }
    // The capacitive network does not stamp compact terminal charge.
    // A pure current ramp across windings needs only common-mode shifts
    // if voltage_jumps can prove every device stays within one island.
    if (compact && (v || !ind || !i || mapping || stage_adjoint ||
        std::any_of(c.devices.begin(),c.devices.end(),[](const Device& d) {
            return moving_storage(d) || nonlinear_coil(d) ||
                   (d.kind == Kind::I && d.source.wave != Wave::DC &&
                    d.source.wave != Wave::PWL && d.source.wave != Wave::Pulse);
        }))) return;
    // A voltage ramp through G can force an island current. The
    // passive projection is valid only when the G stays in one island.
    if (ind && (i || (v && transconductance)) &&
        (dependent || junction || !voltage_jumps(c))) return;
    if (mapping || junction || (cap && (v || dependent)))
        complete = capacitive.current_network(c,mapping,junction);
    else complete = true;
}

// Voltage differences across C and V are continuous. Multiplying the
// jump in KCL by the voltage jump leaves sum_R (delta V)^2/R = 0, so
// resistor voltages are continuous too. Thus delta i_V balances only
// C * delta v' + delta C' * v. Solve KCL on the C,V graph in *slopes*, removing one
// arbitrary common-mode slope per connected component.
bool SlopeCorners::Boundary::current_network(const Circuit& c, vector<int>* mapping, bool junction, bool external) {
    Islands graph(c.nodes);
    bool loop = false;
    if (!voltage_graph(c,graph,loop,junction,external,mapping)) return false;
    // TT alone can give a zero differential capacitance in reverse
    // bias. Its current is still determined if a path of independent
    // voltage sources fixes Vj'. In that case dQ/dV is a multiplier,
    // never a pivot needed to recover the slope.
    std::optional<Islands> drives;
    if (junction) {
        drives.emplace(c.nodes);
        for (const auto& d : c.devices) if (d.kind == Kind::V) drives->join(d);
    }
    auto prescribed = [&](const Device& d) {
        return drives && drives->root(d.pin[0]+1) == drives->root(d.pin[1]+1);
    };
    if (junction) for (const auto& d : c.devices)
        if (junction_diode(d) && !junction_depletion(d) && !prescribed(d)) return false;
    // A tree has no voltage-source current jump to project. Its capacitor
    // currents are still observable, so the meter needs the tree as well.
    if (!loop && !mapping) return true;
    auto& net = *this;
    int size = 0;
    vector<int> node(c.nodes+1,-1);
    for (int i=1; i<=c.nodes; ++i) if (graph.root(i) != i) node[i] = size++;
    capacitors(c, [&](int p, int n, double value, const Device* moving) {
        if (moving) net.moving.push_back({moving,node[p+1],node[n+1]});
        else stamp_pair(net.matrix,node[p+1],node[n+1],value);
    });
    for (auto& d : c.devices) {
        if (junction_diode(d)) {
            net.junctions.push_back({d.physics_start,d.branch,node[d.pin[0]+1],node[d.pin[1]+1],prescribed(d)});
            continue;
        }
        if (d.kind != Kind::V && (external || (d.kind != Kind::E && !voltage_law(d,mapping)))) continue;
        int a = node[d.pin[0]+1], b = node[d.pin[1]+1];
        int j = size++;
        for (auto [k,sign] : {std::pair{a,1.}, std::pair{b,-1.}}) if (k >= 0) {
            net.matrix.push_back({j,k,sign});
            net.matrix.push_back({k,j,sign});
        }
        net.outputs.emplace_back(j,d.branch);
        if (d.kind == Kind::E) {
            // Differentiate Vout = gain * Vcontrol. The control pins
            // take no current, hence no matching transposed stamps.
            int p = node[d.pin[2]+1], n = node[d.pin[3]+1];
            if (p >= 0) net.matrix.push_back({j,p,-d.value});
            if (n >= 0) net.matrix.push_back({j,n,d.value});
        } else if (behavioral_voltage(d)) {
            auto& law = net.laws.emplace_back(VoltageLaw{&d,j,{},BehaviorSlope(d)});
            const auto& pins = d.physics->resolved_pins;
            for (int i=2; i<d.physics->model->num_external_ports(); ++i)
                law.columns.push_back(node[pins[i]+1]);
        } else net.input(d,j,-1);
    }
    if (net.projects() || mapping)
        for (int i=1; i<=c.nodes; ++i)
            if (node[i] >= 0) net.balance.emplace_back(node[i],i-1);
    net.rhs.resize(size);
    if (mapping) *mapping = std::move(node);
    return true;
}

CapacitorCurrents::CapacitorCurrents(const Circuit& c, Stats* work)
    : slopes(c,&node), balance(DCBalance::currents(c)), stats(work) {
    if (c.prebias)
        throw Error("E_PROBE","Capacitor current needs the released clamp currents. "
                              "Use an explicit current ramp instead of prebias.");
    if (!slopes.supported())
        throw Error("E_PROBE","Instantaneous capacitor current needs a supported slope projection "
                    "with fixed or voltage-dependent capacitors. For net charge alone, use an integral without a current trace.");
}

CapacitorCurrents::~CapacitorCurrents() = default;

// For fixed RC with no prescribed voltage on a capacitive node,
// C v' = -F already has the whole current drive. Reuse the accepted
// meter's slope factor for the BDF trial, without advancing the source
// schedule. This must agree with observing the feed through a resistor.
void CapacitorCurrents::rc_trial(double t, const Vec& x, const Vec& f) {
    auto& net=slopes.capacitive;
    if (net.rhs.empty()) return;
    std::fill(net.rhs.begin(),net.rhs.end(),0.);
    for (auto [row,pin] : net.balance) net.rhs[row]=-f[pin];
    Stats temporary;
    net.solve_slopes(t,x,stats ? *stats : temporary);
}

void CapacitorCurrents::sample(const Circuit& c, const Vec& x, double begin, double t, bool jump) {
    auto& net = slopes.capacitive;
    std::fill(net.rhs.begin(),net.rhs.end(),0);
    // The arriving bias is DC. Given-state startup instead includes the
    // source slopes at t=0+. A right-limit callback can replace the bias.
    if (net.rhs.empty() || (t == 0 && !jump && !c.opt.given)) return;
    stamp_currents(c,x,t,system,balance.get());
    // Recover the same KCL used to advance charge. Reconstructing only
    // a binary64 drop can turn a charging current into a discharge.
    if (!contact_tail.empty()) for (const auto& d : c.devices)
        if (RcContact::eligible(d)) RcContact(d).correct(contact_tail,system.f);
    // F already contains the solved voltage-source currents, so the
    // extra unknowns here are *corrections* to those branch currents.
    for (auto [row,pin] : net.balance) net.rhs[row] = -system.f[pin];
    net.load_charge(system);
    net.remove_displacement(system.f);
    for (auto& drive : net.inputs) {
        const auto& s = drive.d->source;
        // Use the entire source segment, keeping its slope at the arriving
        // endpoint. Short accepted steps can lose the voltage difference.
        if (s.wave == Wave::Sin) drive.slope = jump || t == 0 ? s.sin_slope(t) : sine::arriving_slope(s,t);
        else if (drive.next <= begin) {
            double start = drive.next;
            drive.next = s.next(start);
            drive.slope = std::isfinite(drive.next) ?
                (s.at(drive.next,0)-s.at(start,0))/(drive.next-start) : 0;
        }
        if (drive.plus >= 0) net.rhs[drive.plus] += drive.slope;
        if (drive.minus >= 0) net.rhs[drive.minus] -= drive.slope;
    }
    Stats temporary;
    Stats& work = stats ? *stats : temporary;
    net.solve_slopes(t,x,work);
}

double CapacitorCurrents::current(const Device& d, const Vec& x) const {
    auto slope = [&](int pin) { return get(slopes.capacitive.rhs,node[pin+1]); };
    double capacitance = voltage_cap(d) ? incremental(d,x,0) : d.value;
    return capacitance*(slope(d.pin[0])-slope(d.pin[1]));
}

// Sum differentiated KCL over each R,C,V island. Internal currents
// cancel. An isolated L contributes a conductance 1/L. For coupled L
// keep the slope jumps as unknowns and impose delta V = L delta i'.
// A winding internal to one island can have nonzero delta i' even
// though its own voltage jump is zero. Do not invert L or drop it.
bool SlopeCorners::voltage_jumps(const Circuit& c) {
    Islands graph(c.nodes);
    for (auto& d : c.devices)
        if (d.kind == Kind::R || d.kind == Kind::V) graph.join(d);
    capacitors(c, [&](int a, int b, double, const Device*) { graph.join(a,b); });
#ifdef MIRCH_OSDI
    // D/G/S can translate together if the intrinsic charges constrain
    // their differences. DI and SI follow the island. The two contact
    // drops are local differences, so they must not translate.
    for (const auto& d : c.devices) if (d.model.level == 107) {
        graph.join(d.pin[0],d.pin[1]);
        graph.join(d.pin[0],d.pin[2]);
        for (int i=0; i<d.osdi_count; ++i)
            graph.join(osdi_local(d,i) ? -1 : d.pin[0],d.osdi_start+i);
        check_shift.push_back(&d);
    }
#endif
    // A common shift preserves every terminal difference inside an
    // island. Do not assume this for a device spanning two islands.
    for (auto& d : c.devices) {
        if (d.model.level == 107) continue; // body checked at each side of the jump
        int pins = d.kind == Kind::D ? 2 :
                   d.kind == Kind::NMOS || d.kind == Kind::PMOS || d.kind == Kind::G ? 4 : 0;
        for (int i = 1; i < pins; ++i)
            if (graph.root(d.pin[i]+1) != graph.root(d.pin[0]+1)) return false;
#ifdef MIRCH_BSIM4
        // All public pins already share one R,C,V component. The supported
        // quasi-static BSIM4 private nodes are electrical potentials and
        // follow the same shift, leaving every internal bias unchanged.
        for (int i=0; i<d.bsim_count; ++i) graph.join(d.pin[0],d.bsim_start+i);
#endif
    }
    if (!check_shift.empty()) {
        // Removing the body as an island edge must still leave each
        // island anchored through windings. Otherwise the trial matrix
        // is singular even though the full DAE can be well posed.
        auto connected = graph;
        for (const auto& d : c.devices) if (d.kind == Kind::L) connected.join(d);
        for (int i=1; i<=c.nodes; ++i) if (connected.root(i)) return false;
    }
    auto& net = inductive;
    vector<int> node(c.nodes+1,-1);
    for (int i=1; i<=c.nodes; ++i) {
        int p = graph.root(i);
        if (p == 0) continue;
        if (i == p) {
            node[p] = int(net.rhs.size());
            net.rhs.push_back(0);
        }
        node[i] = node[p];
        net.outputs.emplace_back(node[i],i-1);
    }
    // Only groups spanning an island boundary enter this solve.
    // In particular, perfectly coupled coils entirely inside an island
    // must not introduce an unrelated singular slope equation.
    vector<int> slope;
    if (std::any_of(c.devices.begin(),c.devices.end(),
                    [](const Device& d){return d.kind == Kind::K && d.value;})) {
        Islands groups(int(c.devices.size()));
        for (const auto& d : c.devices) if (d.kind == Kind::K && d.value)
            groups.join(d.windings[0],d.windings[1]);
        vector<bool> spans(c.devices.size()+1);
        for (size_t i=0; i<c.devices.size(); ++i) {
            const auto& d = c.devices[i];
            if (d.kind == Kind::L && node[d.pin[0]+1] != node[d.pin[1]+1])
                spans[groups.root(int(i)+1)] = true;
        }
        slope.resize(c.size(),-1);
        for (const auto& d : c.devices) if (d.kind == Kind::K && d.value) {
            if (!spans[groups.root(d.windings[0]+1)]) continue;
            for (int i : d.windings) {
                const auto& winding = c.devices[i];
                if (slope[winding.branch] >= 0) continue;
                int j = slope[winding.branch] = int(net.rhs.size());
                net.rhs.push_back(0);
                net.matrix.push_back({j,j,-winding.value});
                net.balance.emplace_back(j,winding.branch);
                int a = node[winding.pin[0]+1], b = node[winding.pin[1]+1];
                if (a == b) continue;
                for (auto [k,sign] : {std::pair{a,1.}, std::pair{b,-1.}}) if (k >= 0) {
                    net.matrix.push_back({j,k,sign});
                    net.matrix.push_back({k,j,sign});
                }
            }
            int i = slope[c.devices[d.windings[0]].branch], j = slope[c.devices[d.windings[1]].branch];
            double m = mutual_inductance(c,d);
            net.matrix.push_back({i,j,-m});
            net.matrix.push_back({j,i,-m});
        }
    }
    for (auto& d : c.devices) {
        int a = node[d.pin[0]+1], b = node[d.pin[1]+1];
        if (a == b) continue;
        if (d.kind == Kind::L || nonlinear_coil(d)) {
            if (!slope.empty() && slope[d.branch] >= 0) continue;
            if (driven_storage(d) || nonlinear_coil(d)) net.moving.push_back({&d,a,b});
            else {
                stamp_pair(net.matrix,a,b,1/d.value);
                net.coils.push_back({&d,a,b});
            }
        }
        if (d.kind == Kind::I) net.input(d,b,a);
    }
    // A body path can become active between corners. Always retain
    // the original, fully stamped stage KCL on a conditional cutset.
    if (check_shift.empty() && !net.inputs.empty() && !net.sinusoidal)
        currents.prepare(c,graph.groups(),net.inputs);
    return true;
}

bool SlopeCorners::Boundary::update(const Circuit& circuit, double t, bool given, Vec& x, Stats& stats) {
    if (inputs.empty() && moving.empty() && laws.empty()) return false;
    std::fill(rhs.begin(),rhs.end(),0);
    bool moved = !given && t == 0 && !laws.empty();
    for (auto& input : inputs) {
        double change = input.change(t);
        // Given-state initialization already accounts for the rising slope.
        if ((given && t == 0) || change == 0) continue;
        moved = true;
        if (input.plus >= 0) rhs[input.plus] += change;
        if (input.minus >= 0) rhs[input.minus] -= change;
    }
    for (auto& [d,a,b,next,rate] : moving) {
        if (nonlinear_coil(*d) || voltage_cap(*d)) continue;
        // Smooth motion contributes a jump only from the DC state to t=0+.
        if (driven_storage(*d)) {
            if (next != t) continue;
            next = d->source.wave == Wave::Tone ? infinity : d->source.next(t);
        }
        const double old = rate;
        rate = storage_rate(*d,t);
        if ((given && t == 0) || rate == old) continue;
        moved = true;
        double change = (rate-old) * (d->kind == Kind::L ? x[d->branch]/storage(*d,t) :
                                       get(x,d->pin[1])-get(x,d->pin[0]));
        if (a >= 0) rhs[a] += change;
        if (b >= 0) rhs[b] -= change;
    }
    if (!moved) return false;
    if (voltage_entries || !junctions.empty()) {
        System sys;
        stamp(circuit,x,t,sys);
        load_charge(sys);
    }
    return solve(t,x,stats);
}

// Replace the charge Jacobian at every projected stage or slope jump.
// For a junction's private row the only storage term is dQ/dVj.
void SlopeCorners::Boundary::load_charge(const System& sys) {
    if (voltage_entries) {
        matrix.resize(voltage_entries);
        for_each_dq(sys,[&](int i,int j,double v) { matrix.push_back({i,j,v}); });
    }
    if (junctions.empty()) return;
    capacitance.assign(sys.f.size(),0.);
    if (sys.csc && sys.csc->pattern) {
        for (auto j : junctions) {
            int slot = sys.csc->pattern->find_slot(j.row,j.row);
            if (slot >= 0) capacitance[j.row] = sys.csc->dq_val[slot];
        }
    } else {
        for (auto e : sys.dq) if (e.row == e.col) capacitance[e.row] += e.value;
    }
    for (auto j : junctions) {
        double slope = capacitance[j.row];
        if (!std::isfinite(slope) || (!j.prescribed && !(slope > 0)))
            throw Error("E_STORAGE","Expected finite junction capacitance, positive on free storage nodes.");
    }
}

// External KCL already contains Iterminal. Adding the internal equation
// Fvj = Iconduction - Iterminal leaves just the static part. The slope
// system supplies the replacement displacement current C(Vj) * Vj'.
void SlopeCorners::Boundary::remove_displacement(const Vec& f) {
    for (auto j : junctions) {
        if (j.plus >= 0) rhs[j.plus] -= f[j.row];
        if (j.minus >= 0) rhs[j.minus] += f[j.row];
    }
}

void SlopeCorners::Boundary::solve_slopes(double t, const Vec& x, Stats& stats, bool jump) {
    if (factored) linear.resolve(rhs,stats);
    else {
        // A failed stamp or factorization may be followed by a shorter
        // trial. Always restore the static problem, retaining capacity.
        struct Restore {
            Entries& matrix;
            size_t size;
            ~Restore() { matrix.resize(size); }
        } restore{matrix,matrix.size()};
        for (const auto& [d,a,b,next,rate] : moving) {
            double value = incremental(*d,x,t);
            stamp_pair(matrix,a,b,capacitor_device(*d) ? value : 1/value);
        }
        for (auto j : junctions) stamp_pair(matrix,j.plus,j.minus,capacitance[j.row]);
        // Vout' - sum(dB/dV * V') = dB/dt. Across a source corner
        // the explicit time partial cancels except on release from DC.
        for (auto& [d,row,columns,slope] : laws) {
            slope.evaluate(*d,x,t);
            if (!jump || t == 0) {
                rhs[row] += slope.value[slope.clock];
                if (d->physics_count) {
                    const auto& states = d->physics->model->build.target<BehaviorLaw>()->states;
                    for (size_t i=0; i<states.size(); ++i)
                        rhs[row] += slope.value[slope.partial[columns.size()+i]] * slope.value[states[i].input];
                }
            }
            for (size_t i=0; i<columns.size(); ++i) if (columns[i] >= 0)
                matrix.push_back({row,columns[i],-slope.value[slope.partial[i]]});
        }
        try {
            linear.solve(matrix,rhs,stats);
        } catch (const Error& e) {
            if (!affine || e.code != "E_SINGULAR") throw;
            throw Error(e.code, "Singular differentiated storage constraints. Check for an ideal "
                        "controlled path requiring a second derivative or coupled algebraic jumps. " +
                        string(e.what()));
        }
        factored = !voltage_entries && moving.empty() && junctions.empty() && laws.empty();
    }
}

bool SlopeCorners::Boundary::solve(double t, Vec& x, Stats& stats, const Vec* f) {
    solve_slopes(t,x,stats,!f);
    bool changed = false;
    for (auto [from,to] : outputs) if (rhs[from] != 0) {
        x[to] += rhs[from];
        changed = true;
    }
    for (auto j : junctions) {
        // At a corner solve only for the jump. Conduction is continuous.
        double change = capacitance[j.row]*(get(rhs,j.plus)-get(rhs,j.minus));
        if (f) change += (*f)[j.row];
        x[j.branch] += change;
        changed |= change != 0;
    }
    return changed;
}

// An SDIRK stage current is a weighted difference of charges, not the
// instantaneous derivative. Even a quadratic Q(t) gives O(h) error in i_V.
// Recover only algebraic coordinates, holding every capacitor voltage and
// inductor current fixed. The linear systems are the same as at corners.
void SlopeCorners::Boundary::project(double t, Vec& x, const Vec& f, Stats& stats, bool homogeneous) {
    if (!projects()) return;
    std::fill(rhs.begin(),rhs.end(),0);
    auto add = [&](int p, int n, double value) {
        if (p >= 0) rhs[p] += value;
        if (n >= 0) rhs[n] -= value;
    };
    // For capacitive loops the old branch current is in f. For coupled
    // windings this imposes delta V - L i' = -V in the projection.
    for (auto [row,node] : balance) rhs[row] = -f[node];
    remove_displacement(f);
    if (!homogeneous) for (const auto& drive : inputs) {
        const auto& s = drive.d->source;
        add(drive.plus,drive.minus,s.wave == Wave::Sin ? sine::arriving_slope(s,t) : drive.slope);
    }
    // Across an inductive cutset, sum i' = (v-L'i)/L with the source
    // derivatives, and solve for the missing common-mode voltage shifts.
    for (auto [d,a,b] : coils) add(a,b,-f[d->branch]/d->value);
    for (const auto& [d,a,b,next,rate] : moving) {
        double s = d->source.wave == Wave::Sin ? sine::arriving_slope(d->source,t) :
                   d->source.wave == Wave::Tone ? storage_rate(*d,t) : rate;
        if (!capacitor_device(*d))
            add(a,b,(s*x[d->branch]-f[d->branch])/incremental(*d,x,t));
        else
            add(a,b,-s*(get(x,d->pin[0])-get(x,d->pin[1])));
    }
    solve(t,x,stats,&f);
}

// Compare the algebraic voltage on the same flux-rate manifold for both
// candidates. The derivative of Φ changes with winding current, so a
// homogeneous projection at dx would use the wrong incremental L.
void SlopeCorners::project_voltage_error(double t, const Vec& x, const System& sys,
                                        Vec& dx, Vec& df, Stats& stats) {
    if (coupled) {
        capacitive.project(t,dx,df,stats,true);
        return;
    }
    if (inductive.moving.empty()) {
        inductive.project(t,dx,df,stats,true);
        return;
    }
    Vec trial = x;
    for (int i=0; i<circuit.size(); ++i) {
        trial[i] += dx[i];
        df[i] += sys.f[i];
    }
    inductive.project(t,trial,df,stats);
    for (auto [from,to] : inductive.outputs) dx[to] += inductive.rhs[from];
}

void SlopeCorners::project(double t, Vec& x, const System& sys, Stats& stats, const Vec* stage_f) {
    const Vec& f = stage_f ? *stage_f : sys.f;
    capacitive.load_charge(sys);
    capacitive.project(t,x,f,stats);
    inductive.project(t,x,f,stats);
}

// A driven restart already includes the preceding period's arriving
// currents and voltages. Reconstruct their departing values absolutely
// so a sinusoidal slope contributes exactly once per period.
bool SlopeCorners::restart_outputs(Vec& x, Stats& stats) {
    auto& net = capacitive;
    System sys;
    stamp(circuit,x,0,sys);
    std::fill(net.rhs.begin(),net.rhs.end(),0);
    for (auto [row,node] : net.balance) net.rhs[row] = -sys.f[node];
    for (auto& drive : net.inputs) {
        double slope = drive.change(0);
        if (drive.plus >= 0) net.rhs[drive.plus] += slope;
        if (drive.minus >= 0) net.rhs[drive.minus] -= slope;
    }
    return net.solve(0,x,stats,&sys.f);
}

// At fixed drive, perturbing the shooting state changes F and leaves
// prescribed source slopes and the projection matrix unchanged.
void SlopeCorners::project_tangents(const System& sys, vector<Vec>& columns, Stats& stats) {
    if (!projects() || !replayable()) return;
    Vec df(circuit.size());
    for (auto& dx : columns) {
        std::fill(df.begin(),df.end(),0);
        for (auto [i,j,g] : sys.df) df[i] += g*dx[j];
        capacitive.project(0,dx,df,stats,true);
    }
}

// Reverse replay needs a unique slope at each interior sample. Even
// equal ramp-cap endpoints can acquire a time-dependent partial.
bool SlopeCorners::can_pull_back_outputs() const {
    if (adjoint) return true;
    return isolated_currents() && projects() && !given &&
           std::none_of(circuit.devices.begin(),circuit.devices.end(),[](const Device& d) {
               return ramp_cap(d) || (d.kind == Kind::V && d.source.wave != Wave::DC &&
                      (d.source.wave != Wave::Sin || sine::delay(d.source.args) != 0));
           });
}

// Reverse the instantaneous projection. A stored state x gives the
// observed y = x + S delta. The projection matrix acts on [v', delta].
// Its balance rows impose F(y) + C v' = 0, the remaining rows impose
// N' (G v' - b') = 0. Pull S' w back through the transpose. This gives
// -lambda' (G dx + dF(y) + dC v') - mu' dG v' in addition to w' dx.
// DC parameters have zero time derivative. SIN slopes are prescribed.
bool SlopeCorners::output_pullback(int positive, int negative, double weight,
                                   const System& sys, double t, Vec& adj, Vec& lambda,
                                   Vec& slope, Vec& differentiated, Stats& stats) {
    auto& net = capacitive;
    std::fill(net.rhs.begin(),net.rhs.end(),0);
    for (auto [row,i] : net.outputs) {
        if (i == positive) net.rhs[row] += weight;
        if (i == negative) net.rhs[row] -= weight;
    }
    if (std::none_of(net.rhs.begin(),net.rhs.end(),[](double v) { return v != 0; }))
        return false;
    if (adjoint) {
        if (!adjoint->factored) {
            Entries transpose;
            for (auto [i,j,v] : net.matrix) transpose.push_back({j,i,v});
            adjoint->transpose.solve(transpose,net.rhs,stats);
            adjoint->factored = true;
        } else adjoint->transpose.resolve(net.rhs,stats);
        differentiated.resize(circuit.size());
        for (int i=0; i<circuit.size(); ++i)
            differentiated[i] = get(net.rhs,adjoint->root[i]);
    } else {
        // The smaller fixed C,V system is symmetric.
        net.solve_slopes(t,{},stats);
    }
    lambda.assign(circuit.size(),0);
    for (auto [r,n] : net.balance) lambda[n] = net.rhs[r];
    if (positive >= 0) adj[positive] += weight;
    if (negative >= 0) adj[negative] -= weight;
    for (auto [r,j,g] : sys.df) adj[j] -= lambda[r]*g;
    // Corrected branch currents never enter a control or carry charge.
    // The explicit branch term cancels exactly in the transpose solve.
    for (auto [r,k] : net.outputs) if (k >= circuit.nodes) adj[k] = 0;

    // Reconstruct v' for storage and controlled-gain partials. The
    // endpoint may already be projected, which changes only delta.
    std::fill(net.rhs.begin(),net.rhs.end(),0);
    for (auto [r,n] : net.balance) net.rhs[r] = -sys.f[n];
    for (const auto& input : net.inputs) {
        double rate = input.d->source.sin_slope(t);
        if (input.plus >= 0) net.rhs[input.plus] += rate;
        if (input.minus >= 0) net.rhs[input.minus] -= rate;
    }
    net.solve_slopes(t,{},stats);
    if (adjoint) {
        slope = net.rhs;
        for (auto [r,k] : net.outputs) slope[r] = 0;
    } else {
        slope.assign(circuit.size(),0);
        for (auto [r,n] : net.balance) slope[n] = net.rhs[r];
    }
    return true;
}

// When the projection is unavailable, a capacitor with one free terminal
// still has its current fixed by ordinary KCL there. A path through
// R,C,V also rules out an inductor spanning an ideal current cutset.
void check_open_motion(const Circuit& c) {
    vector<int> constraints(c.nodes);
    Islands shunts(c.nodes);
    // A voltage-law output can also carry the winding current. Close
    // its path only if its controls are constrained independently of
    // the resistors. A unity-gain follower sensing the winding itself
    // can otherwise cancel the apparent resistive return.
    bool loop = false;
    voltage_graph(c,shunts,loop);
    for (const auto& d : c.devices) {
        if (d.kind == Kind::R) shunts.join(d);
        if (d.kind == Kind::R || d.kind == Kind::I || d.kind == Kind::L ||
            d.kind == Kind::G || d.kind == Kind::D) continue;
        for (int i : d.pin) if (i >= 0) ++constraints[i];
    }
    for (const auto& d : c.devices) if (moving_storage(d) || nonlinear_coil(d)) {
        int a = d.pin[0], b = d.pin[1];
        if (a == b) continue;
        if (d.kind == Kind::L || nonlinear_coil(d)) {
            if (shunts.root(a+1) == shunts.root(b+1)) continue;
        } else if ((a >= 0 && constraints[a] == 1) || (b >= 0 && constraints[b] == 1)) continue;
        throw Error("E_STORAGE", d.name +
            " may require an algebraic current or voltage projection unsupported with these device laws.");
    }
}

bool SlopeCorners::update(double t, Vec& x, Stats& stats) {
    if (cutset) return cutset->update(t,x,stats);
#ifdef MIRCH_OSDI
    if (conditional()) {
        Vec trial(x);
        if (!inductive.update(circuit,t,given,trial,stats)) return false;
        for (auto d : check_shift)
            if (!cmg107_shift(*d,x,trial)) return false;
        x.swap(trial);
        return true;
    }
#endif
    bool i = capacitive.update(circuit,t,given,x,stats);
    bool v = inductive.update(circuit,t,given,x,stats);
    return i || v;
}
} // namespace mirch
