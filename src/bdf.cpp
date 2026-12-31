// Variable-step BDF on terminal charge, developed in lab/bdf.
#include "bdf.hpp"
#include "rectifier.hpp"
#include "step_budget.hpp"
#include "winding_kcl.hpp"
#include "driven_overdrive.hpp"
#include "commutation.hpp"
#include "behavior_events.hpp"
#include "switches.hpp"
#include "bipolar.hpp"
#include "compiled_plan.hpp"
#include "stack_charge.hpp"
#include "profile.hpp"
#include "level1_bias.hpp"
#include "junction_diode.hpp"
#include "prebias.hpp"
#include "prescribed_bridge.hpp"
#include "power.hpp"
#include "mos_steps.hpp"
#include "corner.hpp"
#include "driven_capacitor.hpp"
#include "coil.hpp"
#include "dc.hpp"
#include "dc_balance.hpp"
#include "device_plan.hpp"
#include "bsim_stall.hpp"
#include "differential_charge.hpp"
#include "wide_float.hpp"
#include "magnetics.hpp"
#include "meter.hpp"
#include "nodal_linear.hpp"
#include "node_groups.hpp"
#include "regeneration.hpp"
#include "sine.hpp"
#include "transient_feedback.hpp"
#include "contact_scale.hpp"
#include "rc_contact.hpp"
#include "feedback_graph.hpp"
#include "bias_hold.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <iomanip>
#include <map>
#include <numbers>
#include <optional>
#include <sstream>

namespace mirch {

// For a source-referenced gate, admit one series gate resistor
// between each pulse and its insulated gate. The pulse must still
// reference that channel's source. Keep gate capacitance and the
// complete RLC network in both the circuit and the defect tests.
static bool package_drives(const Circuit& c, std::map<std::pair<int,int>,bool>& floating,
                           const vector<bool>& pulse) {
    vector<int> lead(c.nodes,-1), count(c.nodes);
    for (const auto& d : c.devices) {
        auto [p,n,u,v]=d.pin;
        if (d.kind==Kind::C || d.kind==Kind::K) continue;
        if (d.kind==Kind::NMOS || d.kind==Kind::PMOS) {
            for (int pin : {p,u,v}) if (pin>=0) ++count[pin];
        } else {
            for (int pin : {p,n}) if (pin>=0) ++count[pin];
            if (d.kind==Kind::R && p>=0 && n>=0) {
                lead[p]=n;
                lead[n]=p;
            }
        }
    }
    for (const auto& d : c.devices) if (d.kind==Kind::NMOS || d.kind==Kind::PMOS) {
        int gate=d.pin[1], source=d.pin[2];
        if (gate<0 || count[gate]!=1 || lead[gate]<0 || count[lead[gate]]!=2) return false;
        if (source<0 && pulse[lead[gate]]) continue;
        auto drive=floating.find(std::minmax(lead[gate],source));
        if (drive==floating.end()) return false;
        drive->second=true;
    }
    return true;
}

// Forced, dissipative converters with stored junction charge can ring
// for hundreds of cycles between edges. Require an independent pulse
// on every gate. A high-side driver can prescribe Vgs directly instead
// of prescribing the gate potential relative to ground.
bool pulsed_mos_rectifier(const Circuit& c, bool dispatch) {
    // Use ordinary projected BDF after an .ic release or with sinusoidal
    // back EMF. Keep the corrected fifth-order stencil restricted to the
    // original DC-started, pulse-only converters.
    if ((c.prebias && !(dispatch && c.prebias.release_at_zero)) || c.opt.given || c.opt.rtol>1e-4)
        return false;
    bool sine=false, contacted=true, compact=false, grounded=true;
    bool coupled=false, storage=false, load=false, diode=false, channel=false;
    vector<bool> pulse(c.nodes);
    std::map<std::pair<int,int>,bool> floating;
    for (const auto& d : c.devices) {
        if (junction_diode(d)) {
            diode |= junction_storage(d);
            if (junction_storage(d) && !(junction_resistance(d,c.opt.temp_c+273.15)>0)) contacted=false;
            continue;
        }
        if (d.physics) return false;
        switch (d.kind) {
        case Kind::K: coupled=true; break;
        case Kind::C: storage |= d.value>0; break;
        case Kind::R:
            if (d.value<=0) return false;
            load=true;
            break;
        case Kind::L: case Kind::D: break;
        case Kind::NMOS: case Kind::PMOS:
            if (d.model.level==54) compact=true;
            else if (d.model.level!=1 || (d.model.gamma && d.pin[3]!=d.pin[2])) return false;
            grounded &= d.pin[2]<0 && d.pin[3]<0;
            channel=true;
            break;
        case Kind::V:
            if (d.source.wave==Wave::DC) continue;
            if (dispatch && d.source.wave==Wave::Sin && !sine::delay(d.source.args)) {
                sine=true;
                continue;
            }
            if (d.source.wave!=Wave::Pulse) return false;
            if (std::min(d.pin[0],d.pin[1])>=0) {
                floating[std::minmax(d.pin[0],d.pin[1])]=false;
                continue;
            }
            if (int gate=std::max(d.pin[0],d.pin[1]); gate>=0) pulse[gate]=true;
            continue;
        default: return false;
        }
        if (d.source.wave!=Wave::DC) return false;
    }
    // Without an external capacitor, the contacted junctions provide
    // the only electric storage in a pulse-driven winding bridge.
    if ((!storage && !sine) || !load || !channel) return false;
    // The uncharged bridge needs the gate-driven restart at cutoff,
    // but does not use the junction-charge controller.
    if (!diode && !(dispatch && coupled && !compact && !sine && !c.prebias &&
                    grounded && DrivenOverdrive(c).bare_rectifier())) return false;
    if ((c.prebias || sine) && !contacted) return false;
    // A grounded pulse can drive a grounded-source switch with or
    // without winding coupling. Include BSIM4 with its body tied to
    // the source. Retain compact charge and the gate lead in Newton
    // and the defect tests, even when the driver is ideal.
    bool grounded_drive=grounded && floating.empty() && !sine && !c.prebias && contacted;
    if (compact && !grounded_drive) return false;
    if (grounded_drive) {
        bool direct=true;
        for (const auto& d : c.devices) if (d.kind==Kind::NMOS || d.kind==Kind::PMOS)
            direct &= d.pin[1]>=0 && pulse[d.pin[1]];
        if (!direct && (!compact || !package_drives(c,floating,pulse))) return false;
    } else if (!coupled && !sine) {
        if (dispatch || std::any_of(pulse.begin(),pulse.end(),[](bool value){return value;}) ||
            !package_drives(c,floating,pulse)) return false;
    } else for (const auto& d : c.devices) if (d.kind==Kind::NMOS || d.kind==Kind::PMOS) {
        const int gate=d.pin[1];
        if (gate<0) return false;
        auto drive=floating.find(std::minmax(gate,d.pin[2]));
        if (drive!=floating.end()) drive->second=true;
        else if (!pulse[gate]) return false;
    }
    // A pulse across another pair can be a winding excitation or part
    // of a feedback loop. Check all floating drives in either orientation.
    for (const auto& drive : floating) if (!drive.second) return false;
    return !coupled || validate_couplings(c);
}

// A continuous voltage controller can drive an insulated gate from a
// carrier and measured capacitor voltages. Its signal path must be
// acyclic up to the electrical storage. This excludes regenerative
// comparators, source currents and one-sided displacement currents.
bool pwm_rectifier(const Circuit& c) {
    if (c.prebias || c.opt.given || c.opt.rtol>1e-4) return false;
    if (std::none_of(c.devices.begin(),c.devices.end(),
                     [](const Device& d) { return d.physics && d.physics->behavior; })) return false;
    // An acyclic chain driven only by affine voltage segments also
    // admits the existing continuous-knot locator. With no gate load,
    // crossing a knot changes no gate displacement current. Keep clock
    // laws and SIN-driven winding filters on their own projection paths.
    if (sdirk::prescribed_bridge(c) && std::all_of(c.devices.begin(),c.devices.end(),[](const Device& d) {
            return (!d.physics || !d.physics->reads_time) &&
                (d.source.wave==Wave::DC || d.source.wave==Wave::Pulse || d.source.wave==Wave::PWL);
        })) return true;
    bool coupled=false, load=false, storage=false, diode=false, channel=false;
    bool winding=false, overlap=false, knots=false;
    vector<bool> input(c.nodes), pulse(c.nodes), connected(c.nodes), gate(c.nodes);
    vector<const Device*> driven(c.nodes), laws;
    for (const auto& d : c.devices) {
        auto [a,b,u,v]=d.pin;
        if (d.kind!=Kind::V && d.source.wave!=Wave::DC) return false;
        if (d.physics && d.physics->behavior) {
            const auto& data=*d.physics;
            auto law=data.model->build.target<BehaviorLaw>();
            if (!law || d.branch<0 || a<0 || data.reads_time ||
                !data.current_inputs.empty() || law->dynamic_condition || law->unlatched_condition)
                return false;
            for (const auto& state : law->states) if (state.differentiate) return false;
            for (const auto& g : law->boundaries)
                if (g.surface!=BehaviorLaw::Surface::Knot) return false;
            if (driven[a]) return false;
            if (b>=0) connected[b]=true;
            knots |= !law->boundaries.empty();
            driven[a]=&d;
            laws.push_back(&d);
            continue;
        }
        if (junction_diode(d)) {
            if (junction_storage(d)) {
                if (!(junction_resistance(d,c.opt.temp_c+273.15)>0)) return false;
                diode=true;
            }
        } else {
            if (d.physics) return false;
            switch (d.kind) {
            case Kind::K: coupled=true; break;
            case Kind::L: winding=true; break;
            case Kind::D: break;
            case Kind::R:
                if (d.value<=0) return false;
                load=true;
                break;
            case Kind::C:
                if (d.value>0 && (a<0)!=(b<0)) {
                    input[std::max(a,b)]=true;
                    storage=true;
                }
                break;
            case Kind::V:
                if ((a<0)==(b<0)) return false;
                input[std::max(a,b)]=true;
                if (d.source.wave==Wave::Pulse) pulse[std::max(a,b)]=true;
                else if (d.source.wave!=Wave::DC) return false;
                break;
            case Kind::NMOS: case Kind::PMOS:
                if (d.model.level!=1 || b<0 || v!=u) return false;
                channel=gate[b]=true;
                overlap |= d.model.cgs || d.model.cgd;
                b=u; // only the channel terminals load a controller output
                break;
            default: return false;
            }
        }
        for (int i : {a,b}) if (i>=0) connected[i]=true;
    }
    if (!storage || !load || !diode || !channel || laws.empty()) return false;
    // A continuous knee can change the displacement current instantly
    // whether it occurs upstream or directly in a Vgs law. Only use
    // the voltage path if the driver current is neither sensed nor metered.
    if (coupled ? overlap : (!winding || !overlap || !knots)) return false;
    if (overlap) for (const auto& q : c.queries)
        if (q.current || q.power || q.device_current>=0) return false;
    for (int i=0; i<c.nodes; ++i) if (driven[i]) {
        if (connected[i]) return false;
        if (driven[i]->pin[1]>=0 && (!overlap || !gate[i])) return false;
    }
    // Topological sort of the unloaded signal paths. An independent
    // carrier must reach every gate through these paths.
    vector<vector<int>> users(c.nodes);
    vector<int> degree(c.nodes), ready;
    for (const auto* d : laws) {
        int out=d->pin[0];
        auto& data=*d->physics;
        for (int j=2; j<data.model->num_external_ports(); ++j) {
            int i=data.resolved_pins[j];
            if (i<0) continue;
            if (driven[i]) {
                if (driven[i]->pin[1]>=0) return false;
                ++degree[out];
                users[i].push_back(out);
            } else if (!input[i]) return false;
            else if (pulse[i]) pulse[out]=true;
        }
        if (!degree[out]) ready.push_back(out);
    }
    for (size_t k=0; k<ready.size(); ++k) {
        int i=ready[k];
        for (int j : users[i]) {
            if (pulse[i]) pulse[j]=true;
            if (!--degree[j]) ready.push_back(j);
        }
    }
    if (ready.size()!=laws.size()) return false;
    for (const auto& d : c.devices) if (d.kind==Kind::NMOS || d.kind==Kind::PMOS) {
        const auto* drive=driven[d.pin[1]];
        if (!drive || !pulse[d.pin[1]]) return false;
        if (overlap && (drive->pin[1]!=d.pin[2] || drive->physics_count)) return false;
    }
    return !coupled || validate_couplings(c);
}

namespace {
// A source derivative can enter an algebraic unknown through a loop
// of voltage sources and charge storage or a cut of current sources
// and inductors. Prove both absent before skipping the repeated h→0
// projection. Leave startup, Newton, LTE and endpoint KCL unchanged.
bool regular_passive(const Circuit& c, bool gates = false) {
    NodeGroups cv(c.nodes+1), paths(c.nodes+1);
    for (const auto& d : c.devices) {
        bool path = false;
        if (junction_diode(d)) {
            // Positive contact resistance isolates private charge from
            // the voltage graph. With Vj held, the incremental path is
            // Rs alone. Do not rely on reverse conduction for grounding.
            if (!(junction_resistance(d,c.opt.temp_c+273.15)>0)) return false;
            path = junction_depletion(d);
            // The private junction coordinate is already a storage
            // voltage, not another floating external terminal.
            if (d.physics_start>=0 && d.physics_start<c.nodes) paths.join(0,d.physics_start+1);
        } else {
            // In driven_channels each insulated gate is an unloaded
            // voltage leaf. Ignore the channel as a grounding path:
            // the same proof must hold even in complete cutoff.
            if (gates && (d.kind==Kind::NMOS || d.kind==Kind::PMOS)) continue;
            if (gates && d.physics && d.physics->behavior) {
                paths.join(d.pin[0]+1,d.pin[1]+1);
                continue;
            }
            // A monotone flux law places the storage on its own
            // current row just like fixed L. It cannot ground a node.
            if (!gates && inductive_core(d)) continue;
            if (d.physics) return false;
            switch (d.kind) {
            case Kind::C:
                if (d.value<0) return false;
                if (d.value>0) {
                    cv.join(d.pin[0]+1,d.pin[1]+1);
                    path = true;
                }
                break;
            case Kind::R:
                if (!(d.value>0)) return false;
                path = true;
                break;
            case Kind::V: path = true; break;
            case Kind::I: case Kind::K: case Kind::D: break;
            case Kind::L: if (!(d.value>0)) return false; break;
            default: return false;
            }
        }
        if (path) paths.join(d.pin[0]+1,d.pin[1]+1);
    }
    for (const auto& d : c.devices)
        if (d.kind==Kind::V && !cv.join(d.pin[0]+1,d.pin[1]+1)) return false;
    for (int i=1; i<=c.nodes; ++i) if (paths.find(i)!=0) return false;
    return validate_couplings(c);
}

} // namespace

// A smooth controller of independent voltages prescribes Vgs directly.
// Eliminating an unloaded gate leaves a monotone two-terminal channel,
// even on reversal. No source derivative enters its current. Keep the
// capacitive-loop and winding-cut checks for the remaining network.
bool driven_channels(const Circuit& c) {
    if (c.prebias || c.opt.given || c.opt.rtol>1e-4 ||
        std::none_of(c.devices.begin(),c.devices.end(),[](const Device& d) {
            return d.physics && d.physics->behavior;
        })) return false;
    vector<int> reference(c.nodes,-2);
    vector<bool> prescribed(c.nodes), varying(c.nodes), connected(c.nodes), gate(c.nodes);
    bool driven=false, winding=false, storage=false;
    for (const auto& d : c.devices) {
        auto [a,b,u,v]=d.pin;
        if (d.physics && d.physics->behavior) {
            const auto& data=*d.physics;
            auto law=data.model->build.target<BehaviorLaw>();
            if (!law || d.branch<0 || a<0 || reference[a]!=-2 || data.reads_time ||
                data.guarded || law->dynamic_condition || law->unlatched_condition ||
                !data.current_inputs.empty() || !law->states.empty()) return false;
            reference[a]=b;
            if (b>=0) connected[b]=true;
            continue;
        }
        if (d.kind==Kind::NMOS || d.kind==Kind::PMOS) {
            if (b<0 || d.physics || d.model.level!=1 || d.model.gamma ||
                d.model.cgs || d.model.cgd) return false;
            gate[b]=true;
            b=u;
        } else if (d.kind==Kind::V) {
            if ((a<0)==(b<0)) return false;
            if (d.source.wave!=Wave::DC && d.source.wave!=Wave::Sin &&
                d.source.wave!=Wave::Pulse && d.source.wave!=Wave::PWL) return false;
            prescribed[std::max(a,b)]=true;
            varying[std::max(a,b)]=d.source.wave!=Wave::DC;
        } else if (d.source.wave!=Wave::DC) return false;
        winding |= d.kind==Kind::L;
        storage |= d.kind==Kind::C && d.value>0;
        for (int i : {a,b}) if (i>=0) connected[i]=true;
    }
    if (!winding || !storage) return false;
    for (const auto& d : c.devices) {
        if ((d.kind==Kind::NMOS || d.kind==Kind::PMOS) && reference[d.pin[1]]!=d.pin[2])
            return false;
        if (d.physics && d.physics->behavior) {
            int out=d.pin[0];
            if (connected[out] || !gate[out]) return false;
            auto& data=*d.physics;
            for (int j=2; j<data.model->num_external_ports(); ++j) {
                int i=data.resolved_pins[j];
                if (i<0) continue;
                if (!prescribed[i]) return false;
                driven |= varying[i];
            }
        }
    }
    return driven && regular_passive(c,true);
}

namespace {
constexpr double eps = std::numeric_limits<double>::epsilon();

string number(double x) {
    std::ostringstream out;
    out << std::setprecision(17) << x;
    return out.str();
}

struct Port { double current, charge; };
struct MosState {
    MosPoint point;
    MosPoint::Pins rate{};
    double current(int k) const { return point.f[k]+rate[k]; }
};
struct Point {
    double t;
    Vec x, q, tail;
    vector<Port> ports;
    Vec flow;
    vector<MosState> mos;
    Vec charge_correction{};
};

// Time nodes relative to the proposed endpoint, in units of the new h.
// D is the derivative of the degree-k interpolant. P extrapolates k+1
// already accepted points. Use differences to suppress DC cancellation.
struct Formula {
    int k, terms; // interpolation order and derivative history length
    double h, alpha = 0, local;
    double r[6]{}, d[6]{}, pred[6]{};

    bool trapezoid;

    Formula(double end, const std::deque<Point>& past, bool trap, bool corrected, bool mos_converter)
        : trapezoid(trap && past.size()>1) {
        h = end - past[0].t;
        k = std::max(1,int(past.size())-1);
        for (int i=0; i<int(past.size()); ++i) r[i] = (end-past[i].t)/h;
        for (int i=0; i<k; ++i) {
            alpha += 1/r[i];
            d[i] = -1/r[i];
            for (int j=0; j<k; ++j) if (i!=j)
                d[i] *= r[j]/(r[j]-r[i]);
        }
        // Applied to a monomial of degree k+1, the predictor error
        // and BE/BDF endpoint truncation error have opposite signs and
        // magnitude ratio alpha*h*r[k]. Startup has no predictor yet.
        local = 1/(1+alpha*r[k]);
        // One BE step after each restart supplies a consistent initial
        // flow. Thereafter solve 2*dQ/h + F_new + F_old = 0. For t^3
        // the endpoint error is h^3/2 and the predictor misses by
        // h^3*r[1]*r[2]. Keep BE's conservative two-point test at k=1.
        if (trapezoid) {
            alpha=2;
            if (k==2) local=1/(1+2*r[1]*r[2]);
        }
        alpha /= h;
        for (int i=1; i<int(past.size()); ++i) {
            pred[i] = 1;
            for (int j=0; j<int(past.size()); ++j) if (i!=j)
                pred[i] *= r[j]/(r[j]-r[i]);
        }
        terms = k;
        if (corrected && !trapezoid && k==5) {
            // Blend BDF5 with its next divided difference on the same
            // history. For smooth ringing, BDF5 damps the amplitude by
            // (w*h)^6/6 per uniform step. Reduce or cancel this
            // leading term, retaining the original defect budget.
            // On variable grids D6-D5 = (Q-Qpred)/(h*r[5]).
            // Fade it as step growth crowds the old stencil. For
            // sustained h_n/h_(n-1) >= 1.08 the span falls below
            // 5 h and even y'=0 can amplify parasitic modes without
            // this fade. Keep the uncorrected BDF5 error estimate.
            // A nearly lossless reverse junction is sensitive to small
            // amplitude errors. With forced MOS gates cancel the entire
            // leading term on a uniform grid. Keep the growth taper
            // and the winding frequency guard on the corrected steps.
            double span = r[5], taper = std::clamp(2*(span-5.),0.,1.);
            double extra = mos_converter ? taper/span : .875*taper/std::max(span,6.);
            alpha += extra/h;
            for (int j=1; j<=k; ++j) d[j] -= extra*pred[j];
            ++terms;
        }
        if (!std::isfinite(alpha))
            throw Error("E_TIME_RESOLUTION","Step too small for the charge derivative.");
    }

    // Lagrange weight of history point i for normalized time u in [0,1].
    double weight(int i, double u) const {
        double w = (1-u)/r[i];
        for (int j=0; j<k; ++j) if (j!=i)
            w *= (r[j]-(1-u))/(r[j]-r[i]);
        return w;
    }

    // Difference of interpolation weights on [a,b]. Propagate the
    // divided difference, retaining a one-tick interval at either end.
    double difference(int i, double a, double b, double width) const {
        double first=(1-a)/r[i], slope=-1/r[i];
        for (int j=0; j<k; ++j) if (j!=i) {
            slope=(slope*(r[j]-1+b)+first)/(r[j]-r[i]);
            first*=(r[j]-1+a)/(r[j]-r[i]);
        }
        return slope*width;
    }
};

// A voltage constraint's current is the sum of conduction and dQ/dt.
// Remove its edge from the V/E/H graph and sum KCL over the ungrounded
// side. Internal constraint currents cancel. This also covers a floating
// current sensor in series with a supply. Track measured currents even
// when every voltage in the nonlinear circuit is prescribed.
struct Observations {
    struct ReturnCap { int p, n; double scale; };
    struct Signal {
        size_t query;
        int sign = 0;
        vector<int> nodes;
        long double integral = 0;
        int segments = 0;
        vector<ReturnCap> capacitors;
        int mos = -1;
        bool drain_area = false;
        bool junction_work = false;
    };
    const Circuit& c;
    vector<Signal> signals;
    vector<const Device*> transistors;
    struct Strobe { size_t query; int mos = -1; double value = 0; };
    vector<Strobe> strobes;
    size_t next = 0;
    explicit Observations(const Circuit& c) : c(c) {
        // Keep the voltage-constraint tree (branch >= 0) distinct from
        // other current paths. A fixed capacitor can bound a charge cut.
        struct Path { int node, branch; double cap = 0; };
        auto branch_area=[&](const Query& q) {
            return q.current && q.area() && q.index>=0 && (!q.power || dc_source_power(c,q) ||
                junction_diode(c.devices[q.device_current]));
        };
        bool returns=std::any_of(c.queries.begin(),c.queries.end(),branch_area);
        vector<vector<Path>> graph(returns ? c.nodes : 0);
        vector<const Device*> constraint(returns ? c.size() : 0);
        vector<bool> other(graph.size()), load(graph.size());
        bool fixed=false;
        if (returns) for (const auto& d : c.devices) {
            int p=d.pin[0], n=d.pin[1];
            auto connect = [&](int branch, double cap=0) {
                if (p>=0) graph[p].push_back({n,branch,cap});
                if (n>=0) graph[n].push_back({p,branch,cap});
            };
            if (d.kind == Kind::V || d.kind == Kind::E || d.kind == Kind::H) {
                constraint[d.branch]=&d;
                connect(d.branch);
                continue;
            }
            if (d.branch>=0 && junction_diode(d) && junction_storage(d)) constraint[d.branch]=&d;
            if (capacitor_device(d)) {
                double cap=d.kind==Kind::C && !driven_storage(d) ? d.value : 0;
                fixed |= cap!=0;
                connect(-1,cap);
                for (int pin : {p,n}) if (pin >= 0) load[pin]=true;
                continue;
            }
            // A complete level-1 MOS stays on one side of the cut:
            // its channel and both overlap currents cancel internally.
            // An isolated domain can then exchange charge solely via C.
            if (mos_drain(d) && d.model.level==1 && !d.physics && !d.model.uses_osdi()) {
                for (int pin : d.pin) {
                    if (pin>=0) other[pin]=true;
                    if (pin==p) continue;
                    if (p>=0) graph[p].push_back({pin,-1});
                    if (pin>=0) graph[pin].push_back({p,-1});
                }
                continue;
            }
            // Combine only ports with equal and opposite terminal currents.
            // Control inputs of G and F draw no current.
            bool pair=d.kind==Kind::R || d.kind==Kind::I || d.kind==Kind::G ||
                      d.kind==Kind::F || d.kind==Kind::L || d.kind==Kind::D ||
                      junction_diode(d) || nonlinear_coil(d);
            if (pair) connect(-1);
            auto mark = [&](int pin) {
                if (pin<0 || pin>=c.nodes) return;
                other[pin]=true;
                // Never infer a capacitive cut through unknown terminals.
                if (!pair) graph[pin].push_back({-1,-1});
            };
            for (int pin : d.pin) mark(pin);
            if (d.physics) for (int pin : d.physics->resolved_pins) mark(pin);
#ifdef MIRCH_OSDI
            if (d.osdi_binding) for (int pin : d.osdi_binding->pins) mark(pin);
#endif
        }
        for (size_t i=0; i<c.queries.size(); ++i) {
            const auto& q = c.queries[i];
            if (!q.current) continue;
            if (q.device_current>=0 && capacitor_device(c.devices[q.device_current])) {
                const auto& d=c.devices[q.device_current];
                if (!q.power && q.area() && d.kind==Kind::C && !driven_storage(d))
                    signals.emplace_back(i).capacitors.push_back({d.pin[0],d.pin[1],d.value});
                continue;
            }
            auto& m = signals.emplace_back(i);
            if (q.device_current>=0 && mos_drain(c.devices[q.device_current])) {
                const Device* d = &c.devices[q.device_current];
                auto it = std::find(transistors.begin(),transistors.end(),d);
                m.mos = int(it-transistors.begin());
                if (it == transistors.end()) transistors.push_back(d);
                m.drain_area = !q.power && q.area();
                continue;
            }
            if (!branch_area(q) || !constraint[q.index]) continue;
            const auto& d = *constraint[q.index];
            if (junction_diode(d)) {
                // Local KCL is J(Vj) - i + dQ(Vj)/dt = 0. Test the
                // conduction current separately from the displacement.
                m.sign=-1;
                m.nodes={d.physics_start};
                m.junction_work=q.power;
                continue;
            }
            auto side = [&](int first, int opposite, int sign=0) {
                if (first<0) return false;
                vector<bool> seen(c.nodes);
                vector<int> nodes{first};
                seen[first]=true;
                for (size_t j=0; j<nodes.size(); ++j)
                    for (auto [n,branch,cap] : graph[nodes[j]]) {
                        if (branch==d.branch || cap || (!sign && branch<0)) continue;
                        if (n<0 || n==opposite) return false;
                        if (!seen[n]) { seen[n]=true; nodes.push_back(n); }
                    }
                if (!sign) m.nodes=std::move(nodes);
                else for (int p:nodes)
                    for (auto [n,branch,cap]:graph[p])
                        if (cap && (n<0 || !seen[n])) m.capacitors.push_back({p,n,-sign*cap});
                return true;
            };
            // Prefer an isolated capacitive load over a nonlinear driver.
            int negative=d.pin[1];
            if (negative>=0 && load[negative] && !other[negative] &&
                std::count_if(graph[negative].begin(),graph[negative].end(),
                              [](const Path& path) { return path.branch>=0; })==1) {
                m.sign = -1;
                m.nodes = {negative};
            } else if (side(d.pin[0],d.pin[1])) m.sign = 1;
            else if (side(d.pin[1],d.pin[0])) m.sign = -1;
            else throw Error("E_PROBE","Cannot isolate the branch charge of "+d.name+" by KCL.");
            // Keep the same current predictor. For the integral alone,
            // extend the cut over all conduction paths. When only fixed
            // capacitors cross it, C*dV avoids subtracting two large
            // charge pulses to obtain a tiny signed return.
            int first=m.sign<0;
            if (fixed && !side(d.pin[first],d.pin[1-first],m.sign))
                side(d.pin[1-first],d.pin[first],-m.sign);
        }
    }

    // A small contact drop must survive not only Newton, but the
    // current defect, point measurements and dense trace interpolation.
    // Interpolate the drop, never two separately rounded node voltages.
    struct Drop {
        size_t query;
        int p,n;
        double at(const Vec& x, const Vec& tail) const {
            return (x[p]-x[n])+(tail[p]-tail[n]);
        }
    };
    vector<Drop> drops;
    bool rc = false;
    CapacitorCurrents* cap_trials = nullptr;

    bool wire(const Query& q) const {
        return rc && q.device_current>=0 && RcContact::eligible(c.devices[q.device_current]);
    }

    void sample_drops(Meter& meter, const Vec& x, const Vec& tail,
                      const std::deque<Point>& past, const Formula* f=nullptr, double u=1,
                      const Vec* dense=nullptr) const {
        // A capacitor probe solves a nodal current balance. Preserve
        // the discarded bits of each interpolated voltage for that
        // solve, including nodes on unprobed sides of contacts.
        if (rc && meter.capacitor_probes()) {
            auto& low=meter.capacitor_probes()->contact_tail;
            low.assign(tail.begin(),tail.begin()+c.nodes);
            if (dense) {
                using detail::DoubleDouble;
                double weights[6];
                for (int j=0; j<f->k; ++j) weights[j]=f->weight(j,u);
                for (int i=0; i<c.nodes; ++i) {
                    DoubleDouble end(x[i],tail[i]), y=end;
                    for (int j=0; j<f->k; ++j)
                        y+=(DoubleDouble(past[j].x[i],past[j].tail[i])-end)*weights[j];
                    low[i]=double(y-(*dense)[i]);
                }
            }
        }
        for (auto d : drops) {
            double v=d.at(x,tail), y=v;
            if (f) for (int j=0; j<f->k; ++j)
                y+=f->weight(j,u)*(d.at(past[j].x,past[j].tail)-v);
            meter.contact_drop(d.query,y);
        }
    }

    void schedule(Meter& meter) {
        if (rc && meter.capacitor_probes()) {
            vector<bool> constrained(c.nodes);
            for (const auto& d : c.devices) if (d.kind==Kind::V)
                for (int i : d.pin) if (i>=0) constrained[i]=true;
            bool imposed=false;
            for (const auto& d : c.devices) if (d.kind==Kind::C)
                for (int i : d.pin) if (i>=0 && constrained[i]) imposed=true;
            if (!imposed) cap_trials=meter.capacitor_probes();
        }
        for (size_t i=0; i<c.queries.size(); ++i) {
            const auto& q=c.queries[i];
            if (cap_trials && !q.area() && q.device_current>=0 && c.devices[q.device_current].kind==Kind::C)
                signals.emplace_back(i);
            if (wire(q)) {
                const auto& d=c.devices[q.device_current];
                drops.push_back({i,d.pin[0],d.pin[1]});
            } else if (rc && !q.current && q.index>=0 && q.negative>=0 && !meter.lifted(i))
                drops.push_back({i,q.index,q.negative});
            if (q.metric==Metric::Value && (q.device_current<0 || wire(q)) && q.at>0 && !meter.lifted(i))
                strobes.push_back({i});
        }
        // A projected terminal and a series ammeter see the same
        // current. Use the same time polynomial for both.
        for (const auto& m : signals) if (m.mos>=0) {
            const auto& q=c.queries[m.query];
            if (q.metric==Metric::Value && !q.power && q.at>0)
                strobes.push_back({m.query,m.mos});
        }
        std::sort(strobes.begin(),strobes.end(),[&](const Strobe& a,const Strobe& b) {
            return c.queries[a.query].at<c.queries[b.query].at;
        });
    }

    // Evaluate point samples on the accepted polynomial. The meter keeps the brackets.
    // Re-interpolating two trace samples linearly discards higher orders
    // even on an exactly cubic branch. Keep the same grid for reductions
    // and traces, and the incoming value when a probe coincides with a jump.
    void points(const Formula& f, const std::deque<Point>& past, double end,
                const Vec& x, const Vec& tail, const vector<MosState>& pins) {
        while (next<strobes.size()) {
            auto& s=strobes[next];
            const auto& q=c.queries[s.query];
            if (q.at>end) break;
            double u=(q.at-past[0].t)/f.h;
            auto at = [&](const Vec& state, const Vec& low, const vector<MosState>& mos) {
                if (s.mos>=0) return mos[s.mos].current(0);
                if (wire(q)) {
                    const auto& d=c.devices[q.device_current];
                    return Drop{s.query,d.pin[0],d.pin[1]}.at(state,low);
                }
                return read(state,q)+(rc && !q.current ? read(low,q) : 0);
            };
            double y=at(x,tail,pins);
            s.value=y;
            if (q.at<end) for (int i=0; i<f.k; ++i)
                s.value+=f.weight(i,u)*(at(past[i].x,past[i].tail,past[i].mos)-y);
            if (wire(q)) {
                double v=s.value;
                s.value=v/c.devices[q.device_current].value/q.current_copies;
                if (q.power) s.value*=v+c.power_offset(q.device_current);
            } else if (s.mos<0) s.value+=c.offset(q.index,q.negative);
            else s.value/=q.current_copies;
            if (!std::isfinite(s.value)) throw Error("E_TRACE","Nonfinite sample for "+q.name);
            ++next;
        }
    }

    vector<MosState> terminals(const Vec& x, const Vec& tail) const {
        vector<MosState> out;
        out.reserve(transistors.size());
        for (auto* d : transistors) {
            auto& point=out.emplace_back(MosState{mos_point(c,*d,x)}).point;
            if (d->model.level==1 && !d->physics) {
                double id=level1_channel(*d,level1_bias(*d,x,nullptr,&tail)).current;
                point.f[0]=id;
                point.f[2]=-id;
            }
        }
        return out;
    }

    vector<Port> values(double t, const Vec& x, const Vec& tail, const System& sys, const vector<MosState>& mos) const {
        if (signals.empty()) return {};
        if (cap_trials) cap_trials->rc_trial(t,x,sys.f);
        vector<Port> out;
        out.reserve(signals.size());
        for (const auto& m : signals) {
            const auto& q = c.queries[m.query];
            if (m.mos>=0) {
                // Control interpolation of conduction separately from
                // potentially discontinuous charge rates.
                out.push_back({mos[m.mos].point.f[0]/q.current_copies,0});
            } else if (wire(q)) {
                const auto& d=c.devices[q.device_current];
                double v=Drop{m.query,d.pin[0],d.pin[1]}.at(x,tail);
                out.push_back({v/d.value/q.current_copies,0});
            } else if (!m.sign && !m.capacitors.empty()) out.push_back({0,0});
            else if (cap_trials && q.device_current>=0 && c.devices[q.device_current].kind==Kind::C)
                out.push_back({cap_trials->current(c.devices[q.device_current],x)/q.current_copies,0});
            else if (!m.sign && q.power) {
                auto current = q;
                current.power = false;
                out.push_back({read_probe(c,current,x,t),0});
            } else if (!m.sign) out.push_back({read_probe(c,q,x,t),0});
            else {
                long double current=x[q.index], charge=0;
                for (int n : m.nodes) {
                    current -= m.sign*sys.f[n];
                    charge -= m.sign*sys.q[n];
                }
                out.push_back({double(current),double(charge)});
            }
        }
        return out;
    }

    double defect(const Formula& f, const std::deque<Point>& past, const vector<Port>& values,
                  bool& alternating, bool prescribed=false) const {
        alternating=false;
        if (past.size()==1) return 0;
        double worst = 0;
        for (size_t i=0; i<signals.size(); ++i) {
            double a=past[0].ports[i].current, b=values[i].current;
            double error=b-a;
            for (size_t j=1; j<past.size(); ++j)
                error -= f.pred[j]*(past[j].ports[i].current-a);
            double limit = 1e-3*c.opt.atol+c.opt.rtol*std::max(std::abs(a),std::abs(b));
            if (!std::isfinite(error)) throw Error("E_STEP","Nonfinite projected current prediction.");
            // On a prescribed ramp a finite jump in dQ/dV need not
            // shrink like a smooth predictor error. Never discount the
            // current by more than on the full uniform BDF5 stencil
            // (1 + 6 * sum(1/j, j=1..5) = 14.7).
            double local=prescribed ? std::max(f.local,1./14.7) : f.local;
            double ratio=std::abs(error)*local/limit;
            if (ratio>worst) {
                worst=ratio;
                // For the controlling signal, each parity repeats within
                // tolerance while successive values disagree. A source
                // corner clears the stencil, so it cannot straddle one.
                alternating=ratio>1 && f.trapezoid && past.size()>=3 &&
                    std::abs(a-b)>limit && std::abs(past[1].ports[i].current-b)<=limit &&
                    std::abs(past[2].ports[i].current-a)<=limit;
            }
        }
        return worst;
    }

    template<class Charge, class Fixed>
    void integrate(const Formula& f, const std::deque<Point>& past, double end, const Vec& x,
                   const vector<Port>& values, const Charge& clipped, const Fixed& fixed) {
        for (size_t i=0; i<signals.size(); ++i) {
            auto& m = signals[i];
            if (!m.sign && m.capacitors.empty() && !m.drain_area) continue;
            auto& q = c.queries[m.query];
            double lo=std::max(past[0].t,q.from), hi=std::min(end,q.to);
            if (hi<=lo) continue;
            ++m.segments;
            if (!m.junction_work) m.integral+=fixed(m,lo,hi);
            if (!m.capacitors.empty()) continue;
            auto at = [&](double u) {
                double v=values[i].current;
                for (int j=0; j<f.k; ++j)
                    v+=f.weight(j,u)*(past[j].ports[i].current-values[i].current);
                return v;
            };
            double a=(lo-past[0].t)/f.h, b=(hi-past[0].t)/f.h;
            double mid=(a+b)/2, width=(hi-lo)/f.h;
            if (m.junction_work) {
                // Use the external drop, including series loss. Integrate
                // V dQ by parts about Q(a) to avoid differentiating the
                // charge or subtracting two large static energies.
                const auto& d=c.devices[q.device_current];
                auto voltage=[&](const Vec& y) { return get(y,d.pin[0])-get(y,d.pin[1]); };
                double v=voltage(x), vb=v+c.power_offset(q.device_current);
                for (int j=0; j<f.k; ++j) vb+=f.weight(j,b)*(voltage(past[j].x)-v);
                double left=lo==past[0].t ? past[0].ports[i].charge : clipped(m,lo);
                double right=hi==end ? values[i].charge : clipped(m,hi);
                long double work=vb*(static_cast<long double>(right)-left);
                // Six-point Gauss is exact for the degree <=10 V*J.
                // Reevaluate nonlinear Q on the dense trajectory.
                constexpr double root[]={.23861918608319691,.6612093864662645,.932469514203152};
                constexpr double weight[]={.46791393457269104,.3607615730481386,.17132449237917036};
                for (int k=0; k<3; ++k) for (int side : {-1,1}) {
                    double u=mid+side*.5*width*root[k];
                    double drop=v+c.power_offset(q.device_current), dv=0;
                    int node=d.physics_start;
                    double vj=x[node];
                    for (int j=0; j<f.k; ++j) {
                        double delta=voltage(past[j].x)-v;
                        double w=f.weight(j,u);
                        drop+=w*delta;
                        vj+=w*(past[j].x[node]-x[node]);
                        dv+=f.difference(j,u,u,width)*delta;
                    }
                    double charge=junction_charge(d,c.opt.temp_c+273.15,vj);
                    work+=.5*weight[k]*((hi-lo)*drop*at(u)-dv*(charge-left));
                }
                m.integral+=work/q.current_copies;
                continue;
            }
            // Three-point Gauss integrates the degree <=5 conduction
            // interpolant exactly, including on a clipped interval.
            double offset=(b-a)*std::sqrt(.15);
            double mean=(5*(at(mid-offset)+at(mid+offset))+8*at(mid))/18;
            // A prescribed gate voltage can be perfectly affine while
            // its nonlinear terminal charge bends sharply. Restamp Q on
            // the dense voltage at a clipped boundary instead of fitting Q.
            if (m.drain_area) {
                // fixed() has already added the entire terminal charge.
                m.integral += (hi-lo)*mean;
                continue;
            }
            double left = lo==past[0].t ? past[0].ports[i].charge : clipped(m,lo);
            double right = hi==end ? values[i].charge : clipped(m,hi);
            m.integral += static_cast<long double>(right)-left + (hi-lo)*mean;
        }
    }
    void finish(Results& out) const {
        for (size_t i=0; i<next; ++i) out[strobes[i].query].value=strobes[i].value;
        for (const auto& m : signals) if (m.sign || !m.capacitors.empty() || m.drain_area) {
            const auto& q = c.queries[m.query];
            long double area = m.integral;
            if (q.power && !m.junction_work) area *= dc_source_voltage(c,q)/q.current_copies;
            double value = double(area/(q.metric == Metric::Avg ? q.to-q.from : 1));
            if (!std::isfinite(value)) throw Error("E_TRACE","Nonfinite projected charge integral.");
            out[m.query].value = value;
            out[m.query].sampling[0].segments = m.segments;
        }
    }
};

// With one winding, a passive RLC network has at most one oscillatory
// pair in its local linearization. Nonlinear storage can nevertheless
// produce sharp harmonics of that mode. Exclude time-varying elements,
// feedback and multiple winding modes from this controller.
bool nonlinear_tank(const Circuit& c) {
    bool cap=false, nonlinear=false;
    for (const auto& d : c.devices) {
        if (voltage_cap(d)) cap=nonlinear=true;
        else if (nonlinear_coil(d)) nonlinear=true;
        else if (d.kind==Kind::V || d.kind==Kind::I) continue;
        else if (d.kind==Kind::R && d.value>0) continue;
        else if (d.kind==Kind::C && !driven_storage(d) && d.value>0) cap=true;
        else if (d.kind!=Kind::L || driven_storage(d)) return false;
    }
    return cap && nonlinear;
}

// On any one damped oscillatory mode, the winding voltage (flux
// derivative) obeys v'' + b v' + w^2 v = 0. Differentiate once and solve
// the two equations for b and w^2. Use dimensionless time and a cubic
// through four accepted samples, centred to cancel the leading quartic
// error in v'''. This is a local warning, not a spectral bound on a DAE.
struct Ringing {
    const Device* coil;
    double previous = 0;
    double until = 0;

    double frequency(const std::deque<Point>& points, double atol) const {
        auto [p,n,u,v]=coil->pin;
        double rser = saturating_coil(*coil) ? coil->physics->params[2] : 0;
        double span=points[0].t-points[3].t;
        double z[4], y[4], center=0, peak=0, floor=atol;
        for (int j=0; j<4; ++j) {
            const auto& a=points[j];
            z[j]=(a.t-points[0].t)/span;
            center+=z[j]*.25;
            double plus=get(a.x,p), minus=get(a.x,n);
            // Estimate the mode of dPhi/dt. A resistive DC drop can
            // otherwise mask the oscillation of a saturated winding.
            double loss = rser*a.x[coil->branch];
            y[j]=plus-minus-loss;
            peak=std::max(peak,std::abs(y[j]));
            floor=std::max(floor,64*eps*(std::abs(plus)+std::abs(minus)+std::abs(loss)));
        }
        if (peak<=8*floor) return 0;
        for (int j=1; j<4; ++j)
            for (int i=3; i>=j; --i) {
                if (z[i]==z[i-j]) return 0;
                y[i]=(y[i]-y[i-1])/(z[i]-z[i-j]);
            }
        // Evaluate the Newton polynomial and its first three derivatives.
        double a=center-z[0], b=center-z[1], c=center-z[2];
        double f=y[0]+a*(y[1]+b*(y[2]+c*y[3]));
        double df=y[1]+(a+b)*y[2]+(a*b+b*c+c*a)*y[3];
        double ddf=2*(y[2]+(a+b+c)*y[3]), dddf=6*y[3];
        double det=df*df-f*ddf;
        if (!(det>0)) return 0;
        double damping=(f*dddf-df*ddf)/det;
        double w2=(ddf*ddf-df*dddf)/det;
        // zeta = b/(2*w). Include growing as well as decaying modes.
        if (!(damping*damping < .16*w2)) return 0;
        return std::sqrt(w2)/span;
    }

    bool guard(const std::deque<Point>& points, double atol, bool corrected) {
        if (points.size()<4) {
            previous=0;
            until=0;
            return false;
        }
        double t=points[0].t, h=t-points[1].t;
        double w=frequency(points,atol);
        // Require repeat evidence, then hold for half a period. A lower
        // release threshold prevents BDF2's shorter steps from immediately
        // undoing the change. Tiny phase advances are well resolved.
        // With the corrected formula, allow resolved BDF5
        // oscillations. The extra divided difference reduces or
        // cancels the leading damping term. BDF3/4 can amplify
        // the pole, so keep the conservative threshold during startup.
        double trigger = corrected && points.size()>=6 ? .25 : .04;
        if (w*h > (t<until ? .001 : trigger) && std::abs(w-previous) < .15*w)
            until=t+std::numbers::pi/w;
        previous=w;
        return t<until;
    }
};

// A winding stores flux in its branch equation. Its terminal KCL
// contains no dQ/dt unless another device stores charge there. A missing
// dQ/dx row alone cannot certify this, e.g. Q(t) from a behavioral source.
// Keep unknown device laws on the ordinary history path, including extra pins.
vector<int> algebraic_trap_nodes(const Circuit& c) {
    // A level 1 channel stores only the two overlap charges. Without
    // them an unloaded drain must satisfy instantaneous KCL. Feeding
    // back even a rounded residual can excite the gate predictor.
    auto candidate=[](const Device& d) {
        return d.kind==Kind::L || (mos_drain(d) && d.model.level==1 &&
            !d.physics && !d.model.uses_osdi() && !d.model.cgs && !d.model.cgd);
    };
    if (std::none_of(c.devices.begin(),c.devices.end(),candidate)) return {};
    vector<bool> excluded(c.nodes);
    auto exclude=[&](int i){ if (i>=0 && i<c.nodes) excluded[i]=true; };
    for (const auto& d : c.devices) {
        switch (d.kind) {
        case Kind::NMOS: case Kind::PMOS:
            if (candidate(d)) continue;
            break;
        case Kind::L: case Kind::K: case Kind::I: case Kind::V: case Kind::R:
        case Kind::D: case Kind::E: case Kind::G: case Kind::F: case Kind::H: continue;
        default: break;
        }
        for (int i : d.pin) exclude(i);
        if (d.physics) for (int i : d.physics->extra_pins) exclude(i);
#ifdef MIRCH_OSDI
        if (d.osdi_binding) for (int i : d.osdi_binding->pins) exclude(i);
#endif
    }
    // The diode contact drop is always algebraic. Its private KCL
    // stores charge only with depletion or transit time. Feeding a
    // Newton residual back into either static equation alternates
    // the current through an off-state bridge on every trap step.
    vector<int> rows;
    for (const auto& d : c.devices) if (junction_diode(d)) {
        rows.push_back(d.branch);
        if (!junction_storage(d)) rows.push_back(d.physics_start);
    }
    for (const auto& d : c.devices) if (candidate(d))
        for (int i : d.pin) if (i>=0 && i<c.nodes && !excluded[i]) {
            rows.push_back(i);
            excluded[i]=true;
        }
    return rows;
}

class BDF {
    const Circuit& c;
    Stats& stats;
    AlgebraicStacks stacks{c,stats.dc_floating};
    ContactScale contact_scale{c};
    TransientProfile* profile;
    const Sample& sample;
    const Sample& jump;
    Observations observations{c};
    MosSamples& mos;
    const vector<BehaviorRate>& behavior_rates;
    const bool pwm = c.opt.method!=TranMethod::Trap && pwm_rectifier(c);
    BehaviorEvents behavior;
    bool pending_jump = false;
    bool implicit_rate = false;
    const vector<std::pair<int,int>> rate_inputs = BehaviorRate::voltage_inputs(c);
    double maxstep = c.opt.maxstep;
    sine::Steps sine_steps;
    Vec breaks;
    vector<int> dynamic;
    vector<bool> trap_endpoint;
#ifdef MIRCH_BSIM4
    vector<std::pair<int,int>> bsim_contacts;
#endif
    vector<Ringing> windings;
    vector<const Device*> coils;
    std::map<int,vector<std::pair<int,double>>> coupled_flux;
    bool trap = c.opt.method==TranMethod::Trap;
    vector<const Device*> channels;
    vector<bool> commutating;
    Vec slopes, next_corner, voltage_rate;
    vector<const Device*> voltage;
    bool project_sine = false, nonlinear_sensor = false;
    vector<bool> sensors;
    vector<const Device*> return_controls;
    vector<int> constraints;
    vector<const Device*> behavior_constraints;
    const bool winding_only = winding_storage_only(c);
    vector<int> algebraic_kcl;
    WindingKCL branch_kcl = winding_branch_kcl(c);
    DrivenWindingKCL driven_kcl{c};
    DrivenOverdrive gate_bias{c};
    bool nonlinear = false;
    std::optional<DevicePlan> plan;
    std::unique_ptr<CompiledPlan> direct;
    std::unique_ptr<DCBalance> balance = DCBalance::currents(c);
    SlopeCorners corners{c};
    NodalLinear linear;
    System sys, clipped;
    Vec tail, low;
    vector<RcContact> contacts;
    bool refined_start = false;
    std::deque<Point> past;
    Vec trial_rate, accepted_rate;
    Vec x, prediction, predicted_charge, history, rhs, currents, scale, dense, start_flow;
    struct Gate {
        int p,n;
        const Device* compact;
        double swing = 0, mean_step = 0;

        void accepted(const Vec& before, const Vec& after, double h) {
            if (!compact) return;
            // Terminal charges depend on all electrode differences.
            // Retain accepted motion on its physical time scale, as
            // in SDIRK2. A cluster of tiny steps at a turning point
            // must not erase it. Pure common-mode motion adds nothing.
            double motion=0;
            for (int pin : compact->pin) {
                double a=get(before,p)-get(before,pin), b=get(after,p)-get(after,pin);
                motion=std::max(motion,std::abs(b-a));
            }
            double keep=mean_step ? 1/(1+h/mean_step/7) : 0;
            swing=keep*swing+motion;
            if (motion) mean_step+=(h-mean_step)*(motion/swing);
        }
    };
    vector<Gate> controls;
    bool controlled = false;

    // At a grounded inverting VCVS, the voltage across a
    // feedback capacitor is (1+|gain|) times the input. Guard
    // this stored difference directly. The output KCL fixes
    // the source current, whose displacement noise grows as
    // 1/h, even when both voltages are smooth. Keep sensed
    // branch currents on their own tests.
    void feedback_capacitors() {
        std::map<std::pair<int,int>,bool> feedback_caps;
        for (auto d : voltage) if (d->kind==Kind::E) {
            auto [p,n,u,v]=d->pin;
            if ((p<0)==(n<0) || (u<0)==(v<0)) continue;
            double gain=(p<0)==(u<0) ? d->value : -d->value;
            if (gain>=0) continue;
            int out=std::max(p,n), in=std::max(u,v);
            if (in!=out && sensors[in] && sensors[out])
                feedback_caps.emplace(std::minmax(in,out),false);
        }
        if (!feedback_caps.empty()) for (const auto& d : c.devices)
            if (d.kind==Kind::C && d.value>0 && !driven_storage(d)) {
                auto it=feedback_caps.find(std::minmax(d.pin[0],d.pin[1]));
                if (it!=feedback_caps.end()) it->second=true;
            }
        for (const auto& [pins,present] : feedback_caps) if (present) {
            auto [a,b]=pins;
            controls.emplace_back(a,b,nullptr);
            sensors[a]=sensors[b]=false;
        }
    }

    // A structural return path through controlled channels. Capacitive
    // coupling and gate leakage still enter F, Q and both Jacobians.
    void feedback() {
        if (std::none_of(c.devices.begin(),c.devices.end(),[](const auto& d) {
            return d.kind==Kind::NMOS || d.kind==Kind::PMOS;
        })) return;
        vector<vector<int>> graph(c.nodes);
        // Follow floating ideal voltage constraints in either orientation.
        // Only the extra regenerative defect test uses this graph. A
        // package return through a common body-tied rail is not a gate
        // loop. Recognize supply terminals with a passive path to a
        // source, excluding any node also used as a signal source or drain.
        // All supply dynamics remain in the Newton, winding and charge
        // defect tests. In particular a cross-coupled pair still loops.
        NodeGroups ideal(c.nodes+1), feed(c.nodes+1);
        vector<bool> rail(c.nodes), signal(c.nodes), fixed(c.nodes);
        for (auto& d : c.devices) {
            auto [p,n,u,v] = d.pin;
            if (d.kind==Kind::V) ideal.join(p+1,n+1);
            if (d.kind==Kind::V || d.kind==Kind::R || d.kind==Kind::L)
                feed.join(p+1,n+1);
            if (d.kind==Kind::NMOS || d.kind==Kind::PMOS) {
                if (v>=0 && (p==v || u==v)) rail[v]=true;
                for (int pin : {p,u}) if (pin>=0 && pin!=v) signal[pin]=true;
            }
        }
        for (int i=0; i<c.nodes; ++i)
            fixed[i]=!ideal.find(i+1) || (rail[i] && !signal[i] && !feed.find(i+1));
        auto edge = [&](int u,int v) {
            if (u>=0 && v>=0 && !fixed[u] && !fixed[v]) graph[u].push_back(v);
        };
        for (auto& d : c.devices) {
            auto [p,n,u,v] = d.pin;
            if (d.kind==Kind::NMOS || d.kind==Kind::PMOS) {
                edge(p,u); edge(u,p); edge(n,p); edge(n,u);
            } else if (d.kind==Kind::R) { edge(p,n); edge(n,p); }
            else if (d.kind==Kind::G) { edge(u,p); edge(v,p); edge(u,n); edge(v,n); }
        }
        // Every free gate already has edges to its free source and
        // drain. A path back exists exactly when they share a component.
        // Traverse once, even on a long chain with overlapping fanout.
        auto component = feedback_components(graph);
        for (auto& d : c.devices) if (d.kind==Kind::NMOS || d.kind==Kind::PMOS) {
            auto [p,n,u,v] = d.pin;
            if (n<0 || fixed[n]) continue;
            if ((p>=0 && component[n]==component[p]) || (u>=0 && component[n]==component[u])) {
                auto stored=d.model.level==54 || d.model.uses_osdi() ? &d : nullptr;
                controls.emplace_back(n,p,stored);
                controls.emplace_back(n,u,stored);
            }
        }
    }
    vector<const Device*> drives;
    Sample verify;

    string method_label() const { return trap ? "Trapezoidal integration" : "BDF"; }

    double tol(int i, double v) const {
        return (i<c.nodes ? c.opt.atol : 1e-3*c.opt.atol) + c.opt.rtol*std::abs(v);
    }

    // A smooth trajectory has a much larger quadratic extrapolation
    // miss than its fifth-order defect. The reverse can happen when a
    // weak, stiff leakage mode excites the high-order recurrence. Check
    // the quadratic on the same accepted points without another solve.
    bool prefer_quadratic(const Formula& f, double error) const {
        double r=f.r[1], s=f.r[2];
        double w1=s/((1-r)*(s-r)), w2=r/((1-s)*(r-s));
        for (int i : dynamic) {
            auto change=[&](int k) {
                return (past[k].x[i]-past[1].x[i])+(past[k].tail[i]-past[1].tail[i]);
            };
            double miss=change(0)-w1*change(2)-w2*change(3);
            if (std::abs(miss)>=.5*error*tol(i,past[0].x[i])) return false;
        }
        return true;
    }

    double boundary(double t) const {
        double end = c.opt.stop;
        for (auto d : drives) end = std::min(end, d->source.next(t));
        if (trap || gate_bias.constrained_winding()) end=gate_bias.boundary(t,end);
        auto next = std::upper_bound(breaks.begin(),breaks.end(),t);
        return next==breaks.end() ? end : std::min(end,*next);
    }

    // Retain weak currents between large, cancelling terms during
    // assembly. A zero residual after rounding them away proves nothing.
    void evaluate(double t, bool predict=false, bool departing=false) {
        TransientTimer timer(profile ? &profile->device : nullptr);
        if (balance) balance->reset_nodes();
        // Keep individual stamps for predictors, current scales and
        // weak-contact transforms even when linear solves use direct CSC.
        if (direct) direct->evaluate_direct(x,t,t,sys,&currents,true,balance.get(),true);
        else plan->evaluate(x,t,t,sys,&currents,balance.get(),predict ? &sys : nullptr);
        if (balance) balance->finish_nodes(sys.f);
        for (auto& wire : contacts) wire.refine(x,tail,sys.f,currents);
        for (const auto& r : behavior_rates) {
            double rate = r.at(t,departing);
            sys.f[r.row] -= rate;
            currents[r.row] += std::abs(rate);
        }
        // Split out saturating flux as for fixed L. Only differences
        // enter the time stencil, its roundoff budget and the predictor.
        for (auto d : coils) sys.q[d->branch] = 0;
    }

    double flux_change(const Device& d, int j) const {
        const auto& a = past.front();
        int i = d.branch;
        double next = j ? past[j].x[i] : x[i];
        double low = j ? past[j].tail[i] : tail[i];
        return coil_delta(d,a.x[i],next,(next-a.x[i])+(low-a.tail[i]));
    }

    // On a tightly coupled winding, L*dI and M*dJ can each be many
    // orders larger than their sum. Once Newton stalls, carry both
    // words of each current change through the flux dot product.
    // Each fixed winding owns its KVL row, including its BDF history.
    void refine_flux(const Formula& f, bool first) {
        using detail::DoubleDouble;
        const auto& a = past.front();
        for (const auto& [i,terms] : coupled_flux) {
            auto change = [&](const Vec& value, const Vec& tail) {
                DoubleDouble total;
                for (auto [j,m] : terms) {
                    auto di = DoubleDouble(value[j],tail[j])-DoubleDouble(a.x[j],a.tail[j]);
                    total += m*di;
                }
                return total;
            };
            rhs[i] = change(x,tail).hi;
            if (first && !f.trapezoid) {
                DoubleDouble sum;
                for (int j=1; j<f.terms; ++j) sum += f.d[j]*change(past[j].x,past[j].tail);
                history[i] = (sum/f.h).hi;
            }
        }
    }

    // A slope belongs to a whole PWL or PULSE segment. An unrelated
    // breakpoint must not cause it to be recomputed from rounded values.
    // A smooth SIN source needs its current derivative at every endpoint.
    Vec excitation(double t, bool absolute) {
        Vec drive(corners.supported() ? 0 : c.size());
        for (size_t i=0; i<drives.size(); ++i) {
            const auto& d = *drives[i];
            if (d.kind!=Kind::V && d.kind!=Kind::I) continue;
            const auto& source=d.source;
            if (!absolute && next_corner[i]!=t) continue;
            double slope=slopes[i];
            if (source.wave==Wave::Sin) slope=absolute ? sine::arriving_slope(source,t) : source.sin_slope(t);
            if (!absolute) {
                double next=next_corner[i]=source.next(t);
                if (source.wave!=Wave::Sin)
                    slope=std::isfinite(next) ? (source.at(next,0)-source.at(t,0))/(next-t) : 0;
                if (d.kind==Kind::V) voltage_rate[d.branch]=slope;
                slope-=std::exchange(slopes[i],slope);
            }
            // Given storage fixes the initial value, not the departing
            // source slope needed by an implicit ddt at release.
            if (drive.empty() || (t==0 && c.opt.given && !implicit_rate)) continue;
            if (d.kind==Kind::V) drive[d.branch]+=slope;
            else {
                if (d.pin[0]>=0) drive[d.pin[0]]-=slope;
                if (d.pin[1]>=0) drive[d.pin[1]]+=slope;
            }
        }
        return drive;
    }

    // In mixed compact circuits the passive derivative network omits
    // nonlinear terminal charge. For a change b in the drive slope,
    // lim_{s->0} (Jf + Jq/s)^(-1) s*b is the algebraic jump. Eliminate
    // the leading smooth O(s) motion and check convergence on refinement.
    // A static residual uses the same inverse without the factor s.
    enum class Forcing { Slope, Absolute, Residual };
    bool linear_limit(double t, double span, const Vec& drive, Forcing mode,
                      Vec& limit, Vec* rate=nullptr, const System* incoming=nullptr) {
        const System& tangent=incoming ? *incoming : sys;
        Vec prior(c.size());
        // A rate tied to an algebraic voltage magnifies its KCL
        // rounding by 1/h in the slope limit. As for KVL below, keep
        // the actual drive slope and omit only a roundoff residual.
        // Rows with storage can have a real flow even at zero bias.
        vector<int> balanced;
        if (mode==Forcing::Absolute && implicit_rate) {
            vector<bool> stored(c.nodes);
            for_each_dq(sys,[&](int i,int,double) { if (i<c.nodes) stored[i]=true; });
            for (int i=0; i<c.nodes; ++i)
                if (!stored[i] && std::abs(sys.f[i])<=64*eps*currents[i]) balanced.push_back(i);
        }
        int conflict=-1;
        double h = std::min(sine_steps.limit(t,maxstep),span)*1e-4;
        // This is an algebraic limit at t, not a transient step. A
        // stop or unrelated knot just past t can push even the first
        // three solves below one representable time increment, making
        // Jq/h overwhelm finite contact conductances. Start high enough
        // to resolve those three samples. Keep the same refinement tests.
        h = std::max(h,16*16*(std::nextafter(t,infinity)-t));
        for (int k=0; k<14 && std::isfinite(1/h); ++k,h/=16) {
            if (mode==Forcing::Residual) rhs=drive;
            else for (int i=0; i<c.size(); ++i) rhs[i]=h*drive[i];
            if (mode==Forcing::Absolute) {
                // Recover instantaneous currents at smooth SIN points.
                // Constraint residuals from rounded voltages would look
                // like impulsive drives when multiplied by 1/h.
                for (int i=0; i<c.size(); ++i) rhs[i]-=sys.f[i];
                for (int i : constraints) rhs[i]=h*drive[i];
                for (int i : balanced) rhs[i]=h*drive[i];
            }
            {
                TransientTimer timer(profile ? &profile->linear : nullptr);
                linear.solve(c,tangent,1/h,rhs,stats,x,t,mode!=Forcing::Residual);
            }
            bool converged = k>=2;
            for (int i=0; i<c.size(); ++i) {
                double v = (16*rhs[i]-prior[i])/15;
                double budget = .01*tol(i,std::max(std::abs(x[i]),std::abs(v)));
                converged &= std::abs(v-limit[i]) <= budget;
                limit[i]=v;
            }
            conflict=-1;
            if (converged && rate) {
                // The projection keeps storage voltages fixed. Refine
                // until omitting their extrapolated motion costs at most
                // one tenth of the absolute current floor at each node.
                Vec omitted(c.size()), loss(c.nodes);
                for_each_dq(tangent,[&](int, int j, double v) { if (v!=0) omitted[j]=limit[j]; });
                for (auto [i,j,v] : sys.df) if (i<c.nodes) loss[i]+=v*omitted[j];
                for (double v : loss) converged &= std::abs(v)<=.1e-3*c.opt.atol;
            }
            if (converged) {
                if (rate) {
                    // The same extrapolation of (G + C/h) u = h b - F
                    // gives G jump + C rate = -F. Keep the low bits of
                    // algebraic jumps. A femtovolt on a contact auxiliary
                    // can carry a resolvable current.
                    rate->resize(c.size());
                    for (int i=0; i<c.size(); ++i) (*rate)[i]=(16*rhs[i]-prior[i]/16)/(15*h);
                    return true;
                }
                // Preserve the full extrapolation in limit for the
                // next convergence test. Apply the per-node zero
                // threshold only to the proposed move.
                Vec& candidate=prior;
                bool changed = false;
                for (int i=0; i<c.size(); ++i) {
                    candidate[i]=std::abs(limit[i])<=.02*tol(i,x[i]) ? 0 : limit[i];
                    changed |= candidate[i]!=0;
                }
                if (!changed) return false;
                // An algebraic jump must conserve every stored charge
                // and flux. When h still exceeds a fast RC time, the
                // voltage lag can look constant over several refinements.
                // Keep shrinking h before declaring a storage conflict.
                Vec delta(c.size()), norm(c.size());
                for (auto [i,j,v] : sys.dq) {
                    delta[i]+=v*candidate[j];
                    norm[i]+=std::abs(v*candidate[j]);
                }
                for (int i=0; i<c.size(); ++i) {
                    if (!(std::abs(delta[i])<=64*eps*norm[i])) {
                        conflict=i;
                        break;
                    }
                }
                if (conflict<0) {
                    limit.swap(candidate);
                    return true;
                }
            }
            prior=rhs;
        }
        if (conflict>=0)
            throw Error("E_STEP",method_label()+" algebraic projection would change storage at "+
                        c.names[conflict]+" (t="+number(t)+" s).");
        throw Error("E_STEP",method_label()+" could not resolve the algebraic jump at "+number(t)+" s.");
    }

    bool mixed_limit(double t, double span, const Vec& drive, bool absolute) {
        if (!absolute && std::all_of(drive.begin(),drive.end(),[](double v){return v==0;})) return false;
        Vec limit(c.size());
        auto mode = absolute ? Forcing::Absolute : Forcing::Slope;
        if (!linear_limit(t,span,drive,mode,limit)) return false;
        bool moved = std::any_of(limit.begin(),limit.begin()+c.nodes,[](double v){return v!=0;});
        if (!moved && !nonlinear_sensor) {
            for (int i=0; i<c.size(); ++i) x[i]+=limit[i];
            return true;
        }

        // A prescribed winding current can jump the terminal voltage
        // by L*delta(i'). A tangent alone misses the nonlinear response
        // at other algebraic nodes. Match the predicted static flow
        // modulo range(Jq), where changes can be absorbed by new slopes.
        // Each correction is itself a zero-storage limit. Recheck actual
        // Q and its tangent before reusing this slope space.
        Vec target=sys.f, residual(c.size()), norm(c.size());
        const auto stored=sys.q;
        const auto dq=sys.dq;
        vector<bool> storage(c.size());
        for (auto [i,j,v] : dq) if (v) storage[i]=true;
        for (auto [i,j,v] : sys.df) {
            // Purely algebraic rows must still balance at the corner,
            // even if a small extrapolated component rounded to zero.
            if (storage[i]) target[i]+=v*limit[j];
            norm[i]+=std::abs(v)*(std::abs(x[j])+std::abs(limit[j]));
        }
        for (int pass=0; pass<32; ++pass) {
            ++stats.newton;
            double gain=damping(x,limit);
            for (int i=0; i<c.size(); ++i) x[i]+=gain*limit[i];
            evaluate(t);
            for (size_t k=0; k<dq.size(); ++k) {
                if (!(std::abs(dq[k].value-sys.dq[k].value)<=64*eps*std::abs(dq[k].value)))
                    throw Error("E_STEP",method_label()+" algebraic jump would change differential storage at "+
                                c.names[dq[k].row]);
            }
            bool balanced=true;
            for (int i=0; i<c.size(); ++i) {
                if (!(std::abs(stored[i]-sys.q[i])<=64*eps*std::abs(stored[i])))
                    throw Error("E_STEP",method_label()+" algebraic jump would change storage at "+c.names[i]);
                residual[i]=target[i]-sys.f[i];
                if (std::abs(residual[i])<=64*eps*(norm[i]+std::abs(target[i]))) residual[i]=0;
                else balanced=false;
            }
            if (balanced || !linear_limit(t,span,residual,Forcing::Residual,limit)) return true;
        }
        throw Error("E_STEP",method_label()+" nonlinear jump did not converge at "+number(t)+" s.");
    }

    double restart(double t, double& edge, Switches* switches, Meter& meter) {
        bool switched = switches && switches->advance(t,edge);
        if (switched) {
            // The private R stamp is frozen within a step. Rebind both
            // evaluators only after latching the new conductance.
            plan.emplace(c);
            plan->split_storage();
            if (direct) direct=std::make_unique<CompiledPlan>(c,CompiledPlanOptions{.split_storage=true});
            charge_correction.clear();
        }
        double span=edge-t;
        if (t==0) {
            evaluate(t);
            if (refined_start) for (auto d : channels)
                refine_channel(*d,x,tail,sys.f,currents);
        }
        Vec change=excitation(t,false);
        // An implicit derivative can jump at release even under a DC
        // drive, e.g. the frequency recovered from an integrator. The
        // startup limit must include the integrator's actual residual.
        bool changed=(corners.supported() || corners.conditional()) && corners.update(t,x,stats);
        bool compact_jump = changed && corners.conditional();
        if (!changed && !corners.supported() && !switched)
            changed=mixed_limit(t,span,change,implicit_rate && !t);
        if (switched || std::any_of(behavior_rates.begin(),behavior_rates.end(),
                        [t](const auto& r){ return r.at(t) != r.at(t,true); })) {
            x = project_event(c,x,t,stats,behavior_rates);
            std::fill(tail.begin(),tail.end(),0.);
            changed = true;
        }
        if (changed) {
            observations.sample_drops(meter,x,tail,past);
            if (mos.empty()) jump(t,x);
            else pending_jump = true;
            evaluate(t,false,true);
        }
        start_flow = sys.f;
        past.clear();
        // After resolving the jump, an O(rtol) trial amplifies charge
        // subtraction noise through L/h. Try the quadratic scale of the
        // first-step BE/trap defect, retaining every test and retry.
        return span*(compact_jump ? std::sqrt(c.opt.rtol) : c.opt.rtol);
    }

    vector<DampingHint> limits;
    vector<const Device*> bipolar, compact_mos;

    // Resolve model-local damping hints once. A junction with a series
    // resistor limits the internal junction voltage, not the pin voltage.
    void prepare_limits(const Device& d) {
        if (d.kind==Kind::D && !d.physics) {
            double n=d.model.diode().n;
            limits.push_back({DampingHint::Kind::Junction,d.pin[0],d.pin[1],.1*n,.45*n});
        }
        if (d.kind==Kind::NPN || d.kind==Kind::PNP) bipolar.push_back(&d);
        if (mos_drain(d) && (d.model.level==54 || d.model.uses_osdi())) compact_mos.push_back(&d);
        if (!d.physics || !d.physics->model->damping) return;
        auto pins=d.physics->resolved_pins;
        if (pins.empty()) resolve_physics_pins(d,pins);
        auto first=limits.size();
        d.physics->model->damping(d.physics->params,limits);
        for (size_t j=first; j<limits.size(); ++j) {
            auto& h=limits[j];
            if (h.pin_p>=0) h.pin_p=pins.at(h.pin_p);
            if (h.pin_n>=0) h.pin_n=pins.at(h.pin_n);
        }
    }

    // Bound only the trial move. Check the *undamped* correction for
    // convergence, and evaluate all laws again at the resulting bias.
    double damping(const Vec& state, const Vec& dx) const {
        double gain=1;
        for (auto d : bipolar) gain=std::min(gain,bipolar_damping(*d,state,dx));
        for (auto h : limits) {
            double step=get(dx,h.pin_p)-get(dx,h.pin_n);
            double allowed=h.scale;
            if (h.kind==DampingHint::Kind::Junction)
                allowed=std::max(allowed,h.knee-(get(state,h.pin_p)-get(state,h.pin_n)));
            else step=std::abs(step);
            if (step>allowed) gain=std::min(gain,allowed/step);
        }
        // The DC compact bounds apply to bias differences. A common-mode
        // translation of all four terminals needs no clipping.
        for (auto d : compact_mos) {
            double lo=get(dx,d->pin[0]), hi=lo;
            for (int pin : d->pin) {
                lo=std::min(lo,get(dx,pin));
                hi=std::max(hi,get(dx,pin));
            }
            double allowed=d->model.uses_osdi() ? .25 : 2;
            if (hi-lo>allowed) gain=std::min(gain,allowed/(hi-lo));
        }
        return gain;
    }

    DifferentialCharge differential;
    System origin;
    bool have_origin = false;
    vector<const Device*> zero_rs;
    vector<std::pair<const Device*,double>> series_contacts;
    bool compact = false, nonlinear_cap = false;
    Vec operands, charge_correction;
#ifdef MIRCH_OSDI
    vector<bool> cmg_contact;
    struct Drop { int pin, inner, row; };
    vector<Drop> cmg_drops;
#endif
    // Account for the operands of a cancelling compact charge only
    // once Newton has settled. Keep the independent KCL cap unchanged.
    void charge_operands() {
#ifdef MIRCH_BSIM4
        plan->bsim_charge_scale(operands);
#else
        operands.assign(c.nodes,0);
#endif
#ifdef MIRCH_OSDI
        if (!cmg_contact.empty()) {
            plan->add_cmg107_charge_scale(operands);
            for (auto [r,j,v] : sys.dq) if (r<c.nodes && cmg_contact[r])
                operands[r]+=std::abs(v*x[j]);
        }
#endif
    }

    // A current ramp contributes slope*h^2 to the first Euler charge.
    // Even a successful differential evaluation can then leave several
    // identical rounded points in the predictor. Try the existing bounded
    // alternative at once if every drive is below that charge resolution.
    bool unresolved_ramps(double h) const {
        if (drives.empty() || c.opt.given) return false;
        for (size_t i=0; i<drives.size(); ++i) {
            auto d=drives[i];
            if (d->kind!=Kind::I || (d->source.wave!=Wave::Pulse && d->source.wave!=Wave::PWL)) return false;
            const auto& q=past.front().q;
            double bias=std::abs(get(q,d->pin[0]))+std::abs(get(q,d->pin[1]));
            if (std::abs(slopes[i])*h*h>eps*bias) return false;
        }
        return true;
    }

    void solve(double end, const Formula& f, bool fresh) {
        if (fresh) have_origin=false;
        const auto& a = past[0];
        for (int i=0; i<c.size(); ++i) {
            double e = 0, p = 0, q = 0, v = 0, correction = 0;
            for (int j=1; j<int(past.size()); ++j) {
                double dx = (past[j].x[i]-a.x[i])+(past[j].tail[i]-a.tail[i]);
                // Both the history and the predictor go backwards
                // over the same accepted increments. Undo their
                // charge corrections even for the oldest point,
                // which contributes only to the predictor.
                const auto& fix=past[j-1].charge_correction;
                if (!fix.empty()) correction+=fix[i];
                double dq = (past[j].q[i]-a.q[i])-correction;
                e += f.pred[j]*dx;
                p += f.pred[j]*dq;
                if (!f.trapezoid && j < f.terms) {
                    q += f.d[j]*dq;
                    v += f.d[j]*dx;
                }
            }
            predicted_charge[i]=p;
            prediction[i]=e;
            x[i]=a.x[i]+e;
            tail[i] = 0;
            history[i] = f.trapezoid ? (accepted_rate.empty() ? a.flow[i] : -accepted_rate[i]) : q/f.h;
            dense[i] = v/f.h;
        }
        // In a storage-free row, F_old is exactly zero by KCL. Carrying
        // its roundoff into the next constraint alternates the residual.
        // At diode commutation a one-tick correction then looks like a
        // voltage spike of order L*residual/h between series windings.
        if (f.trapezoid) {
            if (winding_only) {
                std::fill_n(history.begin(),c.nodes,0.);
                for (int i : constraints) history[i]=0;
            } else for (int i : algebraic_kcl) history[i]=0;
#ifdef MIRCH_OSDI
            // CMG107's auxiliary contact equation is algebraic. Projecting
            // an instantaneous current can leave a small KVL residual here.
            // Trap must not feed it back as fictitious displacement current.
            for (const auto& drop : cmg_drops) history[drop.row]=0;
#endif
            for (auto d : behavior_constraints) history[d->branch]=0;
            branch_kcl.clear_rows(history);
            linear.balance_floating(history);
        }
        plan->add_storage(dense,history);
        differential.clear();
        charge_correction.clear();
        bool average = false;
        double update=infinity, prior_update=infinity, prior_residual=infinity, gain=1;
        // The derivative and predictor use the same accepted flux
        // changes. Evaluate each constitutive integral only once.
        for (auto d : coils) {
            int i = d->branch;
            predicted_charge[i] = 0;
            for (int j=1; j<int(past.size()); ++j) {
                double dq = flux_change(*d,j);
                predicted_charge[i] += f.pred[j]*dq;
                if (!f.trapezoid && j<f.terms) history[i] += f.d[j]*dq/f.h;
            }
        }
        int failing = 0;
        double residual = 0;
        auto* log = profile ? profile->log : nullptr;
        for (int pass=0; pass<16; ++pass) {
            if (log) log->trial = {0,pass+1,update,{}};
            ++stats.newton;
            // Both exits below require pass > 0. Only the initial
            // extrapolation may use a CMG tangent. At a restart even
            // the first pass uses the full device laws.
            if (!stats.dc_floating.empty()) stacks.project(x);
            // The first trial starts with the accepted physical stamp.
            // Save its tangent for tiny steps by exchanging the buffers.
            // Later passes or retries may have overwritten sys already.
            // Once saved, origin remains valid until a step is accepted.
            // A floating nonlinear capacitor can move by volts while
            // its terminal difference changes below one common-mode
            // ulp. At a biased bipolar junction even a modest ramp
            // can put the change in transit charge below one ulp of Q.
            // Apply the same checked tangent integral as for MOS.
            if ((compact || nonlinear_cap || gate_bias.bare_rectifier()) && !average &&
                (pass==3 || f.h<=std::cbrt(eps)*a.t)) {
                if (!have_origin) {
                    if (fresh && pass==0) std::swap(sys,origin);
                    else {
                        TransientTimer timer(profile ? &profile->device : nullptr);
                        plan->evaluate(a.x,a.t,origin);
                    }
                    have_origin=true;
                }
                average = true;
            }
            evaluate(end,!average && pass==0 && past.size()>1);
            for (int i=0; i<c.size(); ++i) {
                dense[i] = (x[i]-a.x[i])+(tail[i]-a.tail[i]);
                rhs[i] = sys.q[i]-a.q[i];
                scale[i] = 0;
            }
            plan->add_storage(dense,rhs);
            if (!low.empty()) {
                for (int i=0; i<c.size(); ++i) {
                    auto diff=detail::DoubleDouble(x[i],tail[i])-detail::DoubleDouble(a.x[i],a.tail[i]);
                    low[i]=(diff.hi-dense[i])+diff.lo;
                }
                plan->add_storage(low,rhs);
            }
            if (average) {
                charge_correction=rhs;
                differential.apply(c,*plan,origin,sys,a.x,x,dense,rhs,false,f.alpha,low);
                for (int i=0; i<c.size(); ++i)
                    charge_correction[i]=rhs[i]-charge_correction[i];
            }
            operands.clear();
            if (pass>=3 && !coupled_flux.empty()) refine_flux(f,pass==3);
            for (auto d : coils) {
                int i = d->branch;
                rhs[i] = flux_change(*d,0);
                scale[i] = f.alpha*std::abs(rhs[i]) + std::abs(history[i]);
            }
            for (auto [i,j,v] : sys.df) scale[i] += std::abs(v*x[j]);
            // A strongly conducting floating MOS channel can span only a
            // few voltage ulps. Re-evaluate its actual I(V) with the
            // same compensated terminal differences used for storage.
            // Refine the current scale as well as the physical KCL test.
            Vec refined;
            if (pass>=3 && !channels.empty()) {
                refined.resize(c.nodes);
                for (auto d : channels)
                    refine_channel(*d,x,tail,sys.f,currents,&refined);
            }
            bool near_cutoff=gate_bias.correct(x,sys.f,&currents,a.t,f.h,
                pass>=3 ? &tail : nullptr,nullptr,average && pass>0 ? &tail : nullptr);
            double worst = 0;
            for (int i=0; i<c.size(); ++i) {
                double dynamic = f.alpha*rhs[i] + history[i];
                if (!trial_rate.empty()) trial_rate[i]=dynamic;
                rhs[i] = -sys.f[i] - dynamic;
                double q_error = differential(i) ? 0 : 64*eps*f.alpha*(std::abs(a.q[i])+std::abs(sys.q[i]));
                double roundoff = 64*eps*scale[i] + q_error;
                // Residual units are A for KCL and V for voltage constraints.
                double floor = c.opt.atol * (i<c.nodes ? 1e-3 : 1);
                double budget = .01*(floor + c.opt.rtol*std::abs(sys.f[i])) + roundoff;
                // A residual below the usual absolute KCL tolerance
                // can still reverse the winding current in the last
                // ticks of channel conduction. Resolve its sign down to
                // the rounding floor before the one-tick projection.
                if (!commutating.empty() && commutating[i] && dynamic==0)
                    budget=std::min(budget,.01*floor*std::sqrt(eps)+roundoff);
                double kcl = infinity;
                if (i<c.nodes) {
                    if (compact && update<=.1 && !differential(i) && std::abs(rhs[i])>budget) {
                        if (operands.empty()) charge_operands();
                        // The source-charge subtraction has up to four
                        // terminal terms, including grounded electrodes.
                        budget+=4*eps*f.alpha*operands[i];
                    }
                    kcl = .5*(floor + c.opt.rtol*(currents[i]+std::abs(dynamic)))
                         + q_error;
                }
                double limit = std::min(budget,kcl);
                double ratio = std::abs(rhs[i])/limit;
                if (!std::isfinite(ratio) || !std::isfinite(x[i]) || !std::isfinite(limit))
                    throw Error("E_NEWTON","Nonfinite candidate at "+c.names[i]);
                if (ratio>worst) {
                    worst=ratio;
                    failing=i;
                    residual=rhs[i];
                    if (log) log->trial.balance = {i,-rhs[i],budget,kcl,roundoff,
                        a.x[i],x[i],a.q[i],sys.q[i],sys.f[i],dynamic,differential(i)};
                }
            }
            // Charge differences on tiny steps already include the
            // low bits of the Newton displacement. The static part of
            // the same linearization needs them too. An ulp across a
            // 1 mOhm contact is enough to stall an otherwise converged
            // supply-current update. Change only the correction RHS,
            // preserving both physical tests above. Undo the MOS current
            // correction here so that J*tail accounts for it just once.
            if (average && pass>0) {
                for (int i=0; i<int(refined.size()); ++i) rhs[i]+=refined[i];
                for (auto [i,j,v] : sys.df) rhs[i]-=v*tail[j];
                // The voltage-law stamp forms (Vp - Vn) - output. A
                // floating driver near a rail can lose the whole gate
                // update in the first subtraction. Recover its low part
                // too, or C/h turns the same lost bits into a fresh
                // displacement-current correction at every iteration.
                for (auto d : behavior_constraints)
                    rhs[d->branch]-=detail::DoubleDouble::sum(get(x,d->pin[0]),-get(x,d->pin[1])).lo;
            }
            // A one-tick step at high bias can have identical rounded
            // endpoint voltages while charging a capacitor. Apply KVL to
            // the increments as well as checking the absolute residual
            // above. Only the affine constraints have known increments.
            // In a winding-only network a held-current projection may
            // round KVL at a large common voltage. With no nodal storage
            // absolute KVL safely removes the offset as that voltage falls.
            if (!winding_only) for (auto d : voltage) {
                auto [p,n,u,v]=d->pin;
                int i=d->branch;
                double drive=d->kind==Kind::E ? d->value*(get(dense,u)-get(dense,v)) :
                             d->kind==Kind::H ? d->value*dense[d->control] :
                             d->kind==Kind::R ? d->value*dense[i] : f.h*voltage_rate[i];
                rhs[i]=drive-(get(dense,p)-get(dense,n));
            }
            // At a resistive junction an ulp lost in (Vp - Vn) - Vj
            // can flip the branch correction by ulp/Rs on every retry.
            // On stalls form the entire affine drop in two words,
            // including the product remainder. Only replace the Newton
            // drive. Acceptance still uses the original terminal stamp.
            if (average && pass>=3) for (auto [d,r] : series_contacts) {
                auto v=[&](int i){return detail::DoubleDouble(get(x,i),get(tail,i));};
                auto drop=v(d->pin[0])-v(d->pin[1])-v(d->physics_start)-v(d->branch)*r;
                rhs[d->branch]=-drop.hi;
            }
            // An ideal junction contact also fixes an affine voltage
            // difference. Repeatedly rounding its absolute drop injects
            // C*ulp/h as the step shrinks. Use increments for Newton,
            // preserving the absolute KVL test above.
            if (average) for (auto d : zero_rs) {
                rhs[d->branch]=dense[d->physics_start]-(get(dense,d->pin[0])-get(dense,d->pin[1]));
                // Remove drift using both parts of a compensated
                // accepted state, never a rounded terminal drop.
                if (a.t>0 || refined_start) {
                    auto v=[&](int i){return detail::DoubleDouble(get(a.x,i),get(a.tail,i));};
                    auto drift=v(d->pin[0])-v(d->pin[1])-v(d->physics_start);
                    rhs[d->branch]-=drift.hi;
                }
            }
#ifdef MIRCH_OSDI
            // CMG107 stores each contact voltage as a separate unknown.
            // A rounded terminal subtraction can make KVL corrections
            // alternate by an ulp even as h tends to zero. Across a
            // small supply contact that contaminates the first current
            // defect at a corner. Solve KVL on the same increments as Q.
            // Include the accepted offset so errors cannot accumulate.
            // Keep the original absolute residual test above.
            for (auto [pin,inner,row] : cmg_drops) {
                double offset = ((get(a.x,pin)-a.x[inner])-a.x[row]) +
                    ((get(a.tail,pin)-a.tail[inner])-a.tail[row]);
                rhs[row] = (get(dense,pin)-dense[inner])-dense[row]+offset;
            }
#endif
            // Keep the prescribed winding current in increments too.
            // Rounding the island sum first creates a spurious L*ulp(I)/h
            // common-mode drive across the compact body network.
            if (compact && corners.fixes_current()) corners.current_constraints(rhs,&dense,f.h);
            if (gate_bias.bare_rectifier()) branch_kcl.balance(x,tail,rhs);
            else if (average) branch_kcl.increments(dense,rhs);
            driven_kcl.apply(rhs,&dense,a.t,f.h);
            // Never accept the extrapolation without a correction.
            // A sub-tolerance initial seed can drive a full swing.
            // At cutoff a sub-tolerance current can move the floating
            // node by volts. Test the new correction before accepting.
            if (pass > 0 && worst <= 1 && update <= .1 && !near_cutoff) {
                trial_residual = worst;
                return;
            }
            {
                TransientTimer timer(profile ? &profile->linear : nullptr);
                // Retain modified Newton only while both tests improve.
                if (near_cutoff && gate_bias.constrained_winding()) {
                    System reduced=sys;
                    gate_bias.eliminate(reduced,rhs);
                    linear.solve(c,reduced,f.alpha,rhs,stats,x,end);
                } else if (pass%2 && gain==1 && update<prior_update && worst<prior_residual)
                    linear.resolve(rhs,stats,&x);
                else linear.solve(c,sys,f.alpha,rhs,stats,x,end);
            }
            prior_residual=worst;
            prior_update=update;
            update = 0;
            for (int i=0; i<c.size(); ++i)
                update = std::max(update,std::abs(rhs[i])/tol(i,x[i]));
            if (log) log->trial.update = update;
            if (pass > 0 && worst <= 1 && update <= .1 && gate_bias.resolved(rhs)) {
                trial_residual = worst;
                return;
            }
            gain=damping(x,rhs);
            // A fixed C or L can have a large DC offset and a physical
            // displacement smaller than one ulp on a short step. Keep
            // that displacement in the storage term and its history.
            // On stalls the channel drop uses both parts of this sum.
            for (int i=0; i<c.size(); ++i) {
                double a=x[i], b=gain*rhs[i]+tail[i], sum=a+b;
                tail[i]=std::abs(a)>=std::abs(b) ? (a-sum)+b : (b-sum)+a;
                x[i]=sum;
            }
        }
        throw Error("E_NEWTON",method_label()+" Newton did not converge at "+c.names[failing]+
                    ", residual "+number(residual)+", scaled update "+number(update)+".");
    }

    double defect(const Formula& f, bool& roundoff_limited) {
        // First after each corner, estimate the difference between
        // backward Euler and a trapezoidal charge update. Map the
        // current discrepancy through the last Newton matrix.
        if (past.size()==1) {
            for (int i=0; i<c.size(); ++i)
                rhs[i] = .5*(sys.f[i]-start_flow[i]);
            // Both updates impose the same algebraic constraints. A
            // rounded KVL residual divided by a small contact resistance
            // is not a current defect.
            for (int i : constraints) rhs[i]=0;
            for (auto d : behavior_constraints) rhs[d->branch]=0;
            branch_kcl.clear_rows(rhs);
            driven_kcl.clear(rhs);
            if (gate_bias.constrained_winding()) for (int i : algebraic_kcl) rhs[i]=0;
            {
                TransientTimer timer(profile ? &profile->linear : nullptr);
                linear.resolve(rhs,stats);
            }
            double worst = 0;
            for (int i : dynamic) {
                double ref = contact_scale.magnitude(i,past[0].x,x,std::abs(x[i]));
                worst = std::max(worst,std::abs(rhs[i])/tol(i,ref));
            }
            // Even a sub-tolerance voltage across a low-R contact can
            // carry a resolved current. Check the projected correction
            // in amperes before a long first step smears its transient.
            for (const auto& d : c.devices) if (d.kind==Kind::R) {
                if (int i=d.branch; i>=0) {
                    double amp=std::max(std::abs(past[0].x[i]),std::abs(x[i]));
                    worst=std::max(worst,std::abs(rhs[i])/tol(i,amp));
                } else {
                    int p=d.pin[0], n=d.pin[1];
                    auto drop=[&](const Vec& u){return std::abs(get(u,p)-get(u,n));};
                    double ref=std::max(drop(past[0].x),drop(x));
                    double noise=64*eps*(std::abs(get(x,p))+std::abs(get(x,n)));
                    double budget=1e-3*c.opt.atol*d.value+c.opt.rtol*ref+noise;
                    worst=std::max(worst,drop(rhs)/budget);
                }
            }
            // At turn-on I grows quadratically. Euler returns the
            // average winding voltage, so even an arbitrarily short
            // next step sees half the first voltage swing as a defect.
            // Leave room for both that error and the predictor.
            return gate_bias.constrained_winding() ? 8*worst : worst;
        }
        const auto& a = past[0].x;
        auto allowance = [&](int i) {
            double ref = std::max(std::abs(a[i]),std::abs(x[i]));
            double limit = tol(i,contact_scale.magnitude(i,a,x,ref));
            // As in SDIRK2, an implicit rate internal to a current
            // law can be checked by its integrated defect in volts.
            if (!rate_inputs.empty()) {
                auto [p,n]=rate_inputs[i];
                if (p>=0 || n>=0)
                    limit=std::max(limit,(c.opt.atol+c.opt.rtol*std::abs(get(a,p)-get(a,n)))/f.h);
            }
            return limit;
        };
        double worst = 0;
        // Compare increments before adding the common DC bias. Keep
        // the low bits for fixed storage and each projected guard.
        for (int i=0; i<c.size(); ++i)
            prediction[i] = (x[i]-a[i])+(tail[i]-past[0].tail[i])-prediction[i];
        for (int i : dynamic) {
            double error = std::abs(prediction[i]);
            double limit = allowance(i);
            worst = std::max(worst,error/limit);
        }
        {
            // Extrapolate nonlinear Q independently of x, including
            // fixed storage. By default keep the full projected response
            // by cancelling the local factor at return.
            for (int i=0; i<c.size(); ++i) {
                rhs[i] = sys.q[i] - past[0].q[i];
                if (!charge_correction.empty()) rhs[i]+=charge_correction[i];
                rhs[i] -= predicted_charge[i];
            }
            plan->add_storage(prediction,rhs);
            for (auto d : coils) {
                int i = d->branch;
                rhs[i] = flux_change(*d,0) - predicted_charge[i];
            }
            for (double& v : rhs) v*=f.alpha;
            {
                TransientTimer timer(profile ? &profile->linear : nullptr);
                linear.resolve(rhs,stats);
            }
            // Compare solutions of the same differentiated KCL. A
            // prescribed current through an inductor fixes the island
            // voltage analytically. Its Q predictor error divided by h
            // is not a defect in the projected voltage.
            if (corners.projects_voltage()) {
                std::fill(dense.begin(),dense.end(),0);
                for (auto [i,j,v] : sys.df) dense[i] += v*rhs[j];
                corners.project_voltage_error(past[0].t+f.h,x,sys,rhs,dense,stats);
            }
#ifdef MIRCH_BSIM4
            // For smooth Q the predictor misses by h*r[k] times
            // the BDF derivative error. Projecting alpha times this
            // difference through the Newton matrix therefore gives
            // alpha*h*r[k] times the local endpoint error. Use that
            // scale only for private BSIM4 contacts at full order.
            // Omit the extra +1 in 1/local for stiff modes and cap
            // the extrapolation span at its uniform-grid value when
            // shrinking. The state test above still covers each node.
            if (f.k==5 && !bsim_contacts.empty()) {
                double scale=1/(f.alpha*f.h*std::min(f.r[f.k],f.k+1.));
                for (auto [start,count] : bsim_contacts)
                    for (int i=start; i<start+count; ++i) rhs[i]*=scale;
            }
#endif
            // On Q(t)=a*t^3 the raw trap residual is -a*h^2, while
            // the quadratic predictor misses by a*h^3*r[1]*r[2].
            // Our projected RHS includes 2/h. Convert it to an endpoint
            // estimate before testing unobserved converter states. Never
            // divide by more than the uniform-grid ratio. Keep the
            // independent state test above even on a stiff trajectory.
            double ratio = f.trapezoid && f.k==2 ? std::min(12.,2*f.r[1]*f.r[2]) : 1;
            for (int i : dynamic) {
                double limit = allowance(i);
                double response = std::abs(rhs[i])/(limit*f.local);
                if (!trap_endpoint.empty() && trap_endpoint[i]) response /= ratio;
                if (!std::isfinite(response)) throw Error("E_STEP","Nonfinite projected defect");
                worst = std::max(worst,response);
            }
        }
        // For regenerative modes, compare defect to increment. A
        // tolerance based on the common-mode voltage can lose the
        // entire growing component. On linear controlled networks
        // project differences through the static Jacobian first.
        // The gate test uses alpha*h times the extrapolation error.
        // Propagate the displacement scale through that same operator.
        // Its one-norm includes the new sample and the implicit weight
        // of past[0]. At uniform spacing it is 8 for a quadratic and
        // 64 for degree five, before multiplication by alpha*h.
        double a0=1, predictor_norm=1;
        for (int i=1; i<int(past.size()); ++i) {
            a0 -= f.pred[i];
            predictor_norm += std::abs(f.pred[i]);
        }
        predictor_norm += std::abs(a0);
        double relative=.2*std::sqrt(c.opt.rtol);
        double predict=f.alpha*f.h;
        double roundoff_error=0;
        for (const auto& [p,n,compact,swing,mean_step] : controls) {
            auto drop = [&](const Vec& u){ return get(u,p)-get(u,n); };
            double s = drop(a), b = drop(x);
            // A near-ground compact gate shares a terminal-charge
            // subtraction with all electrodes. Its source and drain
            // may have a large bias even when this drop is near zero.
            double operands = std::abs(get(x,p))+std::abs(get(x,n));
            if (compact) {
                operands=0;
                for (int pin : compact->pin) operands+=std::abs(get(x,pin));
            }
            double floor = 64*eps*operands;
            double limit = floor + .02*c.opt.rtol*c.opt.atol + c.opt.rtol*std::abs(b-s);
            // Below eps*operands/relative a single voltage ulp can
            // exceed the requested fraction of a compact displacement.
            // Keep the absolute cap even for an ill-conditioned stencil.
            double noise=compact ? eps*operands/relative*predictor_norm*predict : 0;
            if (compact) limit += std::min(.05*c.opt.atol,std::max(relative*swing,noise));
            double guard=predict*std::abs(drop(prediction))/limit;
            if (noise>relative*swing) roundoff_error=std::max(roundoff_error,guard);
            worst=std::max(worst,guard);
        }
        for (auto d : return_controls) {
            // An explicit contact tied to a prescribed rail sets its free
            // terminal through V−Vrail=±R*I. Test motion across the contact
            // and its current independently of the nodal charge rate.
            int i=d->branch;
            double resistance=d->value;
            double change=resistance*((x[i]-a[i])+(tail[i]-past[0].tail[i]));
            double limit=64*eps*std::abs(resistance*x[i])+
                         .02*c.opt.rtol*c.opt.atol+c.opt.rtol*std::abs(change);
            worst=std::max(worst,predict*std::abs(resistance*prediction[i])/limit);
            double current=1e-3*c.opt.atol+c.opt.rtol*std::max(std::abs(a[i]),std::abs(x[i]));
            worst=std::max(worst,std::abs(prediction[i])/current);
        }
        if (controlled) {
            // A tangent can misinterpret the curvature of a clamping
            // diode as error even with nearly constant net KCL current.
            // Extrapolate the actual nonlinear net current instead.
            Vec change(c.nodes), err(c.nodes);
            if (nonlinear) {
                for (int i=0; i<c.nodes; ++i) if (sensors[i]) {
                    change[i]=err[i]=sys.f[i]-past[0].flow[i];
                    for (size_t j=1; j<past.size(); ++j)
                        err[i]-=f.pred[j]*(past[j].flow[i]-past[0].flow[i]);
                }
            } else {
                for (auto [i,j,v] : sys.df) if (i<c.nodes) {
                    change[i] += v*(x[j]-a[j]);
                    err[i] += v*prediction[j];
                }
            }
            // A current-controlled source senses a branch unknown.
            for (int i=c.nodes; i<c.size(); ++i) if (sensors[i]) {
                double budget=64*eps*std::abs(x[i])+2e-5*c.opt.rtol*c.opt.atol+
                              c.opt.rtol*std::abs(x[i]-a[i]);
                worst=std::max(worst,(f.alpha*f.h)*std::abs(prediction[i])/budget);
            }
            for (int i=0; i<c.nodes; ++i) if (sensors[i]) {
                double budget = 64*eps*scale[i] + 2e-5*c.opt.rtol*c.opt.atol +
                                c.opt.rtol*std::abs(change[i]);
                worst = std::max(worst,(f.alpha*f.h)*std::abs(err[i])/budget);
            }
        }
        // A gate can turn on just as its drain falls to zero. The
        // channel current then vanishes at both ends of the step. Bound
        // the unresolved turn-on region by the square-law current floor.
        for (auto d : channels) {
            double u = level1_bias(*d,a).over, v = level1_bias(*d,x).over;
            if ((u>0)==(v>0)) continue;
            double beta=d->model.kp*d->w/d->l;
            double scale=std::sqrt(2e-3*c.opt.atol/beta);
            double peak=std::max(u,v);
            // On adjacent timestamps the first conducting sample can
            // already exceed the absolute current floor. With no body
            // effect or reversal, overdrive is affine on the chord.
            // Bound its entire channel current by the saturation law
            // including modulation. Require it to fit within 1% of the
            // relative KCL allowance at *both* terminals, excluding the
            // channel itself. State and charge defects still apply.
            if (peak>scale && !d->model.gamma && f.h==std::nextafter(past[0].t,infinity)-past[0].t) {
                int p=d->pin[0], n=d->pin[2];
                auto drop=[&](const Vec& y) { return get(y,p)-get(y,n); };
                if (std::signbit(drop(a))==std::signbit(drop(x))) {
                    double bias=std::max(std::abs(drop(a)),std::abs(drop(x)));
                    double amp=.5*beta*peak*peak*(1+d->model.lambda*bias);
                    double limit=infinity;
                    for (int i : {p,n}) if (i>=0)
                        limit=std::min(limit,.01*c.opt.rtol*(currents[i]-amp));
                    if (amp<=limit) continue;
                }
            }
            worst=std::max(worst,peak/(scale*f.local));
        }
        roundoff_limited=roundoff_error>0 && roundoff_error==worst;
        return worst*f.local;
    }

    // The resonant frequency of a winding and reverse-biased diode
    // changes with amplitude. Compare endpoint capacitance with the
    // secant of the same private Q(V) across this accepted step. A
    // large difference warns of distortion even on a resolved swing.
    // Tighten the PI target from 1/6 to 1/96 as that discrepancy
    // approaches 4%. Keep the actual acceptance tests unchanged.
    double rectifier_scale(const vector<bool>& junction) const {
        double bend=0;
        const auto& a=past.front();
        for_each_dq(sys,[&](int i, int j, double cap) {
            if (i!=j || !junction[i] || x[i]>=0 || cap<=0) return;
            double dv=x[i]-a.x[i], dq=sys.q[i]-a.q[i];
            double floor=64*eps*(std::abs(sys.q[i])+std::abs(a.q[i]));
            if (std::abs(dv)>c.opt.atol && std::abs(dq)>floor)
                bend=std::max(bend,std::abs(1-cap*dv/dq));
        });
        double ratio=std::min(bend/.04,1.);
        return 6+90*ratio*ratio*ratio*ratio;
    }

    // Interpolate x on the nodes of the degree-k charge polynomial.
    void interpolate_at(const Formula& f, double u) {
        dense = x;
        for (int m=0; m<f.k; ++m) {
            double w = f.weight(m,u);
            for (int i=0; i<c.size(); ++i)
                dense[i] += w*(past[m].x[i]-x[i]);
        }
    }

    // Recheck differentiated KCL at the rounded, projected endpoint.
    void check_prescribed(double t, const Vec& rate) {
        rhs=sys.f;
        for_each_dq(sys,[&](int i,int j,double v) { rhs[i]+=v*rate[j]; });
        for (int i=0; i<c.nodes; ++i) {
            double limit=.5*(1e-3*c.opt.atol+c.opt.rtol*(currents[i]+std::abs(sys.f[i])));
            if (!std::isfinite(limit) || !(std::abs(rhs[i])<=limit))
                throw Error("E_RESIDUAL","Projected current residual "+number(rhs[i])+" A at "+
                            c.names[i]+" at "+number(t)+" s, limit "+number(limit)+" A."+
                            bsim_stall_context(c,past.front().x,-1));
        }
    }

    // The trapezoidal current recurrence can retain an alternating
    // component even when Q is smooth. Decreasing h then preserves the
    // oscillation and can drive the current predictor to a one-tick
    // step. Recover instantaneous currents at fixed storage voltages.
    // A failed recovery leaves the original rejection in force.
    bool project_probe(double t, double span, const System* incoming=nullptr) {
        Vec limit(c.size()), rate;
        try {
            if (!linear_limit(t,span,excitation(t,true),Forcing::Absolute,limit,&rate,incoming)) return false;
        } catch (const Error& e) {
            if (e.code=="E_STEP" || e.code=="E_SINGULAR" || e.code=="E_BACKWARD") return false;
            throw;
        }
        // Only algebraic variables may move. Require every node
        // correction to fit the ordinary algebraic zero test first.
        for (int i=0; i<c.nodes; ++i)
            if (!(std::abs(limit[i])<=.02*tol(i,x[i]))) return false;
        // Explicit zero partials include contact auxiliaries. Freeze
        // any column that contributes to charge at either endpoint.
        for_each_dq(sys,[&](int, int j, double v) { if (v!=0) limit[j]=0; });
        Vec before=x, stored=sys.q;
        for (int i=0; i<c.size(); ++i) x[i]+=limit[i];
        evaluate(t);
        bool valid=sys.q==stored;
        rhs=sys.f;
        for_each_dq(incoming ? *incoming : sys,[&](int i, int j, double v) {
            if (v!=0) {
                valid &= limit[j]==0;
                rhs[i]+=v*rate[j];
            }
        });
        for (int i=0; i<c.size(); ++i) {
            double budget = i<c.nodes ? .5*(1e-3*c.opt.atol+c.opt.rtol*(currents[i]+std::abs(sys.f[i])))
                                      : .01*c.opt.atol+64*eps*scale[i];
            valid &= std::isfinite(budget) && std::abs(rhs[i])<=budget;
        }
        if (!valid) {
            x=std::move(before);
            evaluate(t);
        }
        return valid;
    }

    bool resolved_reversal() const {
        if (!mos.empty() || !have_origin || sys.csc || origin.csc || differential.empty())
            return false;
        bool reversal=false;
        for (int i=0; i<c.nodes; ++i) {
            if (!differential(i)) return false;
            reversal |= differential.reversal(i);
        }
        return reversal;
    }

    // At an intrinsic BSIM4 reversal Q stays continuous while its
    // tangent can jump. On a resolved short interval use the arriving
    // tangent with the endpoint conduction stamp to recover the other
    // one-sided source currents. Keep the departing solution unchanged.
    // Require the checked split charge integral and the smooth current
    // prediction on the arriving side. MOS terminal rates use a separate
    // recurrence which has no two-sided projection here.
    Vec reversal_limit(double end, double span, const Formula& f, double& error) {
        System incoming=sys;
        incoming.dq=origin.dq;
        Vec departing=x, arriving;
        if (project_probe(end,span,&incoming) &&
            std::equal(x.begin(),x.begin()+c.nodes,departing.begin())) {
            auto readings=observations.values(end,x,tail,sys,{});
            bool alternating;
            double smooth=observations.defect(f,past,readings,alternating);
            if (smooth<=1) {
                arriving=x;
                error=smooth;
            }
        }
        x=std::move(departing);
        evaluate(end);
        return arriving;
    }

    void prescribed_current(MosState& value) const {
        value.rate = value.point.displacement(*corners.prescribed_rate());
    }

    // Match the derivative of the projected ammeter or the Newton residual.
    // A rejected trial never becomes history. For trap keep the previous
    // displacement separately, even when hidden by large conduction.
    void rates(const Formula& f, vector<MosState>& values) {
        if (values.empty()) return;
        const auto& a=past.front();
        if (corners.prescribed_rate()) {
            for (auto& value : values) prescribed_current(value);
        } else for (int j=0; j<(f.trapezoid ? 1 : f.terms); ++j) {
            const auto& v=j ? past[j].x : x;
            const auto& low=j ? past[j].tail : tail;
            for (int k=0; k<c.size(); ++k)
                dense[k]=(v[k]-a.x[k])+(low[k]-a.tail[k]);
            for (size_t m=0; m<values.size(); ++m) {
                const auto& point=j ? past[j].mos[m].point : values[m].point;
                auto delta=mos_delta(a.mos[m].point,point,dense);
                for (int k=0; k<4; ++k) {
                    double rate=(j ? f.d[j]/f.h : f.alpha)*delta[k];
                    if (f.trapezoid) rate-=a.mos[m].rate[k];
                    values[m].rate[k]+=rate;
                }
            }
        }
        if (past.size()!=1) return;
        // A prescribed slope gives the departing current directly.
        // Otherwise estimate it from the first backward Euler secant.
        for (size_t m=0; m<values.size(); ++m) {
            auto& start=past.front().mos[m];
            if (corners.prescribed_rate()) prescribed_current(start);
            else start.rate=values[m].rate;
            MosPoint::Pins right;
            for (int k=0; k<4; ++k) right[k]=start.current(k);
            auto& d=*observations.transistors[m];
            pending_jump |= right!=mos.current(d);
            mos.projected(d,right);
        }
        if (std::exchange(pending_jump,false)) jump(a.t,a.x);
    }

    void interpolate(const Formula& f, double end, const vector<MosState>& values, Meter& meter) {
        auto currents_at = [&](double u) {
            for (size_t m=0; m<values.size(); ++m) {
                MosPoint::Pins value;
                for (int k=0; k<4; ++k) {
                    double y=values[m].current(k);
                    value[k]=y;
                    if (u<1) for (int i=0; i<f.k; ++i)
                        value[k]+=f.weight(i,u)*(past[i].mos[m].current(k)-y);
                }
                mos.projected(*observations.transistors[m],value);
            }
        };
        constexpr int pieces = 16;
        double last = past[0].t;
        for (int j=1; j<pieces; ++j) {
            double u = double(j)/pieces, t = past[0].t+u*f.h;
            if (t <= last || t >= end) continue;
            last = t;
            interpolate_at(f,(t-past[0].t)/f.h);
            currents_at((t-past[0].t)/f.h);
            observations.sample_drops(meter,x,tail,past,&f,(t-past[0].t)/f.h,&dense);
            sample(t,dense);
        }
        currents_at(1);
        observations.sample_drops(meter,x,tail,past);
        sample(end,x);
    }

    double trial_residual = 0;

public:
    BDF(const Circuit& c, Stats& s, const Sample& output, const Sample& right, TransientProfile* timing,
        MosSamples& observer, const vector<BehaviorRate>& known)
        : c(c), stats(s), profile(timing), sample(output), jump(right), mos(observer), behavior_rates(known),
          plan(std::in_place,c), tail(c.size()), x(c.size()),
          prediction(c.size()), predicted_charge(c.size()), history(c.size()), rhs(c.size()), currents(c.size()),
          scale(c.size()), dense(c.size()) {
        stats.method = trap ? "trap" : "bdf";
        stats.bdf_order_limit=trap ? 2 : 5;
        bool behavioral_current=false;
        for (int i=0; i<c.nodes; ++i) dynamic.push_back(i);
        for (const Device& d : c.devices) {
            if (d.kind==Kind::C && d.pin[0]>=0 && d.pin[1]>=0) low.resize(c.size());
            if (d.kind==Kind::K) {
                double m=mutual_inductance(c,d);
                for (int k : {0,1}) {
                    const auto& coil = c.devices[d.windings[k]];
                    auto& terms = coupled_flux[coil.branch];
                    if (terms.empty()) terms.emplace_back(coil.branch,-coil.value);
                    terms.emplace_back(c.devices[d.windings[1-k]].branch,-m);
                }
            }
            if (d.kind==Kind::L || nonlinear_coil(d)) {
                if (!trap) windings.push_back({&d});
                if (nonlinear_coil(d)) coils.push_back(&d);
                dynamic.push_back(d.branch);
            }
            if (d.kind==Kind::V || d.kind==Kind::E || d.kind==Kind::H ||
                (d.kind==Kind::R && d.branch>=0)) {
                constraints.push_back(d.branch);
                if (d.source.wave!=Wave::Sin) voltage.push_back(&d);
            }
            if (d.kind==Kind::G || d.kind==Kind::E || d.control>=0) controlled=true;
            if (!corners.supported() && d.source.wave==Wave::Sin) project_sine=true;
            prepare_limits(d);
#ifdef MIRCH_BSIM4
            if (d.bsim_count) bsim_contacts.emplace_back(d.bsim_start,d.bsim_count);
#endif
#ifdef MIRCH_OSDI
            if (d.model.level==107 && d.osdi_count==4) {
                if (cmg_contact.empty()) cmg_contact.resize(c.nodes);
                cmg_contact[d.osdi_start]=cmg_contact[d.osdi_start+1]=true;
                for (int j : {0,1})
                    cmg_drops.push_back({d.pin[2*j],d.osdi_start+j,d.osdi_start+2+j});
            }
#endif
            compact |= d.model.level==54 || d.model.uses_osdi();
            if (junction_diode(d) && junction_storage(d)) {
                nonlinear_cap = true;
                if (double r=junction_resistance(d,c.opt.temp_c+273.15))
                    series_contacts.emplace_back(&d,r);
                else zero_rs.push_back(&d);
            }
            nonlinear_cap |= voltage_cap(d) || (d.model.bipolar && d.model.bipolar->stores_charge());
            if (mos_drain(d) && d.model.level==1 && !d.physics) channels.push_back(&d);
            nonlinear |= mos_drain(d) || d.kind==Kind::D || d.kind==Kind::NPN ||
                         d.kind==Kind::PNP || d.physics!=nullptr;
            if (d.physics && d.physics->behavior)
                if (auto law=d.physics->model->build.target<BehaviorLaw>()) {
                    behavioral_current |= law->branch<0;
                    // B voltage outputs impose algebraic KVL. Even an
                    // idt or ddt has its storage on a separate state row.
                    // Keep the KVL residual out of trap history and the
                    // restart defect, while checking it in every solve.
                    if (d.branch>=0) behavior_constraints.push_back(&d);
                    for (auto& state : law->states)
                        implicit_rate |= state.differentiate && !state.prescribed;
                }
            if (d.physics && d.physics->guarded && !pwm)
                throw Error("E_OPTION", d.name + " needs behavioral event location. Use tran.method=auto.");
            if (d.physics && !d.physics->current_inputs.empty()) {
                controlled=true;
                nonlinear_sensor=true;
            }
            if (d.physics && d.physics->model->breakpoints)
                d.physics->model->breakpoints(d.physics->params,breaks);
            if (d.source.wave!=Wave::DC) {
                if (d.source.wave==Wave::Sin) sine_steps.add(d.source,.03125);
                if (d.source.wave==Wave::Tone)
                    maxstep = std::min(maxstep,.03125/d.source.args[2]);
                if (d.source.wave!=Wave::Tone) drives.push_back(&d);
            }
        }
        if (!channels.empty()) {
            vector<bool> terminal(c.size());
            for (const Device* d : channels)
                for (int i : {d->pin[0],d->pin[2]}) if (i>=0) terminal[i]=true;
            for (const auto& d : c.devices) if (d.kind==Kind::L)
                for (int i : {d.pin[0],d.pin[1]}) if (i>=0 && terminal[i]) {
                    if (commutating.empty()) commutating.resize(c.size());
                    commutating[i]=true;
                }
        }
        if ((trap || gate_bias.constrained_winding()) && !winding_only) algebraic_kcl = algebraic_trap_nodes(c);
        if (project_sine && (regular_passive(c) || driven_channels(c))) project_sine=false;
        sine_steps.spectrum(c.queries);
        if (!corners.supported()) check_open_motion(c);
        std::sort(breaks.begin(),breaks.end());
        slopes.resize(drives.size());
        next_corner.resize(drives.size());
        voltage_rate.resize(c.size());
        if (controlled && DrivenCapacitor{}.stable(c,stats)) controlled=false;
        if (controlled || behavioral_current)
            sensors=sdirk::Feedback(c,false,false).controllers();
        // A behavioral current law can amplify a tiny departure from
        // saturation when its gain changes sign. Check the extrapolated
        // capacitor displacement on a return path just as for a free
        // gate. An algebraic winding voltage has no such state. Mixed
        // controlled circuits already guard the net current below.
        if (behavioral_current && !controlled) for (const auto& d : c.devices) {
            if (!capacitor_device(d)) continue;
            auto [p,n,u,v]=d.pin;
            if ((p>=0 && sensors[p]) || (n>=0 && sensors[n]))
                controls.emplace_back(p,n,nullptr);
        }
        if (controlled) {
            // A differential controller can have one prescribed pin.
            // KCL at that pin determines the source current, not a
            // voltage error that can regenerate through the loop. Keep
            // the free pin and all F/H branch-current controllers.
            NodeGroups ideal(c.nodes+1);
            for (const auto& d : c.devices) if (d.kind==Kind::V)
                ideal.join(d.pin[0]+1,d.pin[1]+1);
            // A VCVS sensing an independent voltage fixes its output
            // difference too. Its load current can contain alternating
            // trap displacement even when this voltage is exact. Classify
            // the inputs first so device order cannot affect the result.
            vector<std::pair<int,int>> driven;
            for (auto d : voltage) if (d->kind==Kind::E) {
                auto [p,n,u,v]=d->pin;
                if (d->value==0 || ideal.find(u+1)==ideal.find(v+1))
                    driven.emplace_back(p+1,n+1);
            }
            for (auto [p,n] : driven) ideal.join(p,n);
            // A behavioral voltage whose external inputs are all
            // prescribed is also an ideal drive. Its KCL determines
            // source current, including displacement, even when its
            // voltage controls another device.
            vector<const Device*> pending;
            for (const auto& d : c.devices)
                if (d.physics && d.physics->behavior && d.branch>=0 && !d.physics_count)
                    pending.push_back(&d);
            while (std::erase_if(pending,[&](const Device* d) {
                if (!BehaviorSlope::constrained(*d,[&](int a,int b) {
                    return ideal.find(a+1)==ideal.find(b+1);
                })) return false;
                ideal.join(d->pin[0]+1,d->pin[1]+1);
                return true;
            })) {}
            // A series ammeter leaves the variable part of every
            // voltage on its supernode tied to the same feed current.
            vector<bool> monitored(c.nodes+1), guarded(c.nodes+1);
            guarded[0]=true;
            for (int i=0; i<c.nodes; ++i)
                if (sensors[i]) monitored[ideal.find(i+1)]=true;
            for (auto d : voltage) if (d->kind==Kind::R) {
                int p=ideal.find(d->pin[0]+1), n=ideal.find(d->pin[1]+1);
                if (!p) std::swap(p,n);
                if (p && !n && monitored[p]) {
                    return_controls.push_back(d);
                    guarded[p]=true;
                }
            }
            for (int i=0; i<c.nodes; ++i)
                if (sensors[i] && guarded[ideal.find(i+1)]) sensors[i]=false;
            if (compact) feedback_capacitors();
            controlled=std::any_of(sensors.begin(),sensors.end(),[](bool b){return b;});
        }
        feedback();
        // F + dQ/dt = 0 gives two equivalent histories for trap.
        // In feedback circuits even a tiny Newton residual in F can
        // alternate forever in an algebraic equation or a floating
        // capacitor island. Keep the actual charge rates from the
        // accepted step so those constraints have no spurious drive.
        // Preserve F for the separate feedback predictor and for
        // circuits whose endpoints may be projected after Newton.
        if (trap && (controlled || !controls.empty()) && !compact &&
            !corners.projects() && !project_sine) {
            trial_rate.resize(c.size());
            accepted_rate.resize(c.size());
        }
        plan->split_storage();
        if (use_compiled_plan(c))
            direct = std::make_unique<CompiledPlan>(c,CompiledPlanOptions{.split_storage=true});
        linear.prepare(c,true);
        linear.prepare_floating(c);
    }

    Vec flow() const { return trap || (controlled && nonlinear) ? sys.f : Vec{}; }

    void run(Vec initial, Switches* switches, Meter& meter, BdfGrid* grid, Vec initial_tail) {
        refined_start=!initial_tail.empty();
        if (refined_start) tail=std::move(initial_tail);
        x=std::move(initial);
        verify=regeneration_check(c,stats);
        if (!mos.empty()) {
            mos.start(c,x);
            if (refined_start) {
                auto points=observations.terminals(x,tail);
                for (size_t i=0; i<points.size(); ++i)
                    mos.projected(*observations.transistors[i],points[i].point.f);
            }
        }
        if (!switches && RcContact::network(c)) {
            for (const auto& d : c.devices) if (RcContact::eligible(d)) contacts.emplace_back(d);
            observations.rc=!contacts.empty();
        }
        observations.schedule(meter);
        observations.sample_drops(meter,x,tail,past);
        sample(0,x);
        double t=0, edge=boundary(t);
        const bool mos_converter = !trap && !switches && (!channels.empty() || compact) &&
                                   !windings.empty() && pulsed_mos_rectifier(c);
        if (pwm) behavior.start(c,x,false);
        // A sharp zero crossing can trip the single-mode guard twice a
        // period. Repeated BDF2 holds then accumulate both phase and
        // amplitude error. Keep the stricter tank PI target together
        // with the corrected full stencil and its winding guard.
        const bool tank = !switches && windings.size()==1 && (nonlinear_cap || !coils.empty()) &&
                          nonlinear_tank(c);
        const bool tank_control = tank || (!trap && !switches && !windings.empty() &&
                                           !channels.empty() && current_driven_tank(c));
        const bool rectifier = !switches && (trap || !windings.empty()) && sine_rectifier(c);
        // The quadratic comparison sees terminal motion. A slowly
        // moving junction voltage can still transfer substantial
        // diffusion charge (TT times an exponential current). Keep
        // the regular winding test through carrier recovery.
        const bool leakage = rectifier && !trap && std::ranges::none_of(c.devices,[&](const Device& d) {
            return junction_diode(d) && junction_transit(d,c.opt.temp_c+273.15)>0;
        });
        const bool converter = pwm || mos_converter || (rectifier && !trap) || (switches && switches->rectifier());
        const bool corrected = tank || converter;
        const bool switched = trap && !switches && switched_rectifier(c);
        if (trap && rectifier) {
            // Device probes may depend on several internal voltages.
            trap_endpoint.assign(c.size(),true);
            for (const auto& q : c.queries) {
                if (q.device_current>=0 || q.power) {
                    trap_endpoint.clear();
                    break;
                }
                if (q.index>=0) trap_endpoint[q.index]=false;
                if (q.negative>=0) trap_endpoint[q.negative]=false;
            }
        }
        vector<bool> junction;
        if (mos_converter) {
            junction.resize(c.size());
            for (const auto& d : c.devices) if (junction_diode(d) && junction_storage(d))
                junction[d.physics_start]=true;
        }
        double launch=restart(t,edge,switches,meter);
        auto initial_mos=observations.terminals(x,tail);
        past.push_front({0,x,sys.q,tail,observations.values(0,x,tail,sys,initial_mos),flow(),std::move(initial_mos)});
        // Carry constant X and Q through the ordinary probe, clipping
        // and measurement paths. End the hold at the first changing
        // drive, even if the resulting perturbation is sub-tolerance.
        bool holding=!switches && bias_hold(c,stats,sys,currents,&trial_residual);
        double h=holding ? maxstep : std::min(sine_steps.limit(0,maxstep),launch);
        // Resume from the previous viable scale after adjacent corners.
        // A growth request of 1.35 times one tick still rounds to one
        // tick, so carrying only that final interval can stall forever.
        double resume=0;
        double knot=0;
        int order_limit=stats.bdf_order_limit;
        int retries=0;
        bool restart_trap=false;
        // Switching between a projected endpoint and trap's alternating
        // current recurrence can itself trigger repeated rejections.
        // Use a consistent projection for instantaneous source currents.
        const bool can_project=compact && !corners.supported() && compact_drives(c);
        const bool instantaneous=trap && can_project &&
            std::any_of(c.queries.begin(),c.queries.end(),[](const auto& q) {
                return q.current && !q.area() && q.index>=0;
            });
        BsimStall stall;
        double prior=1;
        int quadratic_steps=0;
        bool previous_tick=false;
        bool replay = grid && !grid->record;
        StepBudget budget;
        while (t<c.opt.stop) {
            if (stats.steps>=c.opt.maxsteps)
                throw Error("E_STEPS",budget.explain(c,stats,t,method_label()));
            double span=edge-t;
            double tick=std::nextafter(t,edge)-t;
            double step_limit=sine_steps.limit(t,maxstep);
            if (step_limit<tick)
                throw Error("E_TIME_RESOLUTION",method_label()+" maxstep is below one time increment at "+number(t)+" s.");
            bool ramp_start=!trap && compact && !retries && past.size()==1;
            double proposal=ramp_start ? std::min(step_limit,span*std::min(.01,std::cbrt(c.opt.rtol))) : 0;
            if (proposal>h && unresolved_ramps(h)) h=proposal;
            h=std::clamp(h,tick,step_limit);
            double end = t+h>=edge ? edge : t+(span<1.1*h ? span*.5 : h);
            // A moving interpolation bracket can swamp a finite
            // difference. Propose the nominal endpoint on a matching
            // prefix. Respect the current corner, source limits and
            // startup scale. Any rejection ends replay on this arm.
            if (replay && (retries || grid->matched==grid->steps.size())) replay=false;
            if (replay) {
                const auto [target,corner] = grid->steps[grid->matched];
                replay = corner==edge && target<=t+step_limit &&
                         (past.size()>1 || target<=end);
                if (replay) {
                    end=target;
                    h=target-t;
                }
            }
            if (!(end>t))
                throw Error("E_TIME_RESOLUTION",method_label()+" cannot advance at "+number(t)+" s.");
            bool subcycled=false;
            if (end-t==tick && end<edge && !holding && !switches) {
                Vec changes;
                if (commutation_tick(c,past[0].x,t,end,stats,x,changes,&past[0].tail,&tail)) {
                    subcycled=true;
                    meter.unresolved(end,changes);
                    evaluate(end);
                    // Restart on the first commutation. Consecutive
                    // locally refined endpoints already lie on the
                    // outgoing segment. Retain up to two of them for
                    // BDF2, which differentiates a quadratic current
                    // exactly. Repeating the Euler startup can reject
                    // every two-tick proposal on its voltage defect.
                    if (!previous_tick) past.resize(1);
                    else if (past.size()>2) past.resize(2);
                    charge_correction.clear();
                    trial_residual=0;
                }
            }
            Formula f(end,past,trap && !restart_trap,corrected,mos_converter);
            auto* log = profile ? profile->log : nullptr;
            if (log) log->trial = {};
            auto report = [&](std::string_view reason, double defect=0) {
                if (log) log->report(c,trap ? "trap" : "bdf",f.trapezoid ? 2 : f.k,
                                     t,end,retries,reason,defect);
            };
            try {
                if (!holding && !subcycled) solve(end,f,!retries);
            } catch (const Error& e) {
                report(e.code);
                if (e.code!="E_NEWTON" && e.code!="E_BACKWARD" && e.code!="E_NONFINITE" &&
                    e.code!="E_SINGULAR" && e.code!="E_DEVICE") throw;
                ++stats.rejected;
                if (profile) {
                    if (e.code=="E_NEWTON") ++profile->newton_retries;
                    else ++profile->other_solve_retries;
                }
                // At a current ramp corner the first voltage motion can
                // be quadratic in h. Resolving a compact charge difference
                // at span*rtol can already be impossible. A shorter step
                // then magnifies roundoff through dQ/h. Once, try the
                // second-order controller's scale as a fresh proposal.
                // Keep all Newton, balance and defect tests unchanged.
                if (proposal>h && (e.code=="E_NEWTON" || e.code=="E_BACKWARD") &&
                    std::any_of(drives.begin(),drives.end(),[](const Device* d) {
                        return d->kind==Kind::I && (d->source.wave==Wave::PWL || d->source.wave==Wave::Pulse);
                    })) {
                    ++retries;
                    h=proposal;
                    continue;
                }
                // A quarter of a two-tick step can round back to t.
                // The next iteration clamps h to the first available tick.
                bool exhausted=++retries>=24 || f.h==tick;
                stall.check(c,past.front().x,t,f.h,exhausted,e);
                if (exhausted)
                    throw Error(e.code,"At "+number(t)+" s with h="+number(f.h)+" s. "+e.what()+
                                bsim_stall_context(c,past.front().x,-1));
                h=.25*f.h;
                continue;
            }
            bool projected = past.size()>1 && corners.projects_voltage();
            if (projected) {
                corners.project(end,x,sys,stats);
                evaluate(end);
            }
            bool roundoff_limited=false;
            double error=holding || subcycled ? 0 : defect(f,roundoff_limited);
            if (error<=1 && !subcycled && corners.projects()) {
                if (!projected) {
                    corners.project(end,x,sys,stats);
                    evaluate(end);
                }
            } else if (error<=1 && project_sine) {
                try {
                    if (mixed_limit(end,std::min(step_limit,c.opt.stop),excitation(end,true),true))
                        evaluate(end);
                } catch (const Error& e) {
                    if (!f.trapezoid || holding ||
                        (e.code!="E_STEP" && e.code!="E_SINGULAR" && e.code!="E_BACKWARD")) throw;
                    report(e.code);
                    ++stats.rejected;
                    if (profile) ++profile->other_solve_retries;
                    if (++retries>=24 || f.h==tick)
                        throw Error(e.code,"At "+number(t)+" s with h="+number(f.h)+" s. "+e.what());
                    // An alternating trap residual can outlast every
                    // step cut. Retry once with backward Euler, keeping
                    // two accepted points for the state and current
                    // predictors. No source corner or jump is emitted.
                    past.resize(2);
                    restart_trap=true;
                    h=.25*f.h;
                    continue;
                }
            }
            if (error<=1 && !holding && corners.prescribed_rate()) check_prescribed(end,*corners.prescribed_rate());
            auto pins=observations.terminals(x,tail);
            auto readings=observations.values(end,x,tail,sys,pins);
            bool alternating;
            double probe_error=observations.defect(f,past,readings,alternating,corners.prescribed_rate()!=nullptr);
            Vec arrival;
            bool short_step=f.h<=std::max(16*tick,std::cbrt(eps)*std::min(span,step_limit));
            // A nearly open switch can turn the alternating trap
            // current into a winding voltage ripple. Its predictor
            // can pass but stay above the PI target as h tends to zero.
            // Retry with BDF2 before losing time resolution. Keep the
            // same interval, history, predictor and acceptance tests.
            if (switched && short_step && f.trapezoid && f.k==2 && error>.1 && retries<30) {
                bool ringing=false;
                for (const auto& d : c.devices) if (d.kind==Kind::L)
                    for (int i : {d.pin[0],d.pin[1]}) if (i>=0) {
                        double a=x[i]-past[0].x[i], b=past[0].x[i]-past[1].x[i];
                        if (a*b<0 && std::abs(prediction[i])*f.local>.1*tol(i,x[i])) ringing=true;
                    }
                if (ringing) {
                    report("ringing",error);
                    if (profile) ++profile->rejected[TransientProfile::Projected];
                    restart_trap=true;
                    ++stats.rejected;
                    ++retries;
                    h=f.h;
                    continue;
                }
            }
            double projection_span=std::min(step_limit,c.opt.stop);
            // A channel reversal can defeat either method's smooth
            // current predictor. SIN endpoints already went through
            // mixed_limit, so only recheck them at a resolved reversal.
            bool reversal = short_step && can_project && error<=1 && resolved_reversal();
            bool probe = !project_sine && f.trapezoid && (instantaneous || probe_error>1);
            if (can_project && error<=1 && (probe || (reversal && probe_error>1)) &&
                project_probe(end,projection_span)) {
                pins=observations.terminals(x,tail);
                readings=observations.values(end,x,tail,sys,pins);
                probe_error=observations.defect(f,past,readings,alternating);
                if (probe_error>1 && reversal)
                    arrival=reversal_limit(end,projection_span,f,probe_error);
            }
#ifdef MIRCH_BSIM4
            // With all terminal voltages fixed by ideal drives a kink
            // in Q can give the projected current distinct limits. At
            // adjacent timestamps test the incoming one, then restart
            // the predictor from the unmodified outgoing solution.
            if (probe_error>1 && error<=1 && f.h==tick && !holding && corners.prescribed_rate()) {
                auto incoming=bsim_kink(c,past[0].x,x,*corners.prescribed_rate(),sys.f);
                if (!incoming.empty()) {
                    arrival=x;
                    corners.project(end,arrival,sys,stats,&incoming);
                    x.swap(arrival);
                    evaluate(end);
                    auto left=observations.values(end,x,tail,sys,pins);
                    probe_error=observations.defect(f,past,left,alternating,true);
                    x.swap(arrival);
                    evaluate(end);
                }
            }
#endif
            bool probe_limited=probe_error>error;
            // Trap can also settle into accepting alternating currents
            // at a tiny, constant h, long before the last tick. Screen
            // for a step whose normalized cubic term is below epsilon
            // on the allowed interval, or at most two quarter cuts from
            // exhaustion. Only propose a retry. Test the new step in full.
            bool ringing_probe=alternating && error<=1 && short_step;
            error=std::max(error,probe_error);
            if (!std::isfinite(error)) throw Error("E_STEP","Nonfinite projected charge defect.");
            // Locate a continuous knee with the same guard interpolation
            // as SDIRK. Dense output supplies only a candidate. Solve
            // the clipped interval again and retain every defect test.
            if (error<=1 && !behavior.empty()) {
                interpolate_at(f,sdirk::gamma);
                double event=behavior.boundary(past[0].x,dense,x,true,t,end,true);
                if (event<end) {
                    report("behavior");
                    ++stats.rejected;
                    if (profile) ++profile->probe_retries;
                    if (++retries>80 || event<=t)
                        throw Error("E_SWITCH","Cannot locate behavioral knot at "+number(t)+" s.");
                    knot=event;
                    h=event-t;
                    continue;
                }
                if (behavior.reaches_knot()) knot=end;
            }
            auto test = probe_limited ? TransientProfile::Current :
                        error ? TransientProfile::Projected : TransientProfile::Zero;
            if (profile) {
                auto& counts = error>1 ? profile->rejected : profile->accepted;
                ++counts[test];
            }
            double proposal_factor=.85*std::pow(error,-1./(f.k+1));
            double factor=std::clamp(proposal_factor,.2,1.35);
            // The smooth error model is unreliable on a stiff contact
            // plateau. Reach the shorter time scale before exhausting
            // retries, still requiring the full defect test there.
            if (error>1 && retries>=8) factor=std::min(factor,.5);
            if (error<=1) {
                if (!retries && f.k==order_limit) {
                    // The ordinary PI law at order five settles near
                    // .9^(6/(.7-.4)) = .122 of the allowed defect. On
                    // compact ramps the projected charge usually sets
                    // the step size. Aim for half its allowance with
                    // a stronger response when the error rises.
                    // For corrected converter steps aim at one sixth
                    // to limit retries as ringing crosses zero.
                    // For a continuous PWM controller use one third,
                    // retaining the full projected test on every state.
                    double scale = pwm ? 3 : converter ? 6 : 2;
                    double pi;
                    // Free oscillations accumulate phase error. A smaller
                    // full-order target also prevents repeated drops to
                    // the more dissipative order-two winding fallback.
                    if (tank_control && f.k==5) {
                        pi=std::pow(128*error,-.9/6)*std::pow(128*prior,.4/6);
                    } else if (trap && converter) {
                        // The full projected quadratic predictor misses
                        // by O(h*(h+h1)*(h+h1+h2)). Near uniform spacing
                        // its log slope in the new step alone is 11/6.
                        // Use gain 1/2 now and 1/3 on sustained error.
                        // Aim at .85 on a smooth arc. Every proposed step
                        // still faces the full defect and residual tests.
                        pi=std::sqrt(.85/error)*std::pow(prior/.85,1./6);
                    } else if (mos_converter && f.k==5) {
                        // Slow both PI gains to avoid rapid changes of
                        // stencil and correction weight through each cycle.
                        scale=rectifier_scale(junction);
                        pi=std::pow(scale*error,-.27/6)*std::pow(scale*prior,.12/6);
                    } else if ((compact || converter) && f.k==5)
                        pi=std::pow(scale*error,-.9/6)*std::pow(scale*prior,.4/6);
                    else pi=.9*std::pow(error,-.7/(f.k+1))*std::pow(prior,.4/(f.k+1));
                    // Repeated rapid growth fades the divided-difference
                    // correction. Slow the return to longer steps after
                    // each knee in the nonlinear PWM waveform.
                    factor=std::clamp(pi,.2,pwm ? 1.125 : 1.35);
                }
                // Contact-current and compact gate noise can keep the
                // predictor above the PI target as h shrinks. Avoid
                // shrinking for a passing noise-limited test alone.
                // With trap, a near-balanced latch can alternate between
                // zero and one ulp of predictor error. The PI memory of
                // zero then repeatedly shrinks an already accurate step.
                if (probe_limited || roundoff_limited || (trap && error<.1)) factor=std::max(factor,1.);
                // On an unshunted drive each turn-on can start at
                // one tick. A quadratic channel ramp can then have a
                // tiny defect over many scales. When the first trial
                // uses under a tenth of its allowance, let the local
                // error estimate propose up to a doubling. Retain the
                // ordinary controller after a rejection or near a knee.
                if (mos_converter && gate_bias.unshunted_winding() && !retries && error<.1)
                    factor=std::max(factor,std::min(2.,proposal_factor));
                prior=std::max(error,1e-10);
            }
            double requested=h;
            h=std::min(maxstep,f.h*factor);
            if (factor>1 && t+f.h==t+h && end<edge)
                h=std::min(maxstep,std::max(h,requested*factor));
            if (error>1) {
                report(probe_limited ? "current" : "projected",error);
                ++stats.rejected;
                ++retries;
                // On a prescribed square-law ramp, trap recovers winding
                // voltage from the current increment minus the previous
                // voltage. Its alternating error survives step cuts. At
                // very short steps retry with BDF2, which differentiates
                // a quadratic current exactly even on an uneven grid.
                // Keep the full predictor and all acceptance tests.
                if (f.trapezoid && f.k==2 && !probe_limited && short_step &&
                    gate_bias.constrained_winding() && retries<32) {
                    restart_trap=true;
                    h=f.h;
                    continue;
                }
                if (ringing_probe && retries<32) {
                    past.resize(2);
                    restart_trap=true;
                    h=std::max(tick,.25*f.h);
                    continue;
                }
                if (retries>=32 || std::nextafter(t,end)==end)
                    throw Error("E_STEP",method_label()+" defect "+number(error)+" at "+number(t)+
                                " s with h="+number(f.h)+" s. Check slopes and tolerances."+
                                bsim_stall_context(c,past.front().x,-1));
                if (!(t+h<end)) h=std::nextafter(end,t)-t;
                if (!(t+h>t)) h=std::nextafter(t,end)-t;
                continue;
            }
            if (verify) verify(end,x);
            rates(f,pins);
            observations.integrate(f,past,end,x,readings,[&](const Observations::Signal& m, double time) {
                interpolate_at(f,(time-past[0].t)/f.h);
                {
                    TransientTimer timer(profile ? &profile->device : nullptr);
                    if (direct) direct->evaluate_direct(dense,time,time,clipped);
                    else plan->evaluate(dense,time,clipped);
                }
                long double charge=0;
                for (int n : m.nodes) charge-=m.sign*clipped.q[n];
                return double(charge);
            },[&](const Observations::Signal& m, double lo, double hi) {
                // Difference state first, then apply fixed storage. In
                // particular C*dV can be measurable below one ulp of C*V.
                std::fill(dense.begin(),dense.end(),0);
                bool full=lo==t && hi==end;
                for (int j=0; j<(full ? 1 : f.k); ++j) {
                    double w=full ? -1 : f.difference(j,(lo-t)/f.h,(hi-t)/f.h,(hi-lo)/f.h);
                    for (int i=0; i<c.size(); ++i)
                        dense[i]+=w*((past[j].x[i]-x[i])+(past[j].tail[i]-tail[i]));
                }
                if (m.drain_area) {
                    const auto& a=past[0].mos[m.mos].point;
                    const auto& b=pins[m.mos].point;
                    int copies=c.queries[m.query].current_copies;
                    if (full) return static_cast<long double>(mos_delta(a,b,dense)[0])/copies;
                    Vec delta=dense;
                    auto at = [&](double time) {
                        interpolate_at(f,(time-t)/f.h);
                        return mos_point(c,*observations.transistors[m.mos],dense);
                    };
                    auto left=lo==t ? a : at(lo);
                    auto right=hi==end ? b : at(hi);
                    return static_cast<long double>(mos_delta(left,right,delta)[0])/copies;
                }
                if (!m.capacitors.empty()) {
                    long double charge=0;
                    for (auto [p,n,scale]:m.capacitors)
                        charge+=static_cast<long double>(scale)*(get(dense,p)-get(dense,n));
                    return charge/c.queries[m.query].current_copies;
                }
                std::fill(rhs.begin(),rhs.end(),0);
                plan->add_storage(dense,rhs);
                long double charge=0;
                for (int n : m.nodes) charge-=m.sign*rhs[n];
                return charge;
            });
            for (auto& gate : controls) gate.accepted(past[0].x,x,f.h);
            // End dense output on the incoming side. The jump has zero
            // duration and starts a fresh polynomial at fixed charge.
            if (!arrival.empty()) {
                x.swap(arrival);
                // For a prescribed sweep use the same incoming tangent
                // on the device probe as on a series ammeter.
                for (size_t m=0; m<pins.size(); ++m) pins[m].rate=past[0].mos[m].rate;
            }
            observations.points(f,past,end,x,tail,pins);
            if (meter.needs_interior(end)) interpolate(f,end,pins,meter);
            else {
                observations.sample_drops(meter,x,tail,past);
                sample(end,x);
            }
            if (!arrival.empty()) {
                x.swap(arrival);
                for (size_t m=0; m<pins.size(); ++m) {
                    prescribed_current(pins[m]);
                    MosPoint::Pins right;
                    for (int k=0; k<4; ++k) right[k]=pins[m].current(k);
                    mos.projected(*observations.transistors[m],right);
                }
                observations.sample_drops(meter,x,tail,past);
                jump(end,x);
            }
            stats.bdf_peak_order=std::max(stats.bdf_peak_order,f.k);
            stats.bdf_scaled_residual=std::max(stats.bdf_scaled_residual,trial_residual);
            report("accepted",error);
            if (StepBudget::near_limit(c,stats)) budget.accept(end-t,test);
            if (grid && grid->record) grid->steps.emplace_back(end,edge);
            if (replay) ++grid->matched;
            if (!trial_rate.empty()) trial_rate.swap(accepted_rate);
            ++stats.steps;
            if (std::exchange(restart_trap,false)) {
                ++stats.trap_restarts;
                if (f.k==2) {
                    constexpr auto note=" Used BDF2 to restart trapezoidal winding integration.";
                    if (stats.dispatch.find(note)==string::npos) stats.dispatch+=note;
                }
            }
            retries=0;
            t=end;
            if (t==edge && t<c.opt.stop) {
                edge=boundary(t);
                holding=holding && bias_hold(c,stats,sys,currents,nullptr,t);
                double start=restart(t,edge,switches,meter);
                h=std::max(h,resume);
                resume=start<std::nextafter(t,edge)-t ? h : 0;
                h=holding ? maxstep : std::min(h,start);
                pins=observations.terminals(x,tail);
                readings=observations.values(t,x,tail,sys,pins);
            }
            // The Vgs slope can change even with continuous charge.
            // Start a fresh stencil at a located knee so dense output
            // on the outgoing side cannot use the incoming slope.
            if (subcycled || !arrival.empty() || t==knot) {
                if (t==knot) h=std::min(h,(edge-t)*c.opt.rtol);
                if (!subcycled || !previous_tick) past.clear();
                start_flow=sys.f;
                prior=1;
                if (subcycled) h=2*tick;
            }
            previous_tick=subcycled && gate_bias.constrained_winding();
            past.push_front({end,x,sys.q,tail,std::move(readings),flow(),std::move(pins),std::move(charge_correction)});
            // Adjust only after acceptance. Discard older points so the
            // predictor, derivative and dense output all use the same order.
            bool ringing=false;
            for (auto& winding : windings) ringing |= winding.guard(past,c.opt.atol,corrected);
            // Give A-stable BDF2 time to grow through the unstable
            // frequency range. Reconsider after a short block or at
            // the next corner. No new step bypasses the defect tests.
            if (past.size()==1) quadratic_steps=0;
            if (leakage && past.size()==7 && error>.02 && prefer_quadratic(f,error))
                quadratic_steps=64;
            if (quadratic_steps) {
                --quadratic_steps;
                ringing=true;
            }
            // After a commutation, a nearly prescribed winding
            // current amplifies high-order history noise through L/h.
            if (gate_bias.constrained_winding() && f.h<std::sqrt(eps)*t) ringing=true;
            if (ringing && order_limit>2) ++stats.bdf_order_drops;
            order_limit=ringing ? 2 : stats.bdf_order_limit;
            while (int(past.size())>order_limit+1) past.pop_back();
        }
    }

    Results finish(const Meter& meter) {
#ifdef MIRCH_OSDI
        if (profile) profile->osdi_predictions += plan->osdi_predictions();
#endif
#ifdef MIRCH_BSIM4
        if (profile) profile->bsim_predictions += plan->bsim_predictions();
#endif
        Results results=meter.finish();
        observations.finish(results);
        return results;
    }
};
} // namespace

Results bdf(const Circuit& original, Meter& meter, const Sample& sample,
            const Sample& jump, Stats& stats, TransientProfile* profile, MosSamples& mos,
            Switches* switches, BdfGrid* grid) {
    std::unique_ptr<Circuit> released;
    Vec x, initial_tail;
    {
        TransientTimer timer(profile ? &profile->initial : nullptr);
        if (switches) x=switches->start(stats);
        else if (original.prebias) {
            released=std::make_unique<Circuit>(original);
            x=prebias_start(*released,stats);
        } else x=original.opt.given ? initial(original,stats) : transient_bias(original,stats,&initial_tail);
    }
    auto rates = BehaviorRate::prepare(original,released,BehaviorRate::Mode::Direct);
    BDF step(released ? *released : original,stats,sample,jump,profile,mos,rates);
    if (switches && released) throw Error("E_OPTION","Prescribed ddt needs a direct transient without switches.");
    step.run(std::move(x),switches,meter,grid,std::move(initial_tail));
    return step.finish(meter);
}
} // namespace mirch
