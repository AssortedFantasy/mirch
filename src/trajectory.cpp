#include "simulate.hpp"
#include "shooting.hpp"
#include "profile.hpp"
#include "switches.hpp"
#include "behavior_events.hpp"
#include "behavioral_rc.hpp"
#include <optional>
#include "analysis.hpp"
#include "bdf.hpp"
#include "rectifier.hpp"
#include "junction_diode.hpp"
#include "magnetics.hpp"
#include "bipolar_drive.hpp"
#include "sine.hpp"
#include "meter.hpp"
#include "mos_steps.hpp"
#include "node_groups.hpp"
#include "voltage_reference.hpp"
#include "compiled_plan.hpp"
#include "device_plan.hpp"
#include "passive.hpp"
#include "error.hpp"
#include "storage.hpp"
#include "transient_feedback.hpp"
#include "trace.hpp"
#include <algorithm>
#include <cmath>

namespace mirch {
namespace {
// A microvolt signal riding on a supply can lose whole Newton updates
// to rounding. Differentiating a capacitive drop then amplifies even a
// single ULP of lost motion into a large branch current error. Translate
// the electrical unknowns together before bias and stepping. Only the
// reference sources change. Keep every branch, sensor and storage law.
bool center_voltages(const Circuit& input, std::unique_ptr<Circuit>& work) {
    if (input.prebias || !input.nodeset.empty()) return false;
    bool drive = false, sensitive = false;
    for (const auto& d : input.devices) {
        if (d.kind == Kind::V && d.source.wave == Wave::Sin && d.source.args[0] != 0 &&
            (d.pin[0] < 0 || d.pin[1] < 0) && !input.opt.given) drive = sensitive = true;
        drive |= (d.kind == Kind::V || d.kind == Kind::R) && d.source.wave == Wave::DC &&
                 (d.pin[0] < 0 || d.pin[1] < 0);
        sensitive |= ((d.kind == Kind::V || d.kind == Kind::I) && d.source.wave != Wave::DC &&
                      d.pin[0] >= 0 && d.pin[1] >= 0) ||
                     (mos_drain(d) && std::ranges::min(d.pin) >= 0) ||
                     d.kind == Kind::K || voltage_cap(d) || nonlinear_coil(d);
        if (drive && sensitive) break;
    }
    if (!drive || !sensitive) return false;
    vector<bool> isolated;
    auto offsets = voltage_references(input,&isolated);
    if (offsets.empty() && isolated.empty()) return false;
    if (!work) work = std::make_unique<Circuit>(input);
    work->voltage_origin = std::move(offsets);
    for (const auto& q : input.queries) if (q.power) {
        const auto& d = input.devices[q.device_current];
        if (double v = work->offset(d.pin[0],d.pin[1])) {
            if (work->terminal_origin.empty()) work->terminal_origin.resize(input.devices.size());
            work->terminal_origin[q.device_current] = v;
        }
    }
    for (auto& d : work->devices)
        if (d.kind == Kind::V) {
            double offset = work->offset(d.pin[0],d.pin[1]);
            if (d.source.wave == Wave::Sin) d.source.args[0] -= offset;
            else d.value -= offset;
        }
    ground_isolated_returns(*work,isolated);
    return true;
}

// Screen cancellation in volts. Do not count PWL times, frequencies
// or phases as voltage magnitudes.
double supply_scale(const Device& d) {
    const auto& a=d.source.args;
    switch (d.source.wave) {
    case Wave::Pulse: return std::max(std::abs(a[0]),std::abs(a[1]));
    case Wave::Sin: case Wave::Tone: return std::abs(a[0])+std::abs(a[1]);
    case Wave::Mix: return std::abs(a[0]);
    case Wave::PWL: {
        double peak = 0;
        for (size_t i=1; i<a.size(); i+=2) peak = std::max(peak,std::abs(a[i]));
        return peak;
    }
    default: return std::abs(d.value);
    }
}

// A short link can carry a well-defined charging or leakage current
// even as its node potentials round to the same number. Keep that
// current as an independent MNA unknown. Never merge nodes or change R.
// Screen a common-mode ULP against the absolute KCL budget. Use the
// largest independent supply with a 1 V floor, a heuristic for floating
// nodes. Also keep milliohm compact feeds for low standby currents.
std::unique_ptr<Circuit> contact_currents(const Circuit& c) {
    if (c.opt.given || c.prebias) return {};
    bool compact = false, controlled = false;
    double scale = 1;
    for (const auto& d : c.devices) {
        if (d.kind == Kind::V) scale = std::max(scale,supply_scale(d));
        if (d.kind == Kind::G && d.value && d.pin[0] != d.pin[1] &&
            d.pin[2] >= 0 && d.pin[3] >= 0 && d.pin[2] != d.pin[3]) controlled = true;
        compact |= (d.kind == Kind::NMOS || d.kind == Kind::PMOS) &&
                   (d.model.level == 54 || d.model.uses_osdi());
    }
    // For differential transconductors, a weak return can enter the
    // regenerative guard. Compare its 64-epsilon row scale, with both
    // terminals at the supply, against the absolute current tolerance.
    double roundoff = (controlled ? 128 : 8)*std::numeric_limits<double>::epsilon()*scale;
    auto candidate = [&](const Device& d) {
        if (d.kind != Kind::R && d.kind != Kind::Switch) return false;
        // A relay is stamped as a resistor in both states. Allocate
        // the branch once so all event projections use the same basis.
        double r = d.kind == Kind::Switch ?
            std::min(d.model.relay->ron,d.model.relay->roff) : d.value;
        return d.pin[0] >= 0 && d.pin[1] >= 0 && d.pin[0] != d.pin[1] && d.branch < 0 &&
            ((compact && r <= 1e-3) || roundoff / r > 1e-3 * c.opt.atol);
    };
    if (std::none_of(c.devices.begin(), c.devices.end(), candidate)) return {};
    NodeGroups fixed(c.nodes+1);
    for (const auto& d : c.devices) {
        if (d.physics) return {};
        switch (d.kind) {
        case Kind::V:
            fixed.join(d.pin[0]+1,d.pin[1]+1);
            break;
        case Kind::I: case Kind::R: case Kind::K: case Kind::G: case Kind::D:
        case Kind::NPN: case Kind::PNP: case Kind::Switch: break;
        case Kind::NMOS: case Kind::PMOS:
            if (!compact && d.model.level != 1) return {};
            break;
        case Kind::C: case Kind::L:
            if (d.source.wave != Wave::DC) return {};
            break;
        default: return {};
        }
    }
    // Floating voltage constraints set a difference, not the absolute
    // potential. A terminal on a local supply can still take displacement
    // current. Exclude only terminals prescribed relative to ground.
    // A zero-volt ammeter or an offset in series with a contact
    // leaves the variable terminal's storage on the same supernode.
    vector<bool> storage(compact ? 0 : c.nodes+1);
    if (!compact) for (const auto& d : c.devices) if (d.kind==Kind::C && d.value) {
        int a=fixed.find(d.pin[0]+1), b=fixed.find(d.pin[1]+1);
        if (a!=b) storage[a]=storage[b]=true;
    }
    // A transistor supply terminal can have a small channel or
    // junction current even without any explicit storage at the pin.
    vector<bool> terminal(compact ? 0 : c.nodes+1);
    if (!compact) for (const auto& d : c.devices)
        if (d.kind==Kind::NMOS || d.kind==Kind::PMOS || d.kind==Kind::NPN || d.kind==Kind::PNP)
            for (int i : d.pin) terminal[fixed.find(i+1)]=true;
    auto lift = [&](const Device& d) {
        int a=fixed.find(d.pin[0]+1), b=fixed.find(d.pin[1]+1);
        if (a==b) return false;
        if (!a || !b) return compact || storage[a ? a : b] || terminal[a ? a : b];
        return !compact && storage[a] && storage[b];
    };
    // A loop needs an independent voltage balance around the loop.
    // Two links in parallel, for example, can share the correct total
    // current but divide it incorrectly when both drops are sub-ULP.
    // Include DC constraints and any unlifted contacts in this test.
    NodeGroups groups(c.nodes+1);
    auto join = [&](const Device& d) { return groups.join(d.pin[0]+1,d.pin[1]+1); };
    for (const auto& d : c.devices)
        if (d.kind == Kind::V || d.kind == Kind::L ||
            (candidate(d) && !lift(d))) join(d);
    std::unique_ptr<Circuit> lifted;
    for (size_t i=0; i<c.devices.size(); ++i) {
        const auto& d = c.devices[i];
        if (!candidate(d) || !lift(d)) continue;
        if (!join(d)) return {};
        if (!lifted) lifted = std::make_unique<Circuit>(c);
        lifted->devices[i].branch = lifted->size();
        lifted->names.push_back("i(" + d.name + ")");
    }
    return lifted;
}

// At a voltage corner only one representable interval may remain
// to resolve junction displacement current. Keep this extension to
// voltage drives with resistive loads. Follow ideal DC offsets and
// ammeters, stopping at fixed supplies.
bool resistive_voltage_drives(const Circuit& c) {
    NodeGroups fixed(c.nodes+1);
    for (const auto& d : c.devices)
        if (d.kind == Kind::V && d.source.wave == Wave::DC)
            fixed.join(d.pin[0]+1,d.pin[1]+1);
    vector<bool> driven(c.nodes+1);
    for (const auto& d : c.devices)
        if (d.kind == Kind::V && d.source.wave != Wave::DC)
            for (int i : {0,1}) driven[fixed.find(d.pin[i]+1)] = true;
    driven[0] = false;
    for (const auto& d : c.devices) {
        if (d.kind == Kind::V || d.kind == Kind::I || d.kind == Kind::R) continue;
        for (int pin : d.pin)
            if (driven[fixed.find(pin+1)]) return false;
    }
    return true;
}

// Irregular coupled RC can have thousands of distinct short time constants.
// SDIRK2 repeatedly resolves local curvature even on the quiet lanes. Use
// projected charge after the exact paths decline, but only with positive
// shunts on both ends of each link (the storage block is then positive
// definite) and no prescribed slope on a capacitor. Uncoupled trees with
// near-ideal contacts can be much slower under BDF at tight tolerances.
bool coupled_rc(const Circuit& c) {
    vector<bool> shunt(c.nodes);
    for (const auto& d : c.devices) {
        int a = d.pin[0], b = d.pin[1];
        switch (d.kind) {
        case Kind::C:
            if (!(d.value > 0) || a == b) return false;
            if (a < 0 || b < 0) shunt[std::max(a,b)] = true;
            break;
        case Kind::R:
            if (!(d.value > 0)) return false;
            break;
        case Kind::V:
            if ((a < 0) == (b < 0) || (d.source.wave != Wave::DC &&
                d.source.wave != Wave::Pulse && d.source.wave != Wave::PWL)) return false;
            break;
        default: return false;
        }
    }
    bool link = false;
    for (const auto& d : c.devices) {
        int a = d.pin[0], b = d.pin[1];
        if (d.kind == Kind::C && a >= 0 && b >= 0) {
            if (!shunt[a] || !shunt[b]) return false;
            link = true;
        }
        if (d.kind == Kind::V && shunt[std::max(a,b)]) return false;
    }
    return link;
}

// Linear state-space models integrate sums of controlled currents into
// independent grounded capacitors. Near each state's turning points the
// SDIRK feedback check can dominate the entire grid. BDF projects the
// feedback defect through the static Jacobian instead. Keep prescribed
// slopes off the states and leave general RC interconnects alone.
bool driven_integrators(const Circuit& c) {
    if (!std::isfinite(c.opt.maxstep)) return false;
    vector<bool> state(c.nodes+1);
    for (const auto& d : c.devices) {
        int p=d.pin[0], n=d.pin[1];
        switch (d.kind) {
        case Kind::C:
            if ((p<0)==(n<0) || !(d.value>0)) return false;
            state[std::max(p,n)+1]=true;
            break;
        case Kind::V:
            if (d.source.wave!=Wave::DC && d.source.wave!=Wave::PWL &&
                d.source.wave!=Wave::Pulse) return false;
            break;
        case Kind::G: case Kind::R: break;
        default: return false;
        }
    }
    bool coupled=false;
    for (const auto& d : c.devices) {
        auto [p,n,u,v]=d.pin;
        if (!state[p+1] && !state[n+1]) continue;
        if (d.kind==Kind::C) continue;
        if (d.kind!=Kind::G) return false;
        coupled |= d.value && (state[u+1] || state[v+1]);
    }
    return coupled && resistive_voltage_drives(c);
}

// At inversion onset capMod=0 can have a finite charge gap.
// Endpoint interpolation may skip it even on a smooth gate ramp.
bool bsim_charge(const Device& d) {
#ifdef MIRCH_BSIM4
    return d.bsim && (!d.model.bsim_params || std::ranges::none_of(*d.model.bsim_params,
        [](const auto& p) { return p.first=="capmod" && p.second==0; }));
#else
    (void)d;
    return false;
#endif
}

// Independent sine drives have a known slope everywhere after startup.
// BDF can project their instantaneous displacement currents even without
// a gate resistor. Exclude voltage feedback, current cutset excitation
// and slope jumps. A series DC offset or ammeter leaves a gate prescribed.
bool sine_bsim_gates(const Circuit& c) {
    if (c.prebias || c.opt.rtol>1e-4) return false;
    NodeGroups fixed(c.nodes+1);
    for (const auto& d : c.devices) {
        if (d.physics) return false;
        switch (d.kind) {
        case Kind::V:
            if (d.source.wave!=Wave::DC &&
                (d.source.wave!=Wave::Sin || sine::delay(d.source.args))) return false;
            fixed.join(d.pin[0]+1,d.pin[1]+1);
            break;
        case Kind::I:
            if (d.source.wave!=Wave::DC) return false;
            break;
        case Kind::C: case Kind::L: case Kind::R:
            if (!(d.value>0)) return false;
            break;
        case Kind::NMOS: case Kind::PMOS:
            if (!bsim_charge(d)) return false;
            break;
        default: return false;
        }
    }
    for (const auto& d : c.devices)
        if ((d.kind==Kind::NMOS || d.kind==Kind::PMOS) && fixed.find(d.pin[1]+1)!=0)
            return false;
    return true;
}

// A buffered sampling capacitor can see both the clock edges and the much
// slower feedback pole. Likewise, a sine-driven CMOS loop can include a
// smooth behavioral phase integrator. Neither needs an event locator.
// Keep this extension to loaded BSIM4 networks without magnetic storage.
bool driven_bsim_rc(const Circuit& c, bool timed) {
    return std::ranges::all_of(c.devices, [timed](const Device& d) {
        switch (d.kind) {
        case Kind::C: case Kind::R: case Kind::E: return true;
        case Kind::I: return d.source.wave == Wave::DC;
        case Kind::V:
            return d.source.wave == Wave::DC || d.source.wave == (timed ? Wave::Sin : Wave::Pulse);
        case Kind::NMOS: case Kind::PMOS:
            // A behavioral voltage source directly on intrinsic charge can
            // defeat the BDF algebraic projection at a smooth sine sample.
#ifdef MIRCH_BSIM4
            return bsim_charge(d) && (!timed || bsim_intrinsic_pins(d)[1] != d.pin[1]);
#else
            return false;
#endif
        case Kind::Physics: {
            if (!timed || !d.physics || !d.physics->behavior || d.branch < 0 ||
                !d.physics->current_inputs.empty()) return false;
            const auto* law = d.physics->model->build.target<BehaviorLaw>();
            return law && !law->unlatched_condition && !law->dynamic_condition &&
                   std::ranges::none_of(law->states, &BehaviorLaw::State::differentiate);
        }
        default: return false;
        }
    });
}

// A smooth voltage law can directly prescribe Vgs even with gate
// overlap charge. Avoid controlling the trajectory by interpolation of
// the two SDIRK stage currents through that law. BDF projects the
// charge defect instead. Keep discontinuities and sensed currents out.
bool smooth_gate_converter(const Circuit& c) {
    if (c.prebias || c.opt.rtol>1e-4) return false;
    bool overlap=false, junction=false, load=false, capacitor=false;
    vector<bool> pulse(c.nodes);
    vector<const Device*> laws(c.nodes);
    for (const auto& d : c.devices) {
        auto [p,n,s,b] = d.pin;
        if (d.physics && d.physics->behavior) {
            auto law=d.physics->model->build.target<BehaviorLaw>();
            if (!law || d.branch<0 || p<0 || laws[p] || d.physics->guarded || d.physics->reads_time ||
                !d.physics->current_inputs.empty() || !law->states.empty()) return false;
            laws[p]=&d;
        } else if (junction_diode(d)) {
            if (junction_storage(d)) {
                if (!(junction_resistance(d,c.opt.temp_c+273.15)>0)) return false;
                junction=true;
            }
        } else {
            if (d.physics || (d.kind!=Kind::V && d.source.wave!=Wave::DC)) return false;
            switch (d.kind) {
            case Kind::V:
                if (d.source.wave==Wave::DC) break;
                if (d.source.wave!=Wave::Pulse || (p<0)==(n<0)) return false;
                pulse[std::max(p,n)]=true;
                break;
            case Kind::R:
                if (!(d.value>0)) return false;
                load=true;
                break;
            case Kind::L: break;
            case Kind::C: capacitor |= d.value>0; break;
            case Kind::D: break;
            case Kind::NMOS: case Kind::PMOS:
                if (d.model.level!=1 || n<0 || s!=b) return false;
                overlap |= d.model.cgs>0 || d.model.cgd>0;
                break;
            default: return false;
            }
        }
    }
    if (!overlap || !junction || !load || !capacitor) return false;
    for (const auto& d : c.devices) if (d.kind==Kind::NMOS || d.kind==Kind::PMOS) {
        auto gate=laws[d.pin[1]];
        if (!gate || gate->pin[1]!=d.pin[2]) return false;
        const auto& law=*gate->physics;
        bool carrier=false;
        for (int j=2; j<law.model->num_external_ports(); ++j) {
            int i=law.resolved_pins[j];
            if (i>=0 && pulse[i]) carrier=true;
        }
        if (!carrier) return false;
    }
    return true;
}

// A forced winding behind a weak shunt can spend the entire run
// resolving the slope of its algebraic voltage. Identify fast RL modes
// separately from current cutsets and active feedback. This only selects
// an integrator. The shunt and the startup transient stay in the solve.
bool fast_rl(const Circuit& c) {
    auto shunt = [](const Device& d) {
        return d.kind == Kind::G && d.value > 0 &&
               d.pin[0] == d.pin[2] && d.pin[1] == d.pin[3];
    };
    NodeGroups rails(c.nodes+1), paths(c.nodes+1);
    double frequency=0, inductance=0, conductance=0;
    for (const auto& d : c.devices) {
        int p=d.pin[0], n=d.pin[1];
        switch (d.kind) {
        case Kind::V: rails.join(p+1,n+1); paths.join(p+1,n+1); break;
        case Kind::I: break;
        case Kind::G:
            if (!shunt(d)) break;
            conductance+=d.value;
            paths.join(p+1,n+1);
            break;
        case Kind::R:
            if (d.value<=0) return false;
            conductance+=1/d.value;
            paths.join(p+1,n+1);
            break;
        case Kind::L: inductance+=d.value; break;
        default: return false;
        }
        if (d.source.wave==Wave::DC) continue;
        if (d.source.wave!=Wave::Sin || sine::delay(d.source.args) || sine::damping(d.source.args))
            return false;
        frequency=std::max(frequency,d.source.args[2]);
    }
    // Small omega*L/R compared with an order-two controller's step
    // scale. Sum parallel conductances so splitting a load is neutral.
    if (!(sine::tau*frequency*inductance*conductance < std::cbrt(c.opt.rtol))) return false;
    for (const auto& d : c.devices) {
        auto [p,n,u,v]=d.pin;
        if (d.kind==Kind::G && !shunt(d) && rails.find(u+1)!=rails.find(v+1)) return false;
        if (d.kind==Kind::L && paths.find(p+1)!=paths.find(n+1)) return false;
    }
    return true;
}

// Choose once, after exact and structural methods have declined. Eligibility
// is a cost heuristic. A failed integration must reach
// the caller with its own diagnostics, never restart on a different grid.
TranMethod integrator(const Circuit& c, const Request& request, bool delayed, bool switched, Stats& stats) {
    auto choose = [&](TranMethod method, const char* why) {
        stats.dispatch = why;
        return method;
    };
    if (c.opt.method != TranMethod::Auto)
        return choose(c.opt.method,"Explicit transient method.");
    if (delayed) return choose(TranMethod::Sdirk2,"Delayed lines require propagation history.");
    if (switched) return choose(TranMethod::Sdirk2,"Latched switches require event localization.");
    if (!request.specialized() && smooth_rc_feedback(c))
        return choose(TranMethod::Bdf,"Smooth behavioral feedback with independent capacitor states.");
    if (c.opt.given)
        return choose(TranMethod::Sdirk2,"Explicit storage release can amplify tiny startup imbalances.");
    // Declined trajectory shortcuts leave the original circuit intact.
    // Only a successful fold passes a transformed circuit here.
    if (request.strategy == Strategy::Fold)
        return choose(TranMethod::Sdirk2,"Retained the folded circuit's trajectory.");

    if (pwm_rectifier(c))
        return choose(TranMethod::Bdf,"Continuous PWM gate controller with winding and junction storage.");

    if (driven_channels(c))
        return choose(TranMethod::Bdf,"Independent voltage controls on insulated MOS gates with LC filtering.");

    // Match excitation and storage once per region. Splitting parallel
    // channels must not change the method.
    bool nmos = false, pmos = false, compact = false, storage = false;
    bool voltage = false, current = false, winding = false, transconductance = false;
    bool timed = false, sine = false, bipolar_or_jfet = false, analog = false;
    bool extra_laws = false, diode_filter = true, coupled = false, junction = false, rectifier = false;
    bool bipolar_charge = false, bipolar_network = true, contacted = true;
    for (const auto& d : c.devices) {
        if (moving_storage(d))
            return choose(TranMethod::Sdirk2,"Time-dependent storage.");
        if (d.physics && d.physics->guarded)
            return choose(TranMethod::Sdirk2,"Time-dependent or event-driven device equation.");
        timed |= d.physics && d.physics->reads_time;
        sine |= d.source.wave == Wave::Sin;
        junction |= d.kind == Kind::D || junction_diode(d);
        rectifier |= junction_diode(d) && !junction_breakdown(d);
        // A sinusoidally voltage-driven diode filter has smooth forcing
        // and stiff junction storage. Exclude active devices, switching
        // edges and current drives that can constrain a winding slope.
        bool passive = d.kind == Kind::C || d.kind == Kind::L || d.kind == Kind::R ||
                       d.kind == Kind::D || junction_diode(d);
        // Contacts put all intrinsic charge behind resistive drops. A
        // prescribed voltage slope cannot directly force its derivative.
        if (d.kind == Kind::NPN || d.kind == Kind::PNP) {
            const auto& q = *d.model.bipolar;
            bipolar_network &= !q.cjs;
            contacted &= q.rb && q.rc && q.re;
            bipolar_charge |= q.stores_charge();
        } else bipolar_network &= passive || d.kind == Kind::I || d.kind == Kind::V;
        diode_filter &= passive || d.kind == Kind::K ||
                        ((d.kind == Kind::V || d.kind == Kind::I) && d.source.wave == Wave::DC) ||
                        (d.kind == Kind::V && d.source.wave == Wave::Sin && !sine::delay(d.source.args));
        switch (d.kind) {
        case Kind::I: current |= d.source.wave != Wave::DC; break;
        case Kind::V: voltage |= d.source.wave != Wave::DC; break;
        case Kind::G: transconductance |= d.value != 0; break;
        case Kind::L: winding = true; break;
        case Kind::C: storage |= d.value > 0; break;
        case Kind::NPN: case Kind::PNP:
            bipolar_or_jfet = true;
            break;
        case Kind::Physics:
            // A conduction-only diode leaves the SDIRK2 current
            // sampling grid independent of direct device probes.
            if (junction_diode(d)) analog |= junction_storage(d);
            else if (d.physics && d.physics->model == &jfet_model()) bipolar_or_jfet = true;
            else if (d.physics && d.physics->behavior && d.branch < 0) analog = true;
            else extra_laws = true;
            break;
        case Kind::K: coupled = true; break;
        case Kind::OSDI:
            extra_laws = true;
            break;
        case Kind::NMOS: case Kind::PMOS:
            nmos |= d.kind == Kind::NMOS;
            pmos |= d.kind == Kind::PMOS;
            extra_laws |= d.model.level != 1;
            compact |= d.model.level == 54 || d.model.uses_osdi();
            storage |= d.model.cgs > 0 || d.model.cgd > 0;
            break;
        default: break;
        }
    }
    if (compact && storage && voltage && (timed ? nmos && pmos : nmos != pmos) &&
        driven_bsim_rc(c,timed))
        return choose(TranMethod::Bdf,timed ? "Sine-driven BSIM4 CMOS with smooth behavioral voltage drive."
                                            : "Pulse-driven BSIM4 network with capacitive storage.");
    if (timed)
        return choose(TranMethod::Sdirk2,"Time-dependent or event-driven device equation.");
    const bool prescribed = compact && storage && voltage && sine && nmos != pmos && sine_bsim_gates(c);
    if (prescribed || ((voltage || current) && nmos && pmos && (compact || storage))) {
        // Short-step compact charge increments are available in BDF.
        // Tightening either tolerance alone need not change methods.
        // An underdamped package can force BDF2 over many cycles.
        // A tight step budget may have too little margin over the
        // mandatory grid for even one order-two refinement (h ~ tol^1/3).
        if (compact && winding && c.opt.maxsteps*std::cbrt(c.opt.rtol) < c.opt.stop/c.opt.maxstep)
            return choose(TranMethod::Sdirk2,"Limited step budget for compact winding modes.");
        // A sensed winding voltage is a flux derivative. Across a
        // compact channel reversal, extrapolating its endpoint KCL can
        // ask for smaller steps than the charge subtraction resolves.
        if (compact && winding) {
            const auto sensors = sdirk::Feedback(c,false,false).controllers();
            for (const auto& d : c.devices) if (d.kind == Kind::L)
                for (int pin : {d.pin[0],d.pin[1]}) if (pin >= 0 && sensors[pin])
                    return choose(TranMethod::Sdirk2,"Controlled winding feedback with compact charge.");
        }
        if (prescribed)
            return choose(TranMethod::Bdf,"Sinusoidal drive with prescribed BSIM4 gates and capacitive storage.");
        return choose(TranMethod::Bdf,"Driven CMOS network with capacitive storage.");
    }
    if (winding && voltage && extra_laws && (nmos || pmos) && smooth_gate_converter(c))
        return choose(TranMethod::Bdf,"Smooth pulse-controlled MOS gate with overlap and winding storage.");
    if (winding && current && !voltage && (nmos || pmos) && current_driven_tank(c))
        return choose(TranMethod::Bdf,"Current-excited MOS tank with junction storage.");
    // Releasing a clamped DC bias also excites the storage. On fixed RC
    // networks BDF projects the algebraic voltages at both endpoints.
    // These can move independently of the voltage on a floating capacitor.
    if (c.prebias.release_at_zero && nmos && pmos && storage &&
        (compact || (!voltage && !current && c.opt.rtol<=1e-4)) &&
        std::ranges::all_of(c.devices, [compact](const Device& d) {
            return d.kind == Kind::R || d.kind == Kind::C || d.kind == Kind::I ||
                   d.kind == Kind::V || ((d.kind == Kind::NMOS || d.kind == Kind::PMOS) &&
                                         d.model.level == (compact ? 54 : 1));
        }))
        return choose(TranMethod::Bdf,"Clamped bias release in a capacitively loaded CMOS network.");
    // DC rails impose no slope changes after the clamp is removed.
    // Keep the driven bipolar path's charge and accuracy requirements.
    if (c.prebias.release_at_zero && !voltage && !current && !winding &&
        bipolar_network && bipolar_charge && storage && c.opt.rtol <= 1e-4)
        return choose(TranMethod::Bdf,"Clamped bias release in a bipolar RC network with junction charge.");
    if (winding && voltage && (nmos || pmos) && pulsed_mos_rectifier(c,true))
        return choose(TranMethod::Bdf,"Pulse-driven MOS converter with rectifying junctions and winding storage.");
    if (!c.prebias && c.opt.rtol <= 1e-4) {
        if (request.strategy == Strategy::Auto && voltage && storage && !winding &&
            !current && !sine && !extra_laws && coupled_rc(c))
            return choose(TranMethod::Bdf,"Resistively driven RC network with shunted coupling capacitors.");
        if (transconductance && voltage && storage && !winding && !current && !sine &&
            driven_integrators(c))
            return choose(TranMethod::Bdf,"Voltage-driven linear transconductance integrators.");
        if (sine && winding && !storage && !coupled && fast_rl(c))
            return choose(TranMethod::Bdf,"Fast resistively shunted winding with sinusoidal drive.");
        // With no charge or flux each point is a static solve. Use BDF's
        // variable-order interpolation on smooth drives. Keep timed,
        // switched and controlled sources on their original paths.
        if (sine && bipolar_network && (junction || bipolar_or_jfet) &&
            !storage && !winding && !bipolar_charge && !analog &&
            std::ranges::all_of(c.devices, [](const Device& d) {
                return d.source.wave == Wave::DC ||
                    (d.source.wave == Wave::Sin && !sine::delay(d.source.args));
            }))
            return choose(TranMethod::Bdf,"Sinusoidal drive of a memoryless junction network.");
        // Prescribed sine slopes also allow instantaneous projection
        // when intrinsic bipolar charge is the only storage.
        if (sine && bipolar_charge && sinusoidal_bipolar(c))
            return choose(TranMethod::Bdf,"Sinusoidal drive with intrinsic bipolar storage.");
        if ((voltage || current) && bipolar_network && bipolar_charge && (storage || winding)) {
            if (contacted)
                return choose(TranMethod::Bdf,"Driven bipolar charge behind series contacts.");
            if (!voltage || resistive_voltage_drives(c))
                return choose(TranMethod::Bdf,"Bipolar charge isolated from prescribed voltage slopes.");
        }
        // A zero-flux mode imposes an algebraic voltage ratio, which
        // can defeat the BDF endpoint projection even with smooth drive.
        // For additional storage laws require the same full-rank
        // rectifier and resistive contacts as the converter controls.
        if (winding && storage && sine && (analog || rectifier) &&
            (diode_filter ? !coupled || validate_couplings(c) : coupled && sine_rectifier(c)))
            return choose(TranMethod::Bdf,"Sinusoidal diode network with LC filtering.");
    }
    if ((voltage || current) && storage && (nmos || pmos || bipolar_or_jfet || analog)) {
        if (c.prebias || extra_laws || coupled)
            return choose(TranMethod::Sdirk2,"Prebias or additional device laws outside the CMOS path.");
        // A slope change can leave only one tick before the next
        // observation. Differencing two rounded depletion charges loses
        // the base or gate current there. SIN drives enable instantaneous
        // endpoint projection in BDF, including at unrelated corners.
        if (bipolar_or_jfet && !sine)
            return choose(TranMethod::Sdirk2,"Bipolar or JFET charge without sinusoidal projection.");
        // Loose controls can underresolve a conducting transition in a
        // switching converter. Retain SDIRK2 for other non-MOS LC modes.
        if (winding && (!(nmos || pmos) || c.opt.rtol > 1e-4))
            return choose(TranMethod::Sdirk2,"Winding without a tightly controlled MOS drive.");
        return choose(TranMethod::Bdf,"Driven nonlinear network with capacitive storage.");
    }
    return choose(TranMethod::Sdirk2,"No driven nonlinear charge network identified.");
}

// Keep waveform recording downstream of accepted steps. A change to the
// saved window or channel list must never alter the integration grid.
class Trace {
    const Meter& meter;
    const Request& request;
    TraceFile file;
    double marker = infinity;
    Vec right;
public:
    Trace(const Circuit& c, const Request& flags, const Meter& m) : meter(m), request(flags), file(c,flags) {}
    void jump(double t, const Vec& x) {
        if (!request.tracing()) return;
        // The meter sees the physical corner. Mark the right limit
        // only if there is room before the next accepted sample.
        marker = std::nextafter(t,infinity);
        if (marker >= request.trace_from && marker <= request.trace_to)
            right = request.trace_probes.empty() ? x : meter.signals();
    }
    void sample(double t, const Vec& x) {
        if (!request.tracing()) return;
        if (marker < t) file.row(marker,right);
        marker = infinity;
        file.row(t,request.trace_probes.empty() ? x : meter.signals());
    }
    void finish() { file.finish(); }
};
} // namespace

// The seed needs all the shooting coordinates. Skip transient reductions
// and centering, and keep one step budget for startup and orbit trials.
void shooting_warmup(const Circuit& input, const Sample& sample, Stats& stats) {
    if (integrator(input,{},false,false,stats) == TranMethod::Bdf) {
        Circuit c = input;
        c.queries.clear(); // Transient measurements may extend beyond warmup.
        Meter meter(c,&stats);
        MosSamples mos(c);
        bdf(c,meter,[&](double t,const Vec& x) { meter.sample(t,x); sample(t,x); },
            [&](double t,const Vec& x) { meter.jump(t,x); },stats,nullptr,mos);
    } else if (std::any_of(input.devices.begin(),input.devices.end(),
                   [](const Device& d){ return d.source.wave==Wave::Sin; })) {
        // A driven seed consumes the final state only. It needs no
        // crossing interpolation inside a refined commutation tick.
        transient(input,sample,stats,{},[](double,const Vec&,const Vec&){});
    } else transient(input,sample,stats);
}

Results integrate(const Circuit& input, const Request& flags, Stats& stats, bool delayed, bool generic) {
    auto lifted = delayed ? nullptr : contact_currents(input);
    bool centered = !delayed && center_voltages(input,lifted);
    const Circuit& original = lifted ? *lifted : input;
    std::optional<Switches> switches;
    // Line history and the integrator must update the same circuit, even
    // when a continuous slope change is the only guard needing a latch.
    if (has_switches(original) || (delayed && BehaviorEvents::latched(original,true)))
        switches.emplace(original,delayed);
    const Circuit& c = switches ? switches->network : original;
    if (!switches && !generic && !delayed && !flags.tracing() && flags.strategy == Strategy::Auto) {
        Results out;
        if (passive_radau(c,out,stats)) return out;
    }
    Meter meter(c,&stats,flags.trace_probes);
    MosSamples mos(c);
    if (!mos.empty()) {
        if (delayed || c.opt.given || c.prebias)
            throw Error("E_PROBE","Transient MOS currents require a DC bias start without delayed lines.");
        meter.observe(mos);
    }
    Trace trace(c,flags,meter);
    auto sample = [&](double t, const Vec& x) {
        if (t==0 && !stats.dc_floating.empty() && flags.tracing() && flags.trace_probes.empty())
            throw Error("E_SINGULAR","An all-node trace would expose an undetermined stack voltage. Select trace probes or add physical storage.");
        meter.sample(t,x);
        trace.sample(t,x);
    };
    auto jump = [&](double t, const Vec& x) {
        meter.jump(t,x);
        trace.jump(t,x);
    };
    auto unresolved = [&](double end, const Vec& exempted, const Vec& mean) {
        meter.unresolved(end,exempted,mean);
    };
    bool scheduled = switches && !delayed && switches->affine_controls();
    auto method = integrator(c, flags, delayed, switches.has_value(), stats);
    if (scheduled && c.opt.method == TranMethod::Auto &&
        flags.strategy != Strategy::Fold && switches->rectifier(true)) {
        method = TranMethod::Bdf;
        stats.dispatch = "Scheduled switches with winding and junction or switch capacitance.";
    }
    if (centered) stats.dispatch += " Using local DC voltage references.";
    if (method == TranMethod::Bdf || method == TranMethod::Trap) {
        if (switches && !scheduled)
            throw Error("E_OPTION", "BDF and trap need PWL, PULSE or DC voltage drives directly across switch controls.");
        if (!flags.tracing()) meter.sole_consumer();
        auto results = bdf(c,meter,sample,jump,stats,flags.profile,mos,
                           switches ? &*switches : nullptr,flags.bdf_grid);
        if (stats.method != method_name(method))
            throw Error("E_OPTION", "Requested transient method unavailable.");
        trace.finish();
        return results;
    }
    if (delayed) {
        auto mode = generic ? LineMode::Generic : flags.tracing() ? LineMode::Trace : LineMode::Auto;
        line(c,sample,stats,mode,jump,unresolved,switches ? &*switches : nullptr);
    } else if (switches) switched_transient(*switches,sample,stats,jump,unresolved,flags.profile,
                                          mos.empty() ? nullptr : &mos);
    else transient(c,sample,stats,jump,unresolved,flags.profile,mos.empty() ? nullptr : &mos);
    auto results = meter.finish();
    trace.finish();
    return results;
}
} // namespace mirch
