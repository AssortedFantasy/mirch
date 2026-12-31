#include "cli.hpp"
#include "diagnose.hpp"
#include "diode.hpp"
#include "magnetics.hpp"
#include "mi.hpp"
#include "native_measure.hpp"
#include "storage.hpp"
#include "stamp.hpp"
#ifdef MIRCH_BSIM4
#include "geometry_bins.hpp"
#endif
#include <algorithm>
#include <cctype>

#include <charconv>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <unordered_set>

namespace mirch {
namespace {
string number(double x, int digits = 7) {
    char buf[64];
    auto result = std::to_chars(buf,buf+sizeof(buf),x,std::chars_format::general,digits);
    return string(buf,result.ptr);
}

constexpr const char* prefixes[] = {"a","f","p","n","u","m","","k","M","G","T"};

} // namespace

string engineering(double x, const string& unit, int digits) {
    if (unit.empty() || unit == "1") return number(x,digits);
    if (x == 0) return "0 " + unit;
    // A prefix on a powered base unit is itself raised to that power.
    // Keep the decimal scale explicit for compound dimensions.
    if (unit.find_first_of("^*/") != string::npos || unit == "deg" || unit == "dB" || unit == "%" || std::abs(x)<1e-18 || std::abs(x)>=1e15)
        return number(x,digits) + " " + unit;
    int group = std::clamp(int(std::floor(std::log10(std::abs(x))/3)),-6,4);
    double value = x/std::pow(1000.,group);
    if (std::abs(value) >= 999.999999 && group < 4) { value /= 1000; ++group; }
    return number(value,digits) + " " + prefixes[group+6] + unit;
}

namespace {
// Requested coordinates are inputs. Preserve their shortest round-trip
// decimal so a point just after a corner cannot appear to be on it.
// Shift the decimal point as text: floating-point rescaling can lose a bit.
string coordinate(double t) {
    if (!(t > 0) || !std::isfinite(t)) return number(t) + " s";
    char buf[32];
    auto result = std::to_chars(buf,buf+sizeof(buf),t,std::chars_format::scientific);
    string text(buf,result.ptr);
    auto e = text.find('e');
    int exponent = std::stoi(text.substr(e+1));
    if (exponent < -18 || exponent >= 15) return text + " s";
    text.resize(e);
    if (text.size() > 1) text.erase(1,1);
    size_t lead = (exponent+18)%3+1;
    if (text.size() <= lead) text.resize(lead,'0');
    else text.insert(lead,1,'.');
    return text + " " + prefixes[(exponent+18)/3] + "s";
}

string span(double a, double b) {
    return coordinate(a) + " to " + coordinate(b);
}

string question(const Query& q, const Circuit& c) {
    Analysis analysis = c.opt.analysis;
    if (analysis == Analysis::Op || analysis == Analysis::DC || analysis == Analysis::TF || q.probe.starts_with("elapsed(") || q.probe.starts_with("delivered("))
        return q.probe;
    if (analysis == Analysis::Tran) {
        if (q.when >= 0) return (q.metric == Metric::Deriv ? "derivative of " : "") +
                                q.probe + " at " + c.queries.at(q.when).name;
        if (q.point()) return (q.metric == Metric::Deriv ? "derivative of " : "") +
                              q.probe + " at " + coordinate(q.at);
        string window = "  " + span(q.from,q.to);
        if (q.metric == Metric::Fourier)
            return q.probe + " THD at " + engineering(q.fundamental,"Hz") + window;
        if (q.metric == Metric::Settled) {
            string text = q.probe + " settled";
            const char* u = q.signal_unit();
            if (q.lower != -infinity) text += " >= " + engineering(q.lower,u);
            if (q.upper != infinity) text += " <= " + engineering(q.upper,u);
            return text + window;
        }
        if (q.crossing())
            return q.probe + (q.metric == Metric::Rise ? " rise " : q.metric == Metric::Fall ? " fall " : " crossing ") +
                   std::to_string(q.count) + " at " + engineering(q.level,q.signal_unit()) + window;
        return q.probe + (q.metric == Metric::Integral ? " integral" :
                          q.metric == Metric::Avg ? " average" :
                          q.metric == Metric::Rms ? " RMS" :
                          q.metric == Metric::PeakToPeak ? " peak-to-peak" :
                          q.metric == Metric::Min ? " minimum" : " maximum") + window;
    }
    string op = q.metric == Metric::Mag ? "magnitude" : q.metric == Metric::Phase ? "phase" :
                q.metric == Metric::Decibels ? "dB" : q.metric == Metric::UnwrappedPhase ? "unwrapped phase" :
                q.metric == Metric::Real ? "real" : "imaginary";
    if (q.band == Metric::Find)
        op += " at " + (q.when < 0 ? engineering(q.at,"Hz") : c.queries.at(q.when).name);
    else if (q.frequency_crossing()) {
        op += q.band == Metric::Rise ? " rise " : q.band == Metric::Fall ? " fall " : " crossing ";
        op += (q.count < 0 ? "last" : std::to_string(q.count)) + " at " + number(q.level) + " " + projection_unit(q);
        if (q.when >= 0) op += " minus " + c.queries.at(q.when).name;
    } else if (q.band != Metric::Value)
        op += q.band == Metric::Max ? " maximum" : q.band == Metric::Min ? " minimum" :
              q.band == Metric::Avg ? " average" : " peak-to-peak";
    if (analysis == Analysis::HB)
        op += " (" + std::to_string(q.k) + "," + std::to_string(q.l) + ")";
    return q.probe + " " + op;
}

string describe(const Circuit& c) {
    if (c.opt.analysis == Analysis::TF) return "DC small-signal transfer";
    if (c.opt.analysis == Analysis::Op) return "Operating point";
    if (c.opt.analysis == Analysis::DC) {
        string s = "DC sweep of " + c.devices.at(c.sweep.inner.device).name;
        if (c.sweep.outer.count) s += " at each " + c.devices.at(c.sweep.outer.device).name;
        return s;
    }
    if (c.opt.analysis == Analysis::Tran)
        return "Transient to " + coordinate(c.opt.stop) +
               (c.prebias.release_at_zero ? " from .ic" : c.prebias ? " from prebias" : c.opt.given ? " from initial conditions" : " from DC bias");
    if (c.opt.analysis == Analysis::AC && c.opt.band.count)
        return "Small signal from " + engineering(c.opt.band.start,"Hz") + " to " + engineering(c.opt.band.stop,"Hz");
    if (c.opt.analysis == Analysis::AC) return "Small signal at " + engineering(c.opt.freq,"Hz");
    return "Harmonic balance at " + engineering(c.opt.freq,"Hz") +
           (c.opt.freq2 ? " and " + engineering(c.opt.freq2,"Hz") : "");
}

string reason(const string& m) {
    if (m=="exact-rc") return "Independent RC responses evaluated as exponentials.";
    if (m=="modal-rc" || m=="ladder-rc") return "RC modes evaluated in continuous time.";
    if (m=="polynomial-kcl") return "Integrated feed-forward current polynomials with bounded event searches.";
    if (m=="linear-flow") return "A linear system reduced to at most two storage states.";
    if (m=="pulse-rc-spectrum") return "Repeated pulses measured by combining the modes of all loaded branches.";
    if (m=="pulse-rc") return "One ramped pulse period propagated analytically across repeated cycles.";
    if (m=="line-periodic") return "Repeated lossless line reflections evaluated by period.";
    if (m=="line-bounded") return "Delayed echoes summed until discarded voltage and slope tails are bounded.";
    if (m=="rc-snapshot") return "Shared RC states at the requested observation times.";
    if (m=="rc-krylov" || m=="rc-mesh-krylov")
        return "Rational projection checked against the original passive RC network.";
    if (m=="rc-mesh") return "Continuous RC modes of the observed resistor meshes and their coupling.";
    if (m=="rc-forest") return "Continuous RC modes on the observed trees behind independent drives.";
    if (m.starts_with("ladder-")) return "Continuous RC modes on a uniform line with an open end.";
    if (m=="coupled-grid" || m=="coupled-edit") return "Continuous RC modes on a coupled array with structured ports.";
    if (m=="projected-rc") return "Reduced passive RC dynamics checked against the original equations.";
    if (m=="line-matched")
        return "A matched source absorbs unobserved reflections. SDIRK2 samples the delayed load at accepted steps.";
    if (m=="line-pwl") return "The line is propagated between delayed ramp and reflection events.";
    if (m=="radau6")
        return "Coupled RLC voltages sampled on six-stage Radau polynomials with endpoint balance checks.";
    if (m=="logic-radau") return "Local switching trajectories integrated on separate time grids.";
    if (m=="feed-rk4" || m=="feed-replay")
        return "Feed-forward transistor stages integrated using their upstream drive.";
    if (m=="memory") return "MOS storage and coupled capacitances integrated in local coordinates.";
    if (m=="trap")
        return "Trapezoidal terminal charge after backward Euler restarts. Check ringing and phase drift.";
    if (m=="bdf")
        return "Projected terminal charge with variable order. Dense samples interpolate accepted steps.";
    if (m=="sdirk2-charge")
        return "Full-window source charge uses both SDIRK stages. Other measurements use accepted endpoints.";
    if (m=="sdirk2" || m=="line-sdirk2")
        return "Sampled at accepted steps. Interpolation can miss pulses between samples.";
    if (m=="op-refined") return "DC equilibrium with extended precision. Probe small voltage differences directly to avoid rounding each endpoint.";
    if (m=="op-cutoff") return "Unloaded CMOS with undetermined off-state stack voltages. No leakage added.";
    if (m=="tf") return "DC Jacobian at the loaded bias. Resistance includes the attached loads.";
    if (m=="op") return "DC equilibrium. This alone does not establish stability.";
    if (m=="ac-floating")
        return "Local voltage differences on floating components. Checked every original current balance.";
    if (m.starts_with("ac") || m=="ports-ac")
        return "Linearized about DC bias. Complex voltages use real input phasors.";
    if (m.starts_with("hb")) return "Periodic response on a finite set of harmonics. Check spectral refinement.";
    return "See the method documentation for scope and error controls.";
}

string missing(const string& status) {
    if (status=="no_crossing_in_window") return "no crossing found";
    if (status=="unresolved_fundamental") return "fundamental unresolved";
    if (status=="unresolved_jump") return "value unresolved across a jump";
    if (status=="uncertain_crossing") return "crossing unresolved";
    if (status=="not_settled") return "outside at end";
    if (status=="uncertain_settling") return "settling unresolved";
    if (status=="uncertain_extremum") return "extremum unresolved";
    if (status=="undefined_reference") return "no shared AC reference";
    if (status=="undetermined_dc") return "floating off-state voltage";
    if (status=="zero_conductance") return "no incremental current, no finite resistance";
    if (status=="undefined_phase") return "undefined phase";
    return status;
}
} // namespace

void explain(const Circuit& c, const RunStats& s, const Request& request, std::ostream& out) {
    if (request.specialized()) {
        const bool used = (request.strategy==Strategy::Feed && s.method.starts_with("feed-"))
            || (request.strategy==Strategy::Logic && s.method=="logic-radau")
            || (request.strategy==Strategy::Extract && (s.method=="projected-rc" || s.method.starts_with("coupled-")))
            || (request.strategy==Strategy::Memory && s.method=="memory")
            || (request.strategy==Strategy::StageCharge && s.method=="sdirk2-charge")
            || request.strategy==Strategy::Fold;
        if (!used) out << "Requested method unavailable for this circuit and its measurements. Used " << s.method << ".\n";
    }
    if (!s.dispatch.empty()) out << s.dispatch << '\n';
    if (s.regions.empty()) out << s.method << "  " << reason(s.method) << '\n';
    else {
        out << "Independent circuit regions, largest " << s.largest << " unknowns\n";
        for (const auto& [method,n] : s.regions)
            out << "  " << n << " x " << method << "  " << reason(method) << '\n';
    }
    if (!s.hb_order_probe.empty() && s.hb_order_probe != "compared")
        out << "Higher-order comparison unavailable (" << s.hb_order_probe
            << "). Check these finite-order results against a settled transient.\n";
    if (!c.nodeset.empty())
        out << "Nodeset voltages only guide the DC search. Check the solved state and try opposite hints.\n";
    if (c.has_parallel) out << "Replicas follow the same history within each synchronized group.\n";
    if (!request.trace.empty())
        out << "Recording the trace selects an integrated trajectory. Compare results from this run.\n";
    if (s.steps || s.rejected)
        out << s.steps << " steps, " << s.rejected << " rejected. Local controls rtol="
            << number(c.opt.rtol) << ", atol=" << engineering(c.opt.atol,"V")
            << ". Refine before deciding a close comparison.\n";
    if (!request.races.empty())
        out << "Race refinement tests numerical sensitivity. It cannot certify event identity or order.\n";
}

void show(const Circuit& c, const Results& results, const RunStats& s, double elapsed,
          const vector<string>& asks, bool typed) {
    std::ostream& out = std::cout;
    out << describe(c);
    if (c.opt.temp_c != 27) out << " at " << number(c.opt.temp_c) << " °C";
    out << "  /  " << s.method << "  /  " << engineering(elapsed,"s",3) << '\n';
    if (s.dc_shunts) out << s.dc_shunts << " temporary shunt attempts, final bias unshunted\n";
    if (s.dc_stack_update)
        out << "Weak MOS stack bias, last Newton correction up to " << engineering(s.dc_stack_update,"V") << '\n';
    if (s.dc_supply_steps)
        out << s.dc_supply_steps << " supply ramp attempts, "
            << s.dc_relaxations << " with temporary voltage damping\n";
    if (!s.neutral_stack.empty()) {
        out << "Assuming zero initial net charge on floating stack nodes";
        for (size_t i=0; i<s.neutral_stack.size() && i<4; ++i) {
            const auto& [name,v]=s.neutral_stack[i];
            out << "  " << name << "=" << engineering(v,"V");
        }
        if (s.neutral_stack.size()>4) out << "  ...";
        out << "\nUse prebias to test a different history. No leakage added.\n";
    }
    if (!s.dc_floating.empty()) {
        out << "Undetermined stack voltages";
        for (size_t i=0; i<s.dc_floating.size() && i<4; ++i)
            out << "  " << c.names[s.dc_floating[i]];
        if (s.dc_floating.size() > 4) out << "  ...";
        out << '\n';
        if (c.opt.analysis==Analysis::Tran)
            out << "Using an algebraic coordinate only while the midpoint is undetermined. No leakage added.\n";
    }
    if (!s.ac_references.empty()) {
        out << "Local AC voltage origins";
        for (size_t i=0; i<s.ac_references.size() && i<4; ++i)
            out << "  " << c.names[s.ac_references[i]];
        if (s.ac_references.size() > 4) out << "  ...";
        out << "  (no ground connections added)\n";
    }
    if (c.prebias) {
        if (c.prebias.release_at_zero) out << "DC clamps released at time zero\n";
        else out << "Clamp currents to ground ramp linearly to zero by "
            << coordinate(c.prebias.current_ramp) << '\n';
        for (size_t i=0; i<c.prebias.clamps.size(); ++i) {
            const auto& clamp = c.prebias.clamps[i];
            out << "  " << c.names[clamp.node] << "  " << engineering(clamp.volts,"V")
                << "  " << engineering(s.clamp_currents.at(i),"A") << '\n';
        }
    }
    if (results.empty()) {
        out << "No measurements requested.";
        if (c.nodes > 0) out << " Try --ask 'sample v(" << c.names[0] << ")"
            << (c.opt.analysis == Analysis::Tran ? " at=" + number(c.opt.tstart) :
                c.opt.analysis == Analysis::Op ? "" : " mag") << "'.";
        out << '\n';
        return;
    }
    size_t width = 8;
    for (const auto& q : c.queries) width = std::max(width, q.name.size());
    // Show explicit requests first within each success/failure group.
    std::unordered_set<std::string_view> requested;
    for (std::string_view line : asks) {
        if (typed) {
            auto a = line.find_first_not_of(" \t\r\n");
            if (a != line.npos) requested.insert(line.substr(a,line.find_first_of(" \t\r\n=",a)-a));
        } else {
            input::Cursor in{line};
            requested.insert(input::measurement_header(in, true).name);
        }
    }
    size_t hidden = 0, shown = 0, unresolved = 0;
    for (bool ok : {false,true}) for (bool added : {true,false}) {
        for (size_t i=0; i<results.size(); ++i) {
            const auto& r = results[i];
            const auto& q = c.queries[i];
            if (ok != (r.status=="ok") || requested.contains(q.name)!=added) continue;
            if (!added && ++shown>20) { ++hidden; unresolved += !ok; continue; }
            out << (ok ? "  " : "! ") << std::left << std::setw(int(width)+2) << q.name
                << std::right << std::setw(17) << (ok ? engineering(r.value,r.unit,r.unit=="s" && q.count>10000 ? 14 : 7) : missing(r.status));
            if (ok && r.extremum_at>=0) out << " at " << engineering(r.extremum_at,"s",7);
            if (auto detail = question(q,c); detail != q.name) out << "  " << detail;
            if (i < s.measured_by.size()) out << "  [" << s.measured_by[i] << ']';
            out << '\n';
            if (r.spectrum) {
                const char* u = q.signal_unit();
                out << "    DC = " << engineering(r.spectrum->dc,u)
                    << "    Phase floor = " << engineering(r.spectrum->phase_floor,u) << '\n'
                    << "    #      Frequency             Peak             Phase      Peak / H1\n";
                const auto& h = r.spectrum->harmonics;
                for (size_t n=0; n<h.size(); ++n) {
                    double phase = h[n].phase_deg;
                    out << std::setw(5) << n+1 << std::setw(15) << engineering((n+1)*q.fundamental,"Hz")
                        << std::setw(17) << engineering(h[n].peak,u)
                        << "  " << std::setw(16) << (std::isfinite(phase) ? engineering(phase,"deg",5) : "-")
                        << std::setw(15) << (ok ? number(h[n].peak/h.front().peak) : "-") << '\n';
                }
            }
        }
    }
    if (hidden) {
        out << "  " << hidden << " additional measurements";
        if (unresolved) out << ", including " << unresolved << " unresolved";
        out << ". Use --json for all results.\n";
    }
}

bool describe_binding(const mi::Design& d, const string& name) {
    for (const auto& q : d.circuit.derived) if (q.name==name) {
        std::cout << q.name << "  " << q.probe << "  [" << q.unit() << "]\n";
        return true;
    }
    auto binding = [&](const string& key, const mi::Binding& b) {
        std::cout << "  " << key << " = " << engineering(b.value.value,mi::unit_name(b.value.dim),12)
                  << "  " << b.source.location();
        if (b.overridden) std::cout << "  (overridden)";
        std::cout << '\n';
        for (const auto& dep : b.dependencies) {
            const auto& v = d.parameters.at(dep);
            std::cout << "    from " << dep << " = " << engineering(v.value.value,mi::unit_name(v.value.dim),12)
                      << "  " << v.source.location() << '\n';
        }
    };
    if (auto it=d.parameters.find(name); it!=d.parameters.end()) {
        binding(it->first,it->second);
        return true;
    }
    if (auto node=d.nodes.find(name); node!=d.nodes.end()) {
        describe_node(d.circuit,node->second,std::cout);
        return true;
    }
    auto it=d.occurrences.find(name);
    if (it==d.occurrences.end()) return false;
    const auto& o=it->second;
    std::cout << name << "  " << o.type << "  " << o.source.location() << '\n';
    for (const auto& t : o.terminals) std::cout << "  " << t.name << '=' << t.net;
    std::cout << '\n';
    if (!o.model.empty()) {
        std::cout << "  model=" << o.model;
#ifdef MIRCH_BSIM4
        for (const auto& dev : d.circuit.devices) if (dev.name == name && dev.model.bsim_family)
            std::cout << "  bin_rule=" << dev.model.bsim_family->rule();
#endif
        std::cout << '\n';
    }
    if (o.definition) std::cout << "  defined at " << o.definition->location() << '\n';
    string prefix=name+".";
    for (auto j=d.parameters.lower_bound(prefix); j!=d.parameters.end() && j->first.starts_with(prefix); ++j)
        if (j->first.find('.',prefix.size())==string::npos) binding(j->first,j->second);
    auto initial=d.initial.find(name);
    if (initial!=d.initial.end()) std::cout << "  initial state at " << initial->second.location() << '\n';
    return true;
}

void describe_item(const Circuit& c, const string& name, bool typed) {
    auto matches = [&](const string& text) {
        if (typed) return name == text;
        return text.size() == name.size() && std::equal(name.begin(),name.end(),text.begin(),
            [](unsigned char a, unsigned char b) {return std::tolower(a)==std::tolower(b);});
    };
    bool found = false;
    std::ostringstream out;
    for (const auto& q : c.derived) if (matches(q.name)) {
        out << q.name << "  " << q.probe << "  [" << q.unit() << "]\n";
        found = true;
    }
    for (const auto& q : c.queries) if (matches(q.name)) {
        out << q.name << "  " << question(q,c) << "  [" << unit(q) << "]\n";
        found = true;
    }
    for (const auto& d : c.devices) if (matches(d.name)) {
        found = true;
        static constexpr const char* types[] = {"R","C","L","V","I","D","NMOS","PMOS","G","E","T","NPN","PNP","Physics","K","F","H","Switch","OSDI"};
        out << d.name << "  " << types[int(d.kind)] << "  " << d.origin << '\n';
#ifdef MIRCH_OSDI
        if (d.osdi_binding) {
            auto names = osdi_terminals(d);
            out << "  model=" << d.model.name << "  module=" << *d.model.osdi_module;
            for (size_t j = 0; j < names.size(); ++j) {
                int p = d.osdi_binding->pins.at(j);
                out << "  " << names[j] << "=" << (p < 0 ? "0" : c.names[p]);
            }
            for (auto& [key,val] : d.osdi_binding->parameters) out << "  " << key << "=" << val;
            out << '\n';
            continue;
        }
#endif
        if (d.kind == Kind::K) {
            auto [a,b] = d.windings;
            out << "  " << c.devices[a].name << " " << c.devices[b].name
                << "  k=" << number(d.value,12) << "  M=" << engineering(mutual_inductance(c,d),"H",12) << '\n';
            continue;
        }
        bool mos = d.kind==Kind::NMOS || d.kind==Kind::PMOS;
        bool bjt = d.kind==Kind::NPN || d.kind==Kind::PNP;
        bool four = mos || bjt || d.kind==Kind::T || d.kind==Kind::E || d.kind==Kind::G;
        bool jfet = d.physics && d.physics->model == &jfet_model();
        auto nodes = mos || jfet ? "dgsb" : bjt ? "cbes" : "pn";
        bool package = d.physics && d.physics->model == &thermal_case_model();
        for (int i=0;i<(package ? 0 : jfet ? 3 : four ? 4 : 2);++i) {
            if (i>=2 && !mos && !bjt && !jfet) out << "  " << (i==2 ? "p2" : "n2");
            else out << "  " << nodes[i];
            out << "=" << (d.pin[i]<0 ? "0" : c.names[d.pin[i]]);
        }
        if (int slot = thermal_sink_pin(d); slot >= 0)
            out << "  thermal_sink=" << (d.pin[slot]<0 ? "ambient" : c.names[d.pin[slot]]);
        out << '\n';
        if (!d.model.name.empty()) {
            out << "  model=" << d.model.name;
            if (d.physics) out << "  law=" << d.physics->model->id;
            else out << "  level=" << d.model.level;
#ifdef MIRCH_BSIM4
            if (d.model.bsim_family) out << "  bin_rule=" << d.model.bsim_family->rule();
            if (d.model.bsim_origin) out << "  defined at " << *d.model.bsim_origin;
#endif
            out << '\n';
        }
        if (mos) {
            out << "  l=" << engineering(d.l,"m");
#ifdef MIRCH_OSDI
            if (d.model.cmg()) out << "  nfin=" << d.nfin;
            else
#endif
                out << "  w=" << engineering(d.w,"m");
            if (d.delvto != 0) out << "  delvto=" << engineering(d.delvto,"V");
        } else if (d.kind==Kind::T)
            out << "  Z0=" << engineering(d.value,"Ohm") << "  delay=" << engineering(d.td,"s");
        else if (d.kind==Kind::R || d.kind==Kind::C || d.kind==Kind::L) {
            const auto u = d.kind==Kind::R ? "Ohm" : d.kind==Kind::C ? "F" : "H";
            out << "  " << engineering(d.value,u,12);
            if (d.model.basic_card) {
                const auto& p = d.model.basic().passive;
                out << " at " << number(p.celsius(c.opt.temp_c)) << " °C"
                    << "  nominal=" << engineering(d.nominal_value(),u,12) << " at " << number(p.tnom) << " °C";
                if (p.exponential) out << "  tce=" << p.tce;
                if (p.polynomial) out << "  tc1=" << p.tc1 << "  tc2=" << p.tc2;
            }
            if (c.opt.given && d.kind!=Kind::R) out << "  initial=" << engineering(d.ic,d.kind==Kind::C?"V":"A");
        } else if (d.kind==Kind::V || d.kind==Kind::I) {
            static constexpr const char* waves[] = {"DC","PWL","pulse","tone","mix","sin"};
            out << "  " << waves[int(d.source.wave)];
            const char* u = d.kind==Kind::V?"V":"A";
            if (d.source.wave==Wave::DC) out << " " << engineering(d.value,u);
            else out << "  " << d.source.args.size() << " parameters";
            if (d.source.ac) out << "  AC " << engineering(d.source.ac,u);
        } else if (bjt) out << "  area=" << d.value;
        else if (d.kind==Kind::D) {
            const auto& m = d.model.diode();
            auto [is, scale] = diode_data(d.model, c.opt.temp_c);
            out << "  Is=" << engineering(m.is,"A") << " at " << number(m.tnom) << " °C"
                << "  n=" << m.n << "  eg=" << m.eg << " eV  xti=" << m.xti
                << "\n  Is(T)=" << engineering(is,"A") << " at " << number(c.opt.temp_c) << " °C"
                << "  nVT=" << engineering(scale,"V");
        }
        else if (d.kind==Kind::Physics && d.physics && d.physics->model) {
            if (d.model.name.empty()) out << "  law=" << d.physics->model->id;
            const auto& law = *d.physics->model;
            if (d.physics->behavior)
                for (int j=2; j<law.num_external_ports(); ++j) {
                    int pin = d.physics->resolved_pins.at(j);
                    out << "  " << law.ports[j].name << "=" << (pin < 0 ? "0" : c.names[pin]);
                }
            for (size_t i=0; i<law.params.size(); ++i)
                if (int(i) != law.temp_k_param)
                    out << "  " << law.params[i].name << "=" << number(d.physics->params.at(i), 12);
            if (c.opt.given && capacitor_device(d))
                out << "  initial=" << engineering(d.ic, "V");
        }
        else if (d.control >= 0)
            out << "  control=" << c.names[d.control] << "  gain="
                << (d.kind == Kind::H ? engineering(d.value,"Ohm",12) : number(d.value,12));
        else out << "  gain=" << d.value;
        out << '\n';
    }
    if (!found && !typed) found = describe_node(c,name,out);
    if (!found) throw Error("E_NAME","No node, device or measurement named " + name + ". Use --inspect for the full circuit.");
    std::cout << out.str();
}
} // namespace mirch
