#include "simulate.hpp"
#include "profile.hpp"
#include "switches.hpp"
#include <optional>
#include "analysis.hpp"
#include "bdf.hpp"
#include "meter.hpp"
#include "mos_steps.hpp"
#include "node_groups.hpp"
#include "passive.hpp"
#include "error.hpp"
#include "storage.hpp"
#include "transient_feedback.hpp"
#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstring>

namespace mirch {
namespace {
// Between storage nodes, a nearly shorted link can carry a small,
// well-defined charging current even as the node potentials round to
// the same number. Keep that current as an independent MNA unknown.
// A one-volt common-mode ULP compared with the absolute KCL budget
// selects the representation only. Never merge nodes or change R.
std::unique_ptr<Circuit> contact_currents(const Circuit& c) {
    if (c.opt.given || c.prebias) return {};
    auto candidate = [&](const Device& d) {
        return d.kind == Kind::R && d.pin[0] >= 0 && d.pin[1] >= 0 &&
            d.pin[0] != d.pin[1] && d.branch < 0 &&
            std::numeric_limits<double>::epsilon() / d.value > 0.125e-3 * c.opt.atol;
    };
    if (std::none_of(c.devices.begin(), c.devices.end(), candidate)) return {};
    vector<bool> storage(c.nodes);
    for (const auto& d : c.devices) {
        if (d.physics) return {};
        switch (d.kind) {
        case Kind::V: case Kind::I: case Kind::R: case Kind::K: break;
        case Kind::C: case Kind::L:
            if (d.source.wave != Wave::DC) return {};
            if (d.kind == Kind::C && d.value && (d.pin[0] < 0) != (d.pin[1] < 0))
                storage[std::max(d.pin[0],d.pin[1])] = true;
            break;
        default: return {};
        }
    }
    // Only free storage potentials, never a difference prescribed by
    // two ideal waveforms or an instantaneous source constraint.
    for (const auto& d : c.devices) if (d.kind == Kind::V)
        for (int p : {d.pin[0],d.pin[1]}) if (p >= 0) storage[p] = false;
    // A loop needs an independent voltage balance around the loop.
    // Two links in parallel, for example, can share the correct total
    // current but divide it incorrectly when both drops are sub-ULP.
    // Include DC constraints and any unlifted contacts in this test.
    NodeGroups groups(c.nodes+1);
    auto join = [&](const Device& d) { return groups.join(d.pin[0]+1,d.pin[1]+1); };
    for (const auto& d : c.devices)
        if (d.kind == Kind::V || d.kind == Kind::L ||
            (candidate(d) && !(storage[d.pin[0]] && storage[d.pin[1]]))) join(d);
    std::unique_ptr<Circuit> lifted;
    for (size_t i=0; i<c.devices.size(); ++i) {
        const auto& d = c.devices[i];
        if (!candidate(d) || !storage[d.pin[0]] || !storage[d.pin[1]]) continue;
        if (!join(d)) return {};
        if (!lifted) lifted = std::make_unique<Circuit>(c);
        lifted->devices[i].branch = lifted->size();
        lifted->names.push_back("i(" + d.name + ")");
    }
    return lifted;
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
    if (c.opt.given)
        return choose(TranMethod::Sdirk2,"Explicit storage release can amplify tiny startup imbalances.");
    if (request.specialized())
        return choose(TranMethod::Sdirk2,"Retained the requested strategy's general fallback.");

    // The useful history is set by storage and excitation. Splitting
    // channels in parallel or adding an output buffer does not change it.
    bool nmos = false, pmos = false, compact = false, storage = false;
    bool voltage = false, current = false, winding = false;
    for (const auto& d : c.devices) {
        if (moving_storage(d))
            return choose(TranMethod::Sdirk2,"Time-dependent storage.");
        if (d.physics && (d.physics->guarded || d.physics->reads_time))
            return choose(TranMethod::Sdirk2,"Time-dependent or event-driven device equation.");
        switch (d.kind) {
        case Kind::I: current |= d.source.wave != Wave::DC; break;
        case Kind::V: voltage |= d.source.wave != Wave::DC; break;
        case Kind::L: winding = true; break;
        case Kind::C: storage |= d.value > 0; break;
        case Kind::NMOS: case Kind::PMOS:
            nmos |= d.kind == Kind::NMOS;
            pmos |= d.kind == Kind::PMOS;
            compact |= d.model.level == 54 || d.model.uses_osdi();
            storage |= d.model.cgs > 0 || d.model.cgd > 0;
            break;
        default: break;
        }
    }
    if ((voltage || current) && nmos && pmos && (compact || storage)) {
        // Tight voltage-driven corners can shrink a step below the
        // resolution of compact terminal charges. Pure current ramps
        // have a bounded second startup proposal in the BDF controller.
        if (compact && voltage && (c.opt.rtol < 1e-5 || c.opt.atol < 1e-8))
            return choose(TranMethod::Sdirk2,"Tight controls near a compact charge corner.");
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
        return choose(TranMethod::Bdf,"Driven CMOS network with capacitive storage.");
    }
    return choose(TranMethod::Sdirk2,"No driven MOS charge network identified.");
}

// Keep waveform recording downstream of accepted steps. A change to the
// saved window or channel list must never alter the integration grid.
class Trace {
    const Meter& meter;
    const Request& request;
    struct Close { void operator()(std::FILE* f) const { std::fclose(f); } };
    std::unique_ptr<std::FILE, Close> file;
    double marker = infinity;
    Vec right;

    void heading(const string& label) {
        std::fputc(',',file.get());
        if (label.find_first_of(",\"\r\n") == string::npos) {
            std::fputs(label.c_str(),file.get());
            return;
        }
        std::fputc('"',file.get());
        for (char ch : label) {
            if (ch == '"') std::fputc('"',file.get());
            std::fputc(ch,file.get());
        }
        std::fputc('"',file.get());
    }

    void row(double t, const Vec& x) {
        if (t < request.trace_from || t > request.trace_to) return;
        std::fprintf(file.get(),"%.17g",t);
        if (request.trace_probes.empty()) {
            for (double val : x) std::fprintf(file.get(),",%.17g",val);
        } else {
            for (int i : request.trace_probes)
                std::fprintf(file.get(),",%.17g",x[i]);
        }
        std::fputc('\n',file.get());
        if (std::ferror(file.get())) throw Error("E_IO", "Writing " + request.trace + " failed");
    }
public:
    Trace(const Circuit& c, const Request& flags, const Meter& m) : meter(m), request(flags) {
        if (request.trace.empty()) return;
        // Do not truncate the input, even through a symlink or hard link.
        file.reset(std::fopen(request.trace.c_str(),"wx"));
        if (!file) throw Error("E_IO", request.trace + " " + std::strerror(errno));
        std::fputs("time",file.get());
        if (request.trace_probes.empty()) {
            for (int k=0; k<c.size(); ++k)
                heading(k < c.nodes ? "v(" + c.names[k] + ")" : c.names[k]);
        } else {
            for (int i : request.trace_probes) {
                const auto& q = c.queries.at(i);
                heading(q.name + (q.power ? "[W]" : q.current ? "[A]" : q.thermal ? "[K]" : "[V]"));
            }
        }
        std::fputc('\n',file.get());
    }
    void jump(double t, const Vec& x) {
        if (!file) return;
        // The meter sees the physical corner. Mark the right limit in CSV
        // only if there is room before the next accepted sample.
        marker = std::nextafter(t,infinity);
        if (marker >= request.trace_from && marker <= request.trace_to)
            right = request.trace_probes.empty() ? x : meter.signals();
    }
    void sample(double t, const Vec& x) {
        if (!file) return;
        if (marker < t) row(marker,right);
        marker = infinity;
        row(t,request.trace_probes.empty() ? x : meter.signals());
    }
    void finish() {
        if (file && std::fclose(file.release()))
            throw Error("E_IO", "Closing " + request.trace + " failed");
    }
};
} // namespace

Results integrate(const Circuit& input, const Request& flags, Stats& stats, bool delayed, bool generic) {
    auto lifted = delayed ? nullptr : contact_currents(input);
    const Circuit& original = lifted ? *lifted : input;
    std::optional<Switches> switches;
    if (has_switches(original)) switches.emplace(original);
    const Circuit& c = switches ? switches->network : original;
    if (!switches && !generic && !delayed && flags.trace.empty() && flags.strategy == Strategy::Auto) {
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
        if (t==0 && !stats.dc_floating.empty() && !flags.trace.empty() && flags.trace_probes.empty())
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
    auto method = integrator(c, flags, delayed, switches.has_value(), stats);
    if (method == TranMethod::Bdf || method == TranMethod::Trap) {
        auto results = bdf(c,meter,sample,jump,stats,flags.profile,mos);
        if (stats.method != method_name(method))
            throw Error("E_OPTION", "Requested transient method unavailable.");
        trace.finish();
        return results;
    }
    if (delayed) line(c,sample,stats,generic,jump,unresolved);
    else if (switches) switched_transient(*switches,sample,stats,jump,unresolved,flags.profile,
                                          mos.empty() ? nullptr : &mos);
    else transient(c,sample,stats,jump,unresolved,flags.profile,mos.empty() ? nullptr : &mos);
    trace.finish();
    return meter.finish();
}
} // namespace mirch
