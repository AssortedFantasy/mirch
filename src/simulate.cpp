#include "probe.hpp"
#include "switches.hpp"
#include "simulate.hpp"
#include "extraction/samples.hpp"
#include "trace.hpp"
#include "analysis.hpp"
#include "ac_ports.hpp"
#include "stability.hpp"
#include "storage.hpp"
#include "dc.hpp"
#include "dc_sweep.hpp"
#include <algorithm>
#include "race.hpp"
#include "line_periodic.hpp"

namespace mirch {
bool has_line(const Circuit& c) {
    return std::any_of(c.devices.begin(), c.devices.end(), [](const Device& d){return d.kind==Kind::T;});
}

// Classification is per connected electrical region. Only propose methods
// whose constitutive laws could match. Each implementation also has to
// prove its topology, initial state and observation preconditions. A
// declined proposal leaves the assembled circuit and requested probes intact.
static bool trajectories(const Circuit& c, const Request& request, Results& out, Stats& stats) {
    if (c.queries.empty()) return false;
    bool mos = false;
    for (const auto& d : c.devices) {
        switch (d.kind) {
        case Kind::NMOS: case Kind::PMOS:
            if (d.model.level != 1 || d.model.cgs || d.model.cgd) return false;
            mos = true;
            break;
        case Kind::C: case Kind::V: case Kind::R: case Kind::I: case Kind::E:
            break;
        default:
            return false;
        }
    }
    if (!mos) return extracted(c,out,stats);

    // Pick the same time grid with and without a streaming session. Only
    // exactly matching input histories are eligible for stage reuse.
    if (!c.opt.given && feed_reuse(c,out,stats)) return true;
    if (request.reuse ? logic_reuse(c,out,stats,true) : logic_auto(c,out,stats)) return true;
    return c.opt.given && memory(c,out,stats);
}

static Results local(const Circuit& c, const Request& flags, Stats& stats) {
    if (c.opt.analysis == Analysis::TF)
        return has_line(c) ? transfer(dc_network(c),stats) : transfer(c,stats);
    if (has_switches(c)) {
        if (!flags.races.empty() || flags.strategy == Strategy::StageCharge)
            throw Error("E_SWITCH", "Discrete switches require an ordinary sampled trajectory.");
        if (c.opt.analysis == Analysis::Op) {
            Switches switches(has_line(c) ? dc_network(c) : c);
            DCNodes dc;
            Vec x = switches.start(stats,&dc);
            stats.method = "op";
            return measure_bias(switches.network,stats,x,dc);
        }
        if (c.opt.analysis != Analysis::Tran)
            throw Error("E_SWITCH", "Discrete switches need .op or .tran.");
        return integrate(c,flags,stats,has_line(c),flags.strategy == Strategy::Generic);
    }
    if (flags.strategy == Strategy::StageCharge) {
        if (c.opt.analysis != Analysis::Tran || c.prebias || has_line(c) ||
            flags.tracing() || !flags.races.empty())
            throw Error("E_OPTION","--stage-charge requires a transient without prebias, lines, traces or races.");
        return stage_charge(c,stats);
    }
    // A timestamp of the last valid entry needs evidence through the
    // window end. Do not hand it to a path that only ranks individual edges.
    bool needs_suffix = std::any_of(c.queries.begin(),c.queries.end(),[](const Query& q) {
        return q.metric == Metric::Settled;
    });
    if (needs_suffix && !flags.races.empty())
        throw Error("E_RACE", "Settling needs a measured trajectory. Run --race separately.");
    // Reduced trajectories address solved unknowns and can regroup devices.
    // The sampled meter needs the physical instance and both terminal values.
    bool generic = flags.strategy == Strategy::Generic || c.prebias || !c.nodeset.empty() || has_device_current(c);
    if (!flags.races.empty() && has_device_current(c))
        throw Error("E_RACE", "Device currents require a measured trajectory. Run --race separately.");
    if ((c.prebias || !c.nodeset.empty()) && !flags.races.empty())
        throw Error("E_RACE", "Prebias and .nodeset require the general transient solver.");
    // The compact trajectory solvers know the built-in device
    // layouts and static storage coefficients only.
    bool general = std::any_of(c.devices.begin(),c.devices.end(),[](const Device& d) {
        return d.physics || driven_storage(d);
    });
    if (general && !flags.races.empty())
        throw Error("E_RACE", "These device laws require the generic transient path.");
    if (!flags.races.empty()) {
        Results out;
        if (!logic(c, out, stats, flags.races))
            throw Error("E_RACE", "This circuit does not support local timing refinement.");
        return out;
    }
    if (c.opt.analysis == Analysis::DC)
        throw Error("E_ANALYSIS", "Use dc_sweep for a series of operating points.");
    if (c.opt.analysis == Analysis::HB) return periodic(c, stats);
    if (c.opt.analysis == Analysis::AC) {
        AcSweep sweep;
        auto result = sweep.solve(c,stats,generic);
        if (flags.stability)
            *flags.stability = equilibrium_stability(c,sweep.factor ? &sweep.derivatives : nullptr);
        return result;
    }
    const bool delayed = has_line(c);
    if (c.opt.analysis == Analysis::Op)
        return delayed ? measure_op(dc_network(c),stats) : measure_op(c,stats);

    if (delayed && !general && !generic && !flags.tracing() && !c.queries.empty()) {
        Results out;
        if (line_periodic(c,out,stats)) return out;
    }
    if (!flags.tracing() && !delayed && !general && has_device_current(c) &&
        (flags.strategy==Strategy::Auto || flags.strategy==Strategy::Extract)) {
        Results out;
        if (extracted(c,out,stats,flags.strategy==Strategy::Extract)) return out;
    }
    if (!flags.tracing() && !delayed && !generic && !general && flags.strategy != Strategy::Fold) {
        Results out;
        if (!needs_suffix) {
            if (flags.strategy == Strategy::Feed && !c.queries.empty()) {
                if (flags.reuse && feed_reuse(c, out, stats)) return out;
                if (feed(c, out, stats)) return out;
            }
            if (flags.strategy == Strategy::Logic &&
                (flags.reuse ? logic_reuse(c,out,stats) : logic(c,out,stats))) return out;
            if (flags.strategy == Strategy::Extract && extracted(c, out, stats, true)) return out;
            if (flags.strategy == Strategy::Memory && memory(c, out, stats)) return out;
            if (flags.strategy == Strategy::Auto && polynomial_kcl(c,out,stats))
                return out;
        }
        if (rc_pulse(c, out, stats) || exact_rc(c, out, stats)) return out;
        if (needs_suffix && (flags.strategy==Strategy::Auto || flags.strategy==Strategy::Extract) &&
            extracted(c,out,stats,true)) return out;
        if (!needs_suffix && (modal(c, out, stats) || analog(c, out, stats) ||
            (flags.strategy == Strategy::Auto && trajectories(c,flags,out,stats))))
            return out;
    }
    return integrate(c,flags,stats,delayed,generic);
}

Results simulate(const Circuit& c, const Request& request, RunStats& stats) {
    Results out;
    if (request.trace_sink && (!request.trace.empty() || c.opt.analysis != Analysis::Tran ||
                               request.specialized() || !request.races.empty()))
        throw Error("E_OPTION","A trace callback needs a direct transient run without another trace destination.");
    if (request.trace_points) {
        if (!request.tracing() || (request.strategy!=Strategy::Auto && request.strategy!=Strategy::Extract) ||
            c.opt.analysis!=Analysis::Tran || c.opt.method!=TranMethod::Auto || !request.races.empty())
            throw Error("E_OPTION","--trace-points needs a passive RC transient with automatic method selection or --extract.");
        extraction::Samples grid(c.queries.size(),request.trace_probes,request.trace_from,
                                 std::min(request.trace_to,c.opt.stop),request.trace_points);
        if (c.prebias || !c.nodeset.empty() || !c.cascades.empty() || !c.voltage_origin.empty() ||
            std::any_of(c.queries.begin(),c.queries.end(),[](const Query& q) {
                return q.power || q.thermal;
            }) ||
            std::any_of(c.devices.begin(),c.devices.end(),[](const Device& d) {
                return d.physics || driven_storage(d);
            }) || !extracted(c,out,stats,true,&grid))
            throw Error("E_TRACE","Cannot evaluate this circuit and its measurements on a continuous RC trajectory. "
                                  "Remove --trace-points and --extract to save accepted steps.");
        for (const auto& y:grid.columns) for (double v:y)
            if (!std::isfinite(v)) throw Error("E_TRACE","Incomplete or nonfinite extracted trace.");
        Vec row(c.queries.size());
        TraceFile trace(c,request);
        for (size_t j=0; j<grid.time.size(); ++j) {
            for (size_t k=0; k<grid.columns.size(); ++k)
                row[request.trace_probes[k]]=grid.columns[k][j];
            trace.row(grid.time[j],row);
        }
        trace.finish();
        if (!stats.dispatch.empty()) stats.dispatch+=' ';
        stats.dispatch+="Sampled "+std::to_string(grid.time.size())+" points per selected probe.";
        return out;
    }
    if (c.opt.method != TranMethod::Auto) {
        string selected = string("method=") + method_name(c.opt.method);
        if (c.opt.analysis != Analysis::Tran || request.specialized() || !request.races.empty())
            throw Error("E_OPTION", selected + " needs a direct transient run without specialized solvers or local races.");
        if (c.opt.projected() && has_line(c))
            throw Error("E_OPTION", selected + " does not support delayed lines.");
        auto direct = request;
        direct.strategy = Strategy::Generic;
        return local(c, direct, stats);
    }
    // A FIND can read another region at its trigger. Keep all probes
    // on one time grid and only dispatch to paths using the sampled meter.
    if (std::any_of(c.queries.begin(),c.queries.end(),[](const Query& q) {
            return q.metric == Metric::Fourier || q.metric == Metric::Avg || q.metric == Metric::Rms || q.metric == Metric::PeakToPeak ||
                   q.metric == Metric::Deriv || q.metric == Metric::Cross || q.metric == Metric::Find;
        })) {
        if (!request.races.empty())
            throw Error("E_RACE", "Window and event samples need a measured trajectory. Run --race separately.");
        Request sampled = request;
        // The line event solver emits every PWL corner on one time grid
        // through the same meter. Even an average of a branch current is
        // exact there. Respect explicit --generic and SDIRK2 requests.
        if (sampled.strategy != Strategy::StageCharge &&
            !(sampled.strategy == Strategy::Auto && has_line(c)))
            sampled.strategy = Strategy::Generic;
        return local(c,sampled,stats);
    }
    if (!c.prebias && c.nodeset.empty() && !has_device_current(c) && request.strategy == Strategy::Auto &&
        !request.tracing() && request.races.empty()
        && c.opt.analysis == Analysis::Tran && independent(c, [&](const Circuit& part, Stats& work) {
            return local(part, request, work);
        }, out, stats)) return out;
    return local(c, request, stats);
}
} // namespace mirch
