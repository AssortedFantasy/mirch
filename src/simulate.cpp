#include "simulate.hpp"
#include "storage.hpp"
#include "dc.hpp"
#include <cmath>
#include "race.hpp"
#include "line_periodic.hpp"

#include <cctype>
#include <cerrno>
#include <cstdio>
#include <cstring>

namespace mirch {
Results stage_charge(const Circuit&, Stats&);
bool polynomial_kcl(const Circuit&, Results&, Stats&);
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
    if (flags.strategy == Strategy::StageCharge) {
        if (c.opt.analysis != Analysis::Tran || c.prebias || has_line(c) ||
            !flags.trace.empty() || !flags.races.empty())
            throw Error("E_OPTION","--stage-charge requires a transient without prebias, lines, traces or races.");
        return stage_charge(c,stats);
    }
    bool generic = flags.strategy == Strategy::Generic || c.prebias;
    if (c.prebias && !flags.races.empty())
        throw Error("E_RACE", "Prebias requires the general transient solver.");
    // The compact trajectory and line solvers know the built-in device
    // layouts and static storage coefficients only.
    bool general = std::any_of(c.devices.begin(),c.devices.end(),[](const Device& d) {
        return d.physics || driven_storage(d);
    });
    if (general && !flags.races.empty())
        throw Error("E_RACE", "These device laws require the generic transient path.");
    if (!flags.races.empty()) {
        vector<std::pair<int,int>> pairs;
        auto index = [&](string name) {
            for (auto& ch : name) ch = std::tolower(static_cast<unsigned char>(ch));
            for (size_t i = 0; i < c.queries.size(); ++i) {
                string candidate = c.queries[i].name;
                for (auto& ch : candidate) ch = std::tolower(static_cast<unsigned char>(ch));
                if (candidate == name) return int(i);
            }
            throw Error("E_MEASURE", "Unknown --race measurement " + name);
        };
        for (const auto& pair : flags.races) {
            auto comma = pair.find(',');
            if (comma == string::npos) throw Error("E_MEASURE", "Expected --race first,second");
            int a = index(pair.substr(0,comma)), b = index(pair.substr(comma+1));
            if (a == b) throw Error("E_MEASURE", "Expected two distinct measurements in a race.");
            pairs.emplace_back(a,b);
        }
        Results out;
        if (!logic(c, out, stats, pairs))
            throw Error("E_RACE", "This circuit does not support local timing refinement.");
        return out;
    }
    if (c.opt.analysis == Analysis::HB) return periodic(c, stats);
    if (c.opt.analysis == Analysis::AC) return ac(c, stats, generic);
    const bool delayed = has_line(c);
    if (c.opt.analysis == Analysis::Op) {
        stats.method = "op";
        if (!delayed) return measure_op(c,stats);
        Meter meter(c);
        meter.sample(0, line_op(c, stats));
        return meter.finish();
    }

    // Bias and AC use ordinary branch equations for a T card. Only
    // transient propagation needs a history of delayed device responses.
    if (general && delayed)
        throw Error("E_ANALYSIS", "Compiled device laws and moving storage do not support line transients.");
    if (delayed && !generic && flags.trace.empty() && !c.queries.empty()) {
        Results out;
        if (line_periodic(c,out,stats)) return out;
    }
    auto close_trace = [](std::FILE* file) { std::fclose(file); };
    std::unique_ptr<std::FILE, decltype(close_trace)> trace;
    if (!flags.trace.empty()) {
        // An accidental --trace pointing at the deck or an include must
        // never truncate it, including through a symlink or hard link.
        trace.reset(std::fopen(flags.trace.c_str(), "wx"));
        if (!trace) throw Error("E_IO", flags.trace + " " + std::strerror(errno));
        std::fputs("time", trace.get());
        for (int k=0; k<c.size(); ++k)
            std::fprintf(trace.get(), k < c.nodes ? ",v(%s)" : ",%s", c.names[k].c_str());
        std::fputc('\n', trace.get());
    } else if (!delayed && !generic && !general && flags.strategy != Strategy::Fold) {
        Results out;
        if (flags.strategy == Strategy::Feed && !c.queries.empty()) {
            if (flags.reuse && feed_reuse(c, out, stats)) return out;
            if (feed(c, out, stats)) return out;
        }
        if (flags.strategy == Strategy::Logic &&
            (flags.reuse ? logic_reuse(c,out,stats) : logic(c,out,stats))) return out;
        if (flags.strategy == Strategy::Extract && extracted(c, out, stats)) return out;
        if (flags.strategy == Strategy::Memory && memory(c, out, stats)) return out;
        if ((flags.strategy == Strategy::Auto && polynomial_kcl(c,out,stats)) ||
            rc_pulse(c, out, stats) || exact_rc(c, out, stats) ||
            modal(c, out, stats) || analog(c, out, stats) ||
            (flags.strategy == Strategy::Auto && trajectories(c,flags,out,stats)))
            return out;
    }
    Meter meter(c);
    auto write = [&](double t, const Vec& x) {
        if (trace) {
            std::fprintf(trace.get(), "%.17g", t);
            for (double val : x) std::fprintf(trace.get(), ",%.17g", val);
            std::fputc('\n', trace.get());
            if (std::ferror(trace.get())) throw Error("E_IO", "Writing " + flags.trace + " failed");
        }
    };
    // CSV rows stay strictly ordered. The meter gets the actual corner
    // time, while a trace marker uses the next representable instant.
    double marker = infinity;
    Vec right;
    auto jump = [&](double t, const Vec& x) {
        meter.jump(t,x);
        if (trace) {
            marker = std::nextafter(t,infinity);
            right = x;
        }
    };
    auto sample = [&](double t, const Vec& x) {
        meter.sample(t,x);
        if (marker < t) write(marker,right);
        marker = infinity;
        write(t,x);
    };
    if (delayed) line(c, sample, stats, generic);
    else transient(c, sample, stats, jump, [&](double end, const Vec& exempted) {
        meter.unresolved(end,exempted);
    });
    if (trace && std::fclose(trace.release()))
        throw Error("E_IO", "Closing " + flags.trace + " failed");
    return meter.finish();
}

Results simulate(const Circuit& c, const Request& request, RunStats& stats) {
    Results out;
    if (!c.prebias && request.strategy == Strategy::Auto && request.trace.empty() && request.races.empty()
        && c.opt.analysis == Analysis::Tran && independent(c, [&](const Circuit& part, Stats& work) {
            return local(part, request, work);
        }, out, stats)) return out;
    return local(c, request, stats);
}
} // namespace mirch
