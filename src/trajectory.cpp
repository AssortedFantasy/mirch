#include "simulate.hpp"
#include "profile.hpp"
#include "analysis.hpp"
#include "meter.hpp"
#include "error.hpp"
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstring>

namespace mirch {
namespace {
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
                heading(q.name + (q.current ? "[A]" : q.thermal ? "[K]" : "[V]"));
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

Results integrate(const Circuit& c, const Request& flags, Stats& stats, bool delayed, bool generic) {
    Meter meter(c,&stats,flags.trace_probes);
    Trace trace(c,flags,meter);
    auto sample = [&](double t, const Vec& x) {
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
    if (delayed) line(c,sample,stats,generic,jump,unresolved);
    else transient(c,sample,stats,jump,unresolved,flags.profile);
    trace.finish();
    return meter.finish();
}
} // namespace mirch
