#include "ac_band.hpp"
#include "frontend.hpp"
#include "stability_cli.hpp"

#include <iomanip>
#include <iostream>
#include <sstream>

namespace mirch {

AcBand requested_band(const BoundCase& data, const vector<string>& args, const Overrides& edits) {
    const auto& opt = data.circuit().opt;
    if (opt.analysis != Analysis::AC || opt.band.count)
        throw Error("E_OPTION", "--ac requires a scalar AC experiment. Choose one frequency grid.");
    if (args.size() != 5)
        throw Error("E_OPTION", "Expected --ac dec|oct|lin N START STOP");
    for (const auto& edit : edits) {
        const auto& name = edit.first;
        // The binder has resolved every edit. A checked physical field
        // called freq appears in parameters, a trajectory control does not.
        bool scalar = data.typed() ? name.ends_with(".freq") && !data.design()->parameters.contains(name)
                                   : data.key(name) == "ac.freq";
        if (scalar) throw Error("E_OVERRIDE","Choose --ac or the frequency override " + name);
    }
    string scale = args[1];
    for (char& ch : scale) if (ch >= 'A' && ch <= 'Z') ch += 'a'-'A';
    auto n = data.quantity(args[2],mi::scalar_dim,"AC spacing");
    auto lo = data.quantity(args[3],mi::frequency_dim,"AC start");
    auto hi = data.quantity(args[4],mi::frequency_dim,"AC stop");
    return AcBand::make(scale,n,lo,hi);
}

void write_ac_axis(const AcBand& b, std::ostream& out) {
    out << R"(,"sweep":{"source":"frequency","unit":"Hz","scale":)" << json(b.name())
        << R"(,"n":)" << b.n << R"(,"start":)" << b.start << R"(,"stop":)" << b.stop
        << R"(,"count":)" << b.count;
}

bool report_ac_sweep(const Circuit& c, const AcSeries& series, const Stats& s, double elapsed,
                     const string& id, const string& mode, const string& record, bool human) {
    const auto& points = series.points;
    bool complete = !series.failure;
    for (size_t i=0; i<c.queries.size(); ++i) {
        if (c.queries[i].band != Metric::Value) {
            if (!series.failure && series.observations[i].status != "ok") complete = false;
        } else {
            for (const auto& p : points)
                if (p.results[i].status != "ok") complete = false;
        }
    }
    if (series.failure)
        std::cerr << id << " " << series.failure->code << " AC point " << points.size()+1 << " at "
                  << std::setprecision(17) << series.failed_value << " Hz " << series.failure->what() << '\n';
    std::ostringstream out;
    if (human) {
        out << "AC " << c.opt.band.name() << " sweep  /  " << points.size() << " of "
            << c.opt.band.count << " points  /  equilibrium stability " << series.stability.status
            << std::setprecision(10);
        for (size_t i=0; i<series.observations.size(); ++i) {
            const auto& q = c.queries[i];
            if (q.band == Metric::Value) continue;
            const auto& r = series.observations[i];
            out << '\n' << q.name << "  ";
            if (r.status != "ok") {
                out << r.status;
                if (r.status == "outside_sampled_band" && !points.empty())
                    out << " (sampled " << points.front().value << " to " << points.back().value
                        << " Hz. Use a grid that includes the requested frequency.)";
            } else {
                out << r.value << ' ' << unit(q);
                if (r.hz && !q.frequency_crossing()) out << " at " << r.hz << " Hz";
                if (r.lo < r.hi) out << "  [" << r.lo << ", " << r.hi << "] Hz";
                if (r.count > 1) out << "  (" << r.count << " crossings)";
            }
        }
        bool table = false;
        for (const auto& q : c.queries) if (q.band == Metric::Value) {
            if (!table) out << "\nfrequency (Hz)\tmethod";
            table = true;
            out << '\t' << q.name << " (" << unit(q) << ')';
        }
        if (table) for (const auto& p : points) {
            out << '\n' << p.value << '\t' << p.method;
            for (size_t i=0; i<p.results.size(); ++i) {
                if (c.queries[i].band != Metric::Value) continue;
                const auto& r = p.results[i];
                out << '\t';
                if (r.status == "ok") out << r.value;
                else out << r.status;
            }
        }
        out << '\n';
    } else {
        out << std::setprecision(17) << R"({"case":)" << json(id)
            << R"(,"analysis":"ac","solve":")" << (series.failure ? "failed" : "ok")
            << R"(","status":")" << (series.failure ? "failed" : complete ? "ok" : "incomplete") << '"';
        if (series.failure) out << R"(,"error":)" << json_error(*series.failure);
        if (!record.empty()) out << R"(,"record":)" << record;
        write_stability(out,series.stability);
        if (!series.observations.empty()) {
            out << R"(,"results":{)";
            bool comma = false;
            for (size_t i=0; i<series.observations.size(); ++i) {
                const auto& q = c.queries[i];
                if (q.band == Metric::Value) continue;
                const auto& r = series.observations[i];
                out << (comma ? "," : "") << json(q.name) << R"(:{"unit":)" << json(unit(q))
                    << R"(,"status":)" << json(r.status);
                if (r.status == "ok") {
                    out << R"(,"value":)" << r.value;
                    if (r.hz) out << R"(,"at_hz":)" << r.hz;
                    if (r.lo < r.hi) out << R"(,"bracket_hz":[)" << r.lo << ',' << r.hi << ']';
                }
                if (q.frequency_crossing() && (r.status == "ok" || r.status == "no_crossing_in_window"))
                    out << R"(,"crossings":)" << r.count;
                out << '}';
                comma = true;
            }
            out << '}';
        }
        write_ac_axis(c.opt.band,out);
        if (series.failure)
            out << R"(,"failed_point":)" << points.size()+1 << R"(,"failed_value":)" << series.failed_value;
        out << R"(,"points":[)";
        for (size_t i=0; i<points.size(); ++i) {
            const auto& p = points[i];
            out << (i ? "," : "") << R"({"value":)" << p.value << R"(,"method":)" << json(p.method)
                << R"(,"newton":)" << p.newton << R"(,"results":{)";
            write_results(out,c,p.results);
            out << "}}";
        }
        out << R"(]},"stats":{"method":)" << json(s.method) << R"(,"elaboration":)" << json(mode)
            << R"(,"unknowns":)" << c.size() << R"(,"points":)" << points.size()
            << R"(,"linearizations":)" << series.linearizations
            << R"(,"newton":)" << s.newton << R"(,"solves":)" << s.solves << R"(,"factors":)" << s.factors
            << R"(,"factor_columns":)" << s.factor_columns << R"(,"worst_backward_error":)" << s.worst_backward_error
            << R"(,"seconds":)" << elapsed;
        write_dc_stats(c,out,s);
        if (!s.ac_references.empty()) {
            out << R"(,"ac_references":[)";
            for (size_t i=0; i<s.ac_references.size(); ++i)
                out << (i ? "," : "") << json(c.names[s.ac_references[i]]);
            out << ']';
        }
        out << "}}\n";
    }
    std::cout << out.view();
    return complete;
}
} // namespace mirch
