#include "dc_sweep.hpp"
#include "cli.hpp"
#include "dc_grid.hpp"
#include "frontend.hpp"

#include <cmath>
#include <string_view>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace mirch {

DCOverride::DCOverride(BoundCase& data, const Overrides& edits, const vector<string>& args) {
    if (args.empty() || args.front() != "--dc") return;
    auto& c = data.circuit();
    if (c.opt.analysis != Analysis::Op)
        throw Error("E_ANALYSIS","--dc requires an operating point (.op or op()).");
    if (args.size() != 5 && args.size() != 9)
        throw Error("E_OPTION","Expected --dc SOURCE START STOP STEP [SOURCE START STOP STEP].");
    data.require_primitive("--dc");
    auto axis = [&](size_t i) {
        DCAxis a;
        a.device = data.device(args[i]);
        const auto& d = c.devices.at(a.device);
        check_dc_source(d);
        const auto target = data.key(d.name) + (data.typed() ? ".value" : ".dc");
        for (const auto& edit : edits)
            if (data.key(edit.first) == target)
                throw Error("E_OVERRIDE","Cannot override a source swept by --dc.");
        auto dim = d.kind == Kind::V ? mi::voltage_dim : mi::current_dim;
        a.start = data.quantity(args[i+1],dim,"--dc start");
        a.stop = data.quantity(args[i+2],dim,"--dc stop");
        a.step = data.quantity(args[i+3],dim,"--dc step");
        finish_dc_axis(a);
        return a;
    };
    DCSweep grid;
    grid.inner = axis(1);
    if (args.size() == 9) {
        grid.outer = axis(5);
        if (grid.outer.device == grid.inner.device)
            throw Error("E_ANALYSIS","--dc requires two distinct sources for a nested sweep.");
        check_dc_size(grid);
    }
    // Mutate the session only after validating the entire request. The
    // actual drive values are replaced on the solver's private copy.
    active = &c;
    c.opt.analysis = Analysis::DC;
    c.sweep = grid;
}

DCOverride::~DCOverride() {
    if (active) {
        active->sweep = {};
        active->opt.analysis = Analysis::Op;
    }
}

void write_results(std::ostream& out, const Circuit& c, const Results& results, const vector<string>& methods) {
    bool comma = false;
    for (size_t i=0; i<results.size(); ++i) {
        if (c.queries[i].band != Metric::Value) continue; // reported once for the entire AC band
        const auto& r = results[i];
        if (comma) out << ',';
        comma = true;
        out << json(c.queries[i].name) << ":{\"unit\":" << json(r.unit)
            << ",\"status\":" << json(r.status);
        if (!methods.empty()) out << ",\"method\":" << json(methods[i]);
        if (r.status == "ok") out << ",\"value\":" << r.value;
        if (r.spectrum) {
            const auto& q = c.queries[i];
            const auto& harmonics = r.spectrum->harmonics;
            const auto& first = harmonics.front();
            out << ",\"signal_unit\":" << json(q.current ? "A" : q.thermal ? "K" : "V")
                << ",\"dc\":" << r.spectrum->dc << ",\"phase_floor\":" << r.spectrum->phase_floor
                << ",\"harmonics\":[";
            for (size_t n=0; n<harmonics.size(); ++n) {
                if (n) out << ',';
                const auto& h = harmonics[n];
                out << "{\"order\":" << n+1 << ",\"frequency\":" << (n+1)*q.fundamental
                    << ",\"magnitude\":" << h.peak << ",\"phase_deg\":";
                if (std::isfinite(h.phase_deg)) out << h.phase_deg;
                else out << "null";
                out << ",\"normalized_magnitude\":";
                if (r.status == "ok") out << h.peak/first.peak;
                else out << "null";
                out << ",\"normalized_phase_deg\":";
                if (r.status == "ok" && std::isfinite(h.phase_deg)) out << h.phase_deg-first.phase_deg;
                else out << "null";
                out << '}';
            }
            out << ']';
        }
        out << '}';
    }
}

bool report_sweep(const Circuit& c, const DCSeries& series, const Stats& stats, double elapsed,
                  const string& id, const string& mode, const string& record, bool human) {
    const auto& points = series.points;
    const auto& grid = c.sweep;
    const auto* outer = grid.outer.count ? &c.devices.at(grid.outer.device) : nullptr;
    bool complete = !series.failure;
    size_t warm = 0;
    for (const auto& point : points) {
        std::string_view seed(point.seed);
        if (seed == "previous" || seed == "previous_row") ++warm;
        for (const auto& r : point.results) if (r.status != "ok") complete = false;
    }
    if (series.failure)
        std::cerr << id << " " << series.failure->code << " " << series.failure->what() << '\n';
    std::ostringstream out;
    if (human) {
        const auto& d = c.devices.at(grid.inner.device);
        out << "DC sweep of " << d.name << (d.kind == Kind::V ? " (V)" : " (A)");
        if (outer) out << " at each " << outer->name << (outer->kind == Kind::V ? " (V)" : " (A)");
        out << "  /  " << points.size() << " of " << grid.size() << " points"
            << "  /  " << stats.dc_shunts << " temporary shunt attempts"
            << "  /  " << warm << " warm starts\n";
        if (stats.dc_stack_update)
            out << "Weak MOS stack bias, last Newton correction up to " << engineering(stats.dc_stack_update,"V") << '\n';
        out << d.name;
        if (outer) out << '\t' << outer->name;
        out << "\tseed\tmethod";
        for (const auto& q : c.queries) out << '\t' << q.name << " (" << unit(q) << ')';
        out << std::setprecision(10);
        for (const auto& p : points) {
            out << '\n' << p.value;
            if (outer) out << '\t' << p.outer_value;
            out << '\t' << p.seed << '\t' << p.method;
            for (const auto& r : p.results) {
                out << '\t';
                if (r.status == "ok") out << r.value;
                else out << r.status;
            }
        }
        out << '\n';
    } else {
        out << std::setprecision(17) << "{\"case\":" << json(id)
            << ",\"solve\":\"" << (series.failure ? "failed" : "ok")
            << "\",\"status\":\"" << (series.failure ? "failed" : complete ? "ok" : "incomplete") << '"';
        if (series.failure) out << ",\"error\":" << json_error(*series.failure);
        if (!record.empty()) out << ",\"record\":" << record;
        write_dc_axis(c,out);
        if (series.failure) {
            out << ",\"failed_point\":" << points.size()+1
                << ",\"failed_value\":" << grid.inner.at(points.size() % grid.inner.count);
            if (outer) out << ",\"failed_outer_value\":" << grid.outer.at(points.size() / grid.inner.count);
        }
        out << ",\"points\":[";
        bool first = true;
        for (const auto& p : points) {
            if (!first) out << ',';
            first = false;
            out << "{\"value\":" << p.value;
            if (outer) out << ",\"outer_value\":" << p.outer_value;
            out << ",\"seed\":" << json(p.seed)
                << ",\"method\":" << json(p.method) << ",\"newton\":" << p.newton;
            if (p.substeps) out << ",\"dc_substep_attempts\":" << p.substeps;
            if (p.shunts) out << ",\"dc_shunt_attempts\":" << p.shunts;
            if (!p.floating.empty()) {
                out << ",\"dc_floating\":[";
                for (size_t k=0; k<p.floating.size(); ++k)
                    out << (k ? "," : "") << json(c.names[p.floating[k]]);
                out << ']';
            }
            out << ",\"results\":{";
            write_results(out,c,p.results);
            out << "}}";
        }
        out << "]},\"stats\":{\"method\":" << json(stats.method) << ",\"elaboration\":" << json(mode)
            << ",\"unknowns\":" << c.size() << ",\"points\":" << points.size() << ",\"warm_starts\":" << warm
            << ",\"newton\":" << stats.newton << ",\"solves\":" << stats.solves << ",\"factors\":" << stats.factors
            << ",\"factor_columns\":" << stats.factor_columns
            << ",\"worst_backward_error\":" << stats.worst_backward_error << ",\"seconds\":" << elapsed;
        write_dc_stats(c,out,stats);
        inspect_prebias(c,out,&stats);
        out << "}}\n";
    }
    std::cout << out.view();
    return complete;
}
} // namespace mirch
