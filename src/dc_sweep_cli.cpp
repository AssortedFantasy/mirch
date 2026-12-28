#include "dc_sweep.hpp"
#include "cli.hpp"

#include <string_view>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace mirch {

void write_results(std::ostream& out, const Circuit& c, const Results& results, const vector<string>& methods) {
    for (size_t i=0; i<results.size(); ++i) {
        const auto& r = results[i];
        if (i) out << ',';
        out << json(c.queries[i].name) << ":{\"unit\":" << json(r.unit)
            << ",\"status\":" << json(r.status);
        if (!methods.empty()) out << ",\"method\":" << json(methods[i]);
        if (r.status == "ok") out << ",\"value\":" << r.value;
        out << '}';
    }
}

bool report_sweep(const Circuit& c, const DCSeries& series, const Stats& stats, double elapsed,
                  const string& id, const string& mode, const string& record, bool human) {
    const auto& points = series.points;
    bool complete = !series.failure;
    size_t warm = 0;
    for (const auto& point : points) {
        if (std::string_view(point.seed) == "previous") ++warm;
        for (const auto& r : point.results) if (r.status != "ok") complete = false;
    }
    if (series.failure)
        std::cerr << id << " " << series.failure->code << " " << series.failure->what() << '\n';
    std::ostringstream out;
    if (human) {
        const auto& d = c.devices.at(c.sweep.device);
        out << "DC sweep of " << d.name << (d.kind == Kind::V ? " (V)" : " (A)")
            << "  /  " << points.size() << " of " << c.sweep.count << " points"
            << "  /  " << stats.dc_shunts << " temporary shunt attempts"
            << "  /  " << warm << " warm starts\n" << d.name << "\tseed\tmethod";
        for (const auto& q : c.queries) out << '\t' << q.name << " (" << unit(q) << ')';
        out << std::setprecision(10);
        for (const auto& p : points) {
            out << '\n' << p.value << '\t' << p.seed << '\t' << p.method;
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
        if (series.failure)
            out << ",\"failed_point\":" << points.size()+1 << ",\"failed_value\":" << c.sweep.at(points.size());
        out << ",\"points\":[";
        bool first = true;
        for (const auto& p : points) {
            if (!first) out << ',';
            first = false;
            out << "{\"value\":" << p.value << ",\"seed\":" << json(p.seed)
                << ",\"method\":" << json(p.method) << ",\"newton\":" << p.newton;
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
