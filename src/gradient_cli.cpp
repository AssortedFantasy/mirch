#include "gradient_cli.hpp"
#include "error.hpp"
#include "cli.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <unordered_set>

namespace mirch {

void complete_gradients(Circuit& c, Sensitivity& s) {
    const auto& plan = c.derived;
    // Device field names are physical identifiers in the checked dialect.
    // MOS length shares the classic .l spelling with inductance.
    if (s.checked && s.edit.name.empty()) {
        std::unordered_set<string> passives;
        for (const auto& d : c.devices)
            if (d.kind == Kind::R || d.kind == Kind::C || d.kind == Kind::L)
                passives.insert(d.name);
        for (auto& name : s.parameters) {
            const auto dot = name.rfind('.');
            if (dot == string::npos) continue;
            std::string_view suffix(name.data() + dot + 1, name.size() - dot - 1);
            if ((suffix == "r" || suffix == "c" || suffix == "l") &&
                passives.contains(name.substr(0, dot)))
                name.replace(dot, string::npos, ".value");
        }
    }
    // Delivered energy uses the voltage of the branch that supplied
    // the measured charge. A checked supply edit changes both factors.
    std::map<int,long double> voltage;
    if (!s.edit.name.empty()) for (const auto& d : c.devices) if (d.kind == Kind::V) {
        auto it = s.edit.fields.find(d.name+".value");
        if (it != s.edit.fields.end()) voltage.emplace(d.branch,it->second);
    }
    append_derived(plan,c,s.values);
    for (const auto& q : plan) {
        const size_t i = s.gradients.size();
        auto append = [&](vector<Vec>& rows) {
            auto& row = rows.emplace_back();
            if (s.values.at(i).status != "ok") return;
            for (size_t j=0; j<s.parameters.size(); ++j) {
                double v;
                if (const auto* e = std::get_if<Elapsed>(&q.operation)) {
                    v = rows.at(e->arrival).at(j) - rows.at(e->launch).at(j);
                } else {
                    const auto& d = std::get<Delivered>(q.operation);
                    v = -d.volts*rows.at(d.charge).at(j);
                    if (auto dv = voltage.find(c.queries.at(d.charge).index); dv != voltage.end())
                        v -= dv->second*s.values.at(d.charge).value;
                }
                if (!std::isfinite(v)) {
                    s.values[i].status = "out_of_range";
                    row.clear();
                    break;
                }
                row.push_back(v);
            }
        };
        append(s.gradients);
        if (!s.fixed_gradients.empty()) append(s.fixed_gradients);
        if (!s.compact_error.empty()) {
            if (const auto* e = std::get_if<Elapsed>(&q.operation))
                s.compact_error.push_back(s.compact_error.at(e->arrival)+s.compact_error.at(e->launch));
            else {
                const auto& d = std::get<Delivered>(q.operation);
                s.compact_error.push_back(std::abs(d.volts)*s.compact_error.at(d.charge));
            }
            s.check_projection(i,q.name);
        }
    }
}

bool report_gradients(const Circuit& c, const Sensitivity& s, const string& id,
                      bool human, bool widths_only, bool geometry,
                      const string& elaboration) {
    const bool ok = std::all_of(s.values.begin(),s.values.end(),
                                [](const Result& r){return r.status=="ok";});
    vector<size_t> fields;
    for (size_t i=0; i<s.nominal.size(); ++i)
        if (!widths_only || s.parameters[i].ends_with(".w")) fields.push_back(i);
    if (fields.empty()) throw Error("E_SENSITIVITY","No matching physical parameters.");
    const bool selected = !s.edit.name.empty();
    const bool relative = !selected || s.edit.nominal > 0;
    const bool freq_linked = std::any_of(s.links.begin(), s.links.end(),
                                         [](const auto& l){ return l.use == ExperimentUse::Frequency; });
    const bool ac_drive_linked = selected && std::any_of(
        s.edit.fields.begin(), s.edit.fields.end(),
        [](const auto& kv){ return kv.first.ends_with(".ac"); });
    vector<string> numerical;
    bool compact = false;
    for (const auto& d : c.devices) {
        if ((d.kind != Kind::NMOS && d.kind != Kind::PMOS) || d.model.level == 1 || d.physics) continue;
        compact = true;
        auto numerical_field = [&](const string& name) {
            if (geometry && (!selected || s.edit.fields.contains(name))) numerical.push_back(name);
        };
        if (d.model.level == 54) numerical_field(d.name+".w");
        numerical_field(d.name+".l");
    }
    if (human) {
        if (geometry)
            std::cout << "Compact W/L partials use nested finite differences at fixed terminal bias. Fin counts stay fixed.\n";
        else if (compact)
            std::cout << "Compact geometry held fixed. Use --compact-geometry to estimate W/L partials.\n";
        if (selected) {
            std::cout << std::setprecision(8) << (relative ? "First-order change for +1% in " : "SI derivative with respect to ")
                      << s.edit.name << " (" << s.edit.nominal << ' ' << s.edit.unit << ")  /  "
                      << s.forward.method << "\n";
            size_t shown = 0;
            for (const auto& [field,gain] : s.edit.fields) {
                if (shown++ == 8) {
                    std::cout << "  ... " << s.edit.fields.size()-8 << " more fields in --json\n";
                    break;
                }
                std::cout << "  d(" << field << ")/d(" << s.edit.name << ") = " << gain << "\n";
            }
            if (c.opt.analysis == Analysis::AC) {
                if (freq_linked && ac_drive_linked)
                    std::cout << "Unlinked fields and temperature stay fixed.\n";
                else if (freq_linked)
                    std::cout << "Unlinked fields, AC drive and temperature stay fixed.\n";
                else if (ac_drive_linked)
                    std::cout << "Unlinked fields, temperature and frequency stay fixed.\n";
                else
                    std::cout << "Unlinked fields, AC drive, temperature and frequency stay fixed.\n";
            } else {
                std::cout << "Unlinked fields, temperature, event selection and time grid stay fixed.\n";
            }
        } else {
            std::cout << "First-order change for +1% in one device field  /  " << s.forward.method
                      << (c.opt.analysis == Analysis::AC
                              ? "\nOther device fields, AC drive, temperature and frequency stay fixed.\n"
                              : "\nOther device fields, stimulus, temperature, event selection and time grid stay fixed.\n");
        }
        if (s.links.empty()) {
            if (c.opt.analysis == Analysis::AC)
                std::cout << (ac_drive_linked
                                  ? "Operating frequency and other AC excitations stay fixed.\n"
                                  : "Operating frequency and AC excitations stay fixed.\n");
            else
                std::cout << "Initial specifications, thresholds, sample times and windows stay fixed.\n";
        } else {
            std::cout << "Includes these linked definitions. Other experiment inputs stay fixed.\n";
            for (const auto& link : s.links)
                std::cout << "  " << link.field << " affects "
                          << (link.use == ExperimentUse::State ? "initial " : link.target+" ")
                          << link.role << '\n';
        }
        for (size_t i=0; i<c.queries.size(); ++i) {
            const auto& r = s.values.at(i);
            std::cout << c.queries[i].name << "  ";
            if (r.status != "ok") {
                std::cout << r.status << '\n';
                continue;
            }
            std::cout << std::setprecision(8) << r.value << ' ' << r.unit << '\n';
            auto change = [&](size_t j) {
                return s.gradients.at(i).at(j) * (relative ? s.nominal[j] * .01L : 1.L);
            };
            const size_t shown = std::min<size_t>(fields.size(),3);
            std::partial_sort(fields.begin(), fields.begin()+shown, fields.end(), [&](size_t a, size_t b) {
                auto a1 = std::abs(change(a)), b1 = std::abs(change(b));
                return a1==b1 ? a < b : a1>b1;
            });
            for (size_t k=0; k<shown; ++k) {
                size_t j = fields[k];
                std::cout << "  " << s.parameters[j] << "  " << std::showpos
                          << change(j) << std::noshowpos << ' ' << r.unit
                          << (relative ? "" : "/("+s.edit.unit+")") << '\n';
            }
        }
        std::cout << "Use --json for all partial derivatives in SI units.\n";
        return ok;
    }
    std::ostringstream out;
    out << std::setprecision(17) << "{\"case\":" << json(id) << ",\"solve\":\"ok\",\"status\":"
        << json(ok ? "ok" : "incomplete") << ",\"method\":" << json(s.forward.method)
        << ",\"steps\":" << s.forward.steps << ",\"rejected\":" << s.forward.rejected
        << ",\"records\":" << s.records << ",\"forward_newton\":" << s.forward.newton
        << ",\"reverse_solves\":" << s.reverse.solves
        << ",\"reverse_factors\":" << s.reverse.factors;
    if (!elaboration.empty()) out << ",\"elaboration\":" << json(elaboration);
    out << ",\"derivative_scope\":{\"parameter\":"
        << json(selected ? "checked_binding" : s.checked ? "checked_device_field" : "resolved_device_field");
    if (selected) {
        out << ",\"binding\":{\"name\":" << json(s.edit.name) << ",\"unit\":" << json(s.edit.unit)
            << ",\"field_derivatives\":{";
        bool comma = false;
        for (const auto& [field,gain] : s.edit.fields) {
            out << (comma ? "," : "") << json(field) << ':' << gain;
            comma = true;
        }
        out << "}}";
    }
    out << ",\"fixed\":["
        << (selected ? "\"unlinked_device_fields\"," :
            c.opt.analysis == Analysis::AC ? "\"other_device_fields\",\"ac_drive\","
                                           : "\"other_device_fields\",\"stimulus\",")
        << (c.opt.analysis == Analysis::AC
                ? "\"temperature\",\"unlinked_frequency\"]"
                : "\"temperature\","
                  "\"solver_controls\",\"event_selection\",\"accepted_time_grid\","
                  "\"unlinked_initial_values\",\"unlinked_crossing_thresholds\","
                  "\"unlinked_sample_times\",\"unlinked_window_limits\"]")
        << ",\"linked_inputs\":[";
    for (size_t i=0; i<s.links.size(); ++i) {
        const auto& link = s.links[i];
        out << (i ? "," : "") << "{\"field\":" << json(link.field)
            << ",\"target\":" << json(link.target) << ",\"input\":" << json(link.role) << '}';
    }
    out << "]},\"numerical_geometry\":[";
    for (size_t i=0; i<numerical.size(); ++i) out << (i ? "," : "") << json(numerical[i]);
    out << "],\"parameters\":{";
    for (size_t j : fields)
        out << (j==fields.front() ? "" : ",") << json(s.parameters[j]) << ':' << s.nominal[j];
    out << "},\"results\":{";
    for (size_t i=0; i<c.queries.size(); ++i) {
        const auto& r = s.values.at(i);
        out << (i ? "," : "") << json(c.queries[i].name)
            << ":{\"status\":" << json(r.status) << ",\"unit\":" << json(r.unit);
        if (r.status == "ok") {
            out << ",\"value\":" << r.value;
            auto emit = [&](const string& key, const Vec& row) {
                out << "," << json(key) << ":{";
                for (size_t j : fields)
                    out << (j==fields.front() ? "" : ",") << json(s.parameters[j]) << ':' << row.at(j);
                out << '}';
            };
            emit("derivatives",s.gradients.at(i));
            if (!s.fixed_gradients.empty()) emit("fixed_experiment_derivatives",s.fixed_gradients.at(i));
            if (c.opt.analysis == Analysis::AC && i < s.freq_gradients.size() &&
                std::isfinite(s.freq_gradients[i]))
                out << ",\"frequency_derivative\":" << s.freq_gradients[i];
        }
        out << '}';
    }
    std::cout << out.str() << "}}\n";
    return ok;
}
} // namespace mirch
