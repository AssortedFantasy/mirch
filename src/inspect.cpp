#include "junction_diode.hpp"
#include "vswitch.hpp"
#include "diode.hpp"
#include "cli.hpp"
#include "utf8.hpp"
#include "ac_band.hpp"
#include "deck_source.hpp"
#include "diagnose.hpp"
#include "mi.hpp"
#include "bipolar_base.hpp"
#include "magnetics.hpp"
#include "storage.hpp"
#include "stamp.hpp"
#include <map>
#include <set>
#ifdef MIRCH_BSIM4
#include "../models/bsim4/bsim4.h"
#include "geometry_bins.hpp"
#include <string_view>
#include <tuple>
#endif

#include <cmath>
#include <ostream>

namespace mirch {
string json(const string& s) {
    string out = "\"";
    constexpr char hex[] = "0123456789abcdef";
    for (size_t i=0; i<s.size();) {
        unsigned char c = s[i];
        if (c >= 128) {
            // Paths and diagnostics can include arbitrary host bytes.
            size_t n = utf8_width(std::string_view(s).substr(i));
            if (n) out.append(s,i,n);
            else out += "\\ufffd";
            i += n ? n : 1;
            continue;
        }
        ++i;
        if (c < 32) {
            out += "\\u00";
            out += hex[c >> 4];
            out += hex[c & 15];
        } else {
            if (c == '"' || c == '\\') out += '\\';
            out += c;
        }
    }
    out += '"';
    return out;
}

// Start a sweep object. Callers can add the points before closing it.
void write_dc_axis(const Circuit& c, std::ostream& out) {
    auto write_axis = [&](const DCAxis& axis) {
        const auto& drive = c.devices.at(axis.device);
        out << "{\"source\":" << json(drive.name)
            << ",\"unit\":\"" << (drive.kind == Kind::V ? "V" : "A")
            << "\",\"start\":" << axis.start << ",\"stop\":" << axis.stop
            << ",\"step\":" << axis.step << ",\"count\":" << axis.count;
    };
    out << ",\"sweep\":";
    write_axis(c.sweep.inner);
    if (c.sweep.outer.count) {
        out << ",\"outer\":";
        write_axis(c.sweep.outer);
        out << '}';
    }
}

void write_dc_stats(const Circuit& c, std::ostream& out, const Stats& stats) {
    if (stats.dc_stack_update) out << ",\"dc_stack_update_V\":" << stats.dc_stack_update;
    if (stats.dc_supply_steps) out << ",\"dc_supply_steps\":" << stats.dc_supply_steps;
    if (stats.dc_relaxations) out << ",\"dc_relaxations\":" << stats.dc_relaxations;
    if (!stats.neutral_stack.empty()) {
        out << ",\"stack_start\":{\"assumption\":\"zero_net_charge\",\"nodes\":[";
        for (size_t i=0; i<stats.neutral_stack.size(); ++i) {
            const auto& [node,v]=stats.neutral_stack[i];
            out << (i ? "," : "") << "{\"node\":" << json(node) << ",\"volts\":" << v << '}';
        }
        out << "]}";
    }
    if (stats.dc_shunts) out << ",\"dc_shunt_attempts\":" << stats.dc_shunts;
    if (!stats.dc_floating.empty()) {
        if (c.opt.analysis==Analysis::Tran)
            out << ",\"stack_gauge\":\"unobserved_algebraic_pair\"";
        out << ",\"dc_floating\":[";
        for (size_t i=0; i<stats.dc_floating.size(); ++i)
            out << (i ? "," : "") << json(c.names[stats.dc_floating[i]]);
        out << ']';
    }
}

void inspect_prebias(const Circuit& c, std::ostream& out, const Stats* stats) {
    if (!c.nodeset.empty()) {
        out << ",\"nodeset\":[";
        for (const auto& hint : c.nodeset) {
            if (&hint != &c.nodeset.front()) out << ',';
            out << "{\"node\":" << json(c.names.at(hint.node)) << ",\"volts\":" << hint.volts << '}';
        }
        out << ']';
    }
    if (!c.prebias) return;
    if (c.prebias.release_at_zero) out << ",\"ic\":{\"clamps\":[";
    else out << ",\"prebias\":{\"current_ramp\":" << c.prebias.current_ramp << ",\"clamps\":[";
    for (size_t i=0; i<c.prebias.clamps.size(); ++i) {
        const auto& clamp = c.prebias.clamps[i];
        if (i) out << ',';
        out << "{\"node\":" << json(c.names[clamp.node]) << ",\"volts\":" << clamp.volts;
        if (stats) out << ",\"amps_to_ground\":" << stats->clamp_currents.at(i);
        out << '}';
    }
    out << "]}";
}

namespace {
// Select in the bound circuit, so filtering preserves the exact fields,
// units, card selection and pin names of a full inspection.
struct Selection {
    bool all = true;
    std::optional<int> node;
    std::set<size_t> queries;
    std::set<string> derived, devices, cascades, occurrences, bindings;

    Selection() = default;
    Selection(const Circuit& c, const mi::Design* design, const string& item) {
        if (item.empty()) return;
        all = false;
        auto key = design ? item : input::lower(item);
        auto matches = [&](const string& name) {
            return design ? name == key : name.size() == key.size() && input::lower(name) == key;
        };
        for (size_t i=0; i<c.queries.size(); ++i)
            if (matches(c.queries[i].name)) {
                queries.insert(i);
                if (c.queries[i].when >= 0) queries.insert(c.queries[i].when);
            }
        for (const auto& q : c.derived) if (matches(q.name)) {
            derived.insert(q.name);
            if (auto e = std::get_if<Elapsed>(&q.operation)) {
                queries.insert(e->launch);
                queries.insert(e->arrival);
            } else queries.insert(std::get<Delivered>(q.operation).charge);
        }
        for (const auto& d : c.devices) if (matches(d.name)) devices.insert(d.name);
        for (const auto& a : c.cascades) if (matches(a.name)) cascades.insert(a.name);
        if (design) {
            if (design->occurrences.contains(item)) occurrences.insert(item);
            if (design->parameters.contains(item)) bindings.insert(item);
            if (auto it=design->nodes.find(item); it!=design->nodes.end()) node = it->second;
        } else if (queries.empty() && devices.empty() && cascades.empty()) {
            // Native names overlap. As in text mode Vdd finds the source
            // before the net vdd. Checked terminal aliases have exact names.
            if (item == "0") node = -1;
            for (int i=0; i<c.nodes; ++i) if (matches(c.names[i])) { node = i; break; }
        }
        if (node) {
            for (const auto& d : c.devices)
                if (diagnostic::touches(d,*node)) devices.insert(d.name);
            for (const auto& a : c.cascades)
                if (diagnostic::touches(a,*node)) cascades.insert(a.name);
        }
        if (!node && queries.empty() && devices.empty() && cascades.empty() &&
            occurrences.empty() && bindings.empty())
            throw Error("E_NAME","No item named " + item + ". Omit the item for the full circuit.");
        if (!design) return;

        for (const auto& name : devices) if (design->occurrences.contains(name)) occurrences.insert(name);
        for (const auto& name : occurrences) {
            auto prefix = name + ".";
            const auto& params = design->parameters;
            for (auto it=params.lower_bound(prefix); it!=params.end() && it->first.starts_with(prefix); ++it)
                if (it->first.find('.',prefix.size()) == string::npos) bindings.insert(it->first);
        }
        // Include the inputs needed to trace each effective value, even
        // when they come from a caller several components away.
        vector<string> todo(bindings.begin(),bindings.end());
        while (!todo.empty()) {
            const auto& b = design->parameters.at(todo.back());
            todo.pop_back();
            for (const auto& dep : b.dependencies)
                if (bindings.insert(dep).second) todo.push_back(dep);
        }
    }
};

void experiment(const Circuit& c, std::ostream& out, const mi::Design* design, const Selection& selected) {
    out << "{\"analysis\":" << json(analysis_name(c.opt.analysis))
        << ",\"given\":" << (c.opt.given ? "true" : "false") << ",\"stop\":" << c.opt.stop
        << ",\"temp\":" << c.opt.temp_c << ",\"freq\":" << c.opt.freq
        << ",\"rtol\":" << c.opt.rtol << ",\"atol\":" << c.opt.atol
        << ",\"maxsteps\":" << c.opt.maxsteps << ",\"maxstep\":";
    if (std::isfinite(c.opt.maxstep)) out << c.opt.maxstep;
    else out << "null";
    if (c.opt.method != TranMethod::Auto) out << ",\"method\":" << json(method_name(c.opt.method));
    if (c.opt.tstep) out << ",\"tstep\":" << c.opt.tstep << ",\"tstart\":" << c.opt.tstart;
    inspect_prebias(c,out);
    if (c.opt.analysis==Analysis::Tran && !c.opt.given && !c.prebias && c.nodeset.empty() &&
        std::any_of(c.devices.begin(),c.devices.end(),[](const Device& d) {
            return (d.kind==Kind::NMOS || d.kind==Kind::PMOS) && d.model.level==1;
        }))
        out << ",\"floating_stack_policy\":\"zero_net_charge\""
               ",\"storage_free_stack_policy\":\"unobserved_algebraic_pair\"";
    if (c.opt.band.count) {
        write_ac_axis(c.opt.band,out);
        out << '}';
    }
    if (c.opt.analysis == Analysis::DC) {
        write_dc_axis(c,out);
        out << '}';
    }
    if (c.opt.analysis == Analysis::HB)
        out << ",\"freq2\":" << c.opt.freq2 << ",\"harmonics\":" << c.opt.harmonics
            << ",\"harmonics2\":" << c.opt.harmonics2 << ",\"samples\":" << c.opt.samples;
    out << ",\"has_parallel\":" << (c.has_parallel ? "true" : "false")
        << ",\"nodes\":" << c.nodes << ",\"queries\":[";
    static constexpr const char* metrics[] = {"value","rise","fall","min","max","integral",
                                               "real","imag","mag","phase","settled",
                                               "avg","rms","pp","deriv","cross","find","db","unwrapped",
                                               "gain","resistance","conductance","fourier"};
    bool first_query = true;
    for (size_t i=0; i<c.queries.size(); ++i) {
        if (!selected.all && !selected.queries.contains(i)) continue;
        const auto& q = c.queries[i];
        if (!first_query) out << ',';
        first_query = false;
        out << "{\"name\":" << json(q.name) << ",\"probe\":" << json(q.probe)
            << ",\"metric\":" << json(metrics[int(q.metric)]) << ",\"unit\":" << json(unit(q));
        if (q.band != Metric::Value) {
            out << R"(,"reduction":)" << json(metrics[int(q.band)]);
            if (q.when >= 0) out << R"(,"when":)" << json(c.queries.at(q.when).name);
            if (q.band == Metric::Find) {
                if (q.when < 0) out << R"(,"at_hz":)" << q.at;
            } else {
                out << R"(,"from_hz":)" << q.from;
                if (q.to != infinity) out << R"(,"to_hz":)" << q.to;
                if (q.frequency_crossing()) {
                    out << R"(,"level":)" << q.level << R"(,"count":)";
                    if (q.count < 0) out << R"("last")";
                    else out << q.count;
                }
            }
        } else if (c.opt.analysis == Analysis::Tran) {
            if (q.when >= 0) out << ",\"when\":" << json(c.queries.at(q.when).name);
            else if (q.point()) out << ",\"at\":" << q.at;
            else out << ",\"from\":" << q.from << ",\"to\":" << q.to;
            // Event times are in seconds. Their limits have the unit of
            // the signal, including thermal nodes spelled like voltages.
            if (q.metric == Metric::Fourier)
                out << ",\"frequency\":" << q.fundamental << ",\"harmonics\":" << q.k;
            if (q.metric == Metric::Settled || q.crossing() || q.metric == Metric::Fourier)
                out << ",\"signal_unit\":" << json(q.signal_unit());
            if (q.metric == Metric::Settled) {
                if (q.lower != -infinity) out << ",\"lower\":" << q.lower;
                if (q.upper != infinity) out << ",\"upper\":" << q.upper;
            }
            if (q.crossing())
                out << ",\"count\":" << q.count << ",\"level\":" << q.level;
        } else if (c.opt.analysis == Analysis::HB) out << ",\"k\":" << q.k << ",\"l\":" << q.l;
        out << '}';
    }
    out << ']';
    if (design || !c.derived.empty()) {
        out << ",\"derived\":[";
        bool comma = false;
        for (const auto& q : c.derived) {
            if (!selected.all && !selected.derived.contains(q.name)) continue;
            if (comma) out << ',';
            out << "{\"name\":" << json(q.name) << ",\"probe\":" << json(q.probe)
                << ",\"unit\":" << json(q.unit()) << ",\"inputs\":[";
            if (const auto* e = std::get_if<Elapsed>(&q.operation)) {
                out << json(c.queries.at(e->launch).name) << ',' << json(c.queries.at(e->arrival).name) << ']';
            } else {
                const auto& charge = c.queries.at(std::get<Delivered>(q.operation).charge);
                out << json(charge.name) << ']';
                for (const auto& d : c.devices) if (d.branch == charge.index) {
                    out << ",\"source\":" << json(d.name);
                    break;
                }
            }
            out << '}';
            comma = true;
        }
        out << ']';
    }
    if (design) {
        if (!design->component_imports.empty()) {
            out << ",\"component_imports\":{";
            bool comma = false;
            for (const auto& [name,path] : design->component_imports) {
                if (comma) out << ',';
                out << json(name) << ":{\"path\":" << json(path) << '}';
                comma = true;
            }
            out << '}';
        }
        if (!design->model_imports.empty()) {
            out << ",\"model_imports\":{";
            bool comma = false;
            for (const auto& [name,item] : design->model_imports) {
                if (comma) out << ',';
                out << json(name) << ":{\"path\":" << json(item.path);
                if (!item.section.empty()) out << ",\"section\":" << json(item.section);
                out << '}';
                comma = true;
            }
            out << '}';
        }
    }
}

} // namespace

void inspect_experiment(const Circuit& c, std::ostream& out, const mi::Design* design) {
    experiment(c,out,design,{});
#ifdef MIRCH_BSIM4
    // Report the active cards after edits. Keep repeated instances compact.
    std::map<std::pair<std::string_view, std::string_view>, size_t> counts;
    for (const auto& d : c.devices)
        if (const auto& family = d.model.bsim_family)
            ++counts[{d.model.name, family->rule()}];
    if (!counts.empty()) {
        out << ",\"model_bins\":[";
        bool comma = false;
        for (const auto& [key, count] : counts) {
            if (comma) out << ',';
            out << "{\"model\":" << json(string(key.first)) << ",\"bin_rule\":" << json(string(key.second))
                << ",\"devices\":" << count << '}';
            comma = true;
        }
        out << ']';
    }
#endif
}

void record_model_bindings([[maybe_unused]] const Circuit& c, [[maybe_unused]] std::ostream& out) {
#ifdef MIRCH_BSIM4
    // Counts alone cannot distinguish two devices trading bins. Group
    // by declaration as well as name so each device needs just one string.
    using View = std::string_view;
    using Key = std::tuple<View,View,View>;
    std::map<Key,vector<const Device*>> groups;
    for (const auto& d : c.devices) {
        const auto& m = d.model;
        if (m.level != 54) continue;
        groups[{m.name, m.bsim_family ? m.bsim_family->rule() : "",
                m.bsim_origin ? View(*m.bsim_origin) : View{}}].push_back(&d);
    }
    if (groups.empty()) return;
    out << ",\"model_bindings\":[";
    bool comma = false;
    for (const auto& [key, devices] : groups) {
        auto [name, rule, origin] = key;
        if (comma) out << ',';
        out << "{\"model\":" << json(string(name)) << ",\"bin_rule\":"
            << (rule.empty() ? "null" : json(string(rule)));
        if (!origin.empty()) out << ",\"model_origin\":" << json(string(origin));
        const auto& first = *devices.front();
        out << ",\"version\":" << json(first.model.bsim_version);
        if (first.bsim) out << ",\"evaluator_version\":" << json(mirch_bsim4_version(first.bsim.get()));
        out << ",\"devices\":[";
        for (size_t i=0; i<devices.size(); ++i) out << (i ? "," : "") << json(devices[i]->name);
        out << "]}";
        comma = true;
    }
    out << ']';
#endif
}

void report_model_compatibility([[maybe_unused]] const Circuit& c, [[maybe_unused]] std::ostream& out,
                                [[maybe_unused]] bool human) {
#ifdef MIRCH_BSIM4
    std::map<string,string> revisions;
    for (const auto& d : c.devices) {
        const auto& v = d.model.bsim_version;
        if (v.size() != 5 || !v.starts_with("4.8.") || v == "4.8.3" || !d.bsim) continue;
        revisions.try_emplace(v, mirch_bsim4_version(d.bsim.get()));
    }
    if (revisions.empty()) return;
    if (!human) out << ",\"bsim4_compatibility\":{";
    bool comma = false;
    for (const auto& [card, evaluator] : revisions) {
        if (human) out << "BSIM4 " << card << " cards use the " << evaluator << " evaluator\n";
        else out << (comma ? "," : "") << json(card) << ':' << json(evaluator);
        comma = true;
    }
    if (!human) out << '}';
#endif
}

void inspect(const Circuit& c, std::ostream& out, const mi::Design* design,
             const string& record, const string& id, bool experiment_only, const string& item) {
    auto node = [&](int i) { return i < 0 ? string("0") : c.names[i]; };
#if defined(MIRCH_BSIM4) || defined(MIRCH_OSDI)
    using Params = vector<std::pair<string,double>>;
    struct Card { const char* version; int level; const Params* params; };
    // A literal dotted name can coincide with a subcircuit-qualified
    // name. Keep both declarations available for inspection.
    std::map<string, std::map<string, Card>> cards;
    auto parameters = [&](const Params* p) {
        out << ",\"parameters\":{";
        if (p) {
            bool comma = false;
            for (const auto& [name, value] : *p) {
                if (comma) out << ',';
                out << json(name) << ':' << value;
                comma = true;
            }
        }
        out << '}';
    };
#endif
    auto internal_nodes = [&](int start, int count) {
        out << ",\"internal_nodes\":[";
        for (int i = 0; i < count; ++i)
            out << (i ? "," : "") << json(node(start+i));
        out << ']';
    };
    static constexpr const char* types[] = {"r","c","l","v","i","d","nmos","pmos","g","e","t","npn","pnp","physics","k","f","h","s","osdi"};
    Selection selected(c,design,item);
    if (experiment_only) inspect_experiment(c,out,design);
    else experiment(c,out,design,selected);
    if (!item.empty()) out << ",\"item\":" << json(item);
    if (selected.node) out << ",\"node\":" << json(node(*selected.node));
    if (!id.empty()) out << ",\"case\":" << json(id) << ",\"solve\":\"not_run\",\"status\":\"ok\"";
    if (!record.empty()) out << ",\"record\":" << record;
    if (experiment_only) {
        // Identical library wrappers can resolve relative includes to
        // different files. Keep their association with each alias.
        if (design) {
            bool first = true;
            for (const auto& [name, item] : design->model_imports) if (!item.includes.empty()) {
                out << (first ? ",\"model_includes\":{" : ",") << json(name) << ":[";
                for (size_t i=0; i<item.includes.size(); ++i)
                    out << (i ? "," : "") << json(item.includes[i]);
                out << ']';
                first = false;
            }
            if (!first) out << '}';
        }
        // The external comparison driver needs signed DC source values to
        // convert integrated branch currents to delivered energy.
        out << ",\"dc_voltages\":{";
        bool comma = false;
        for (const auto& d : c.devices) if (d.kind == Kind::V && d.source.wave == Wave::DC) {
            if (comma) out << ',';
            out << json(d.name) << ':' << d.value;
            comma = true;
        }
        out << "}}\n";
        return;
    }
    out << ",\"devices\":[";
    bool first = true;
    for (const auto& d : c.devices) {
        if (!selected.all && !selected.devices.contains(d.name)) continue;
        if (!first) out << ',';
        first = false;
        bool mos = d.kind == Kind::NMOS || d.kind == Kind::PMOS;
        bool bipolar = d.kind == Kind::NPN || d.kind == Kind::PNP;
        bool control = d.kind == Kind::E || d.kind == Kind::G || d.kind == Kind::T ||
                       (d.kind == Kind::Switch && d.control < 0) || continuous_switch(d);
        auto type = d.kind == Kind::Switch && d.control >= 0 ? "w" :
                    continuous_switch(d) ? "s" : junction_diode(d) ? "d" : types[int(d.kind)];
        out << "{\"name\":" << json(d.name) << ",\"type\":" << json(type) << ",\"origin\":" << json(d.origin) << ",\"pins\":[";
        if (d.kind == Kind::K) {
            auto [a,b] = d.windings;
            out << "],\"windings\":[" << json(c.devices[a].name) << ',' << json(c.devices[b].name)
                << "],\"value\":" << d.value << ",\"mutual\":" << mutual_inductance(c,d) << '}';
            continue;
        }
#ifdef MIRCH_OSDI
        if (d.osdi_binding) {
            const auto& b = *d.osdi_binding;
            for (size_t j=0; j<b.pins.size(); ++j) out << (j ? "," : "") << json(node(b.pins[j]));
            out << "],\"model\":" << json(d.model.name) << ",\"module\":" << json(*d.model.osdi_module);
            out << ",\"terminals\":[";
            bool comma = false;
            for (const auto& name : osdi_terminals(d)) {
                out << (comma ? "," : "") << json(name);
                comma = true;
            }
            out << "],\"flow_unknowns\":[";
            for (size_t i=0; i<b.flows.size(); ++i) out << (i ? "," : "") << json(node(b.flows[i]));
            out << "]";
            internal_nodes(d.osdi_start,d.osdi_count);
            parameters(&b.parameters);
            cards[d.model.name].try_emplace("",Card{d.model.osdi_module->c_str(),-1,d.model.osdi_params.get()});
            out << '}';
            continue;
        }
#endif
        bool package = d.physics && d.physics->model == &thermal_case_model();
        bool jfet = d.physics && d.physics->model == &jfet_model();
        bool behavior = d.physics && d.physics->behavior;
        int pins = behavior ? d.physics->model->num_external_ports() :
            package ? 0 : jfet ? 3 : mos || control || bipolar || spreading_contact(d) ? 4 : 2;
        for (int i=0; i<pins; ++i)
            out << (i ? "," : "") << json(node(behavior ? d.physics->resolved_pins.at(i) : d.pin[i]));
        out << ']';
        const auto& noise = d.model.basic().noise;
        if (noise != NoiseCard{}) {
            out << R"(,"kf":)" << noise.kf << R"(,"af":)" << noise.af;
            if (d.kind == Kind::R && noise.kf)
                out << R"(,"noise_area":)" << static_cast<long double>(d.w)*d.l;
            if (mos) out << R"(,"nlev":)" << noise.nlev << R"(,"noise_cox":)" << noise.cox;
        }
        if (d.physics) {
            const auto& law = *d.physics->model;
            out << ",\"law\":" << json(law.id);
            if (!d.model.name.empty()) out << ",\"model\":" << json(d.model.name);
            if (capacitor_device(d) || flux_coil(d)) out << ",\"ic\":" << d.ic;
            if (d.physics_count) internal_nodes(d.physics_start,d.physics_count);
            if (int slot = thermal_sink_pin(d); slot >= 0 && d.pin[slot] >= 0)
                out << ",\"thermal_sink\":" << json(node(d.pin[slot]));
            if (layout_diode(d)) {
                auto g = diode_layout(d,c.opt.temp_c+273.15);
                out << ",\"level\":" << d.model.level << ",\"temp\":" << g.celsius
                    << ",\"effective_area\":" << g.area << ",\"effective_pj\":" << g.perimeter
                    << ",\"bottom_F\":" << g.bottom << ",\"sidewall_F\":" << g.edge
                    << ",\"overlap_F\":" << g.overlap << ",\"series_ohm\":" << g.series;
            }
            for (size_t i=0; i<law.params.size(); ++i) {
                if (int(i)==law.temp_k_param) continue;
                auto name = law.params[i].name;
                if (layout_diode(d)) {
                    if (name.starts_with("__")) continue;
                    if (name=="m") name = "mj";
                    else if (name=="mult") name = "m";
                }
                out << ',' << json(name) << ':' << d.physics->params.at(i);
            }
        } else if (d.kind == Kind::Switch) {
            const auto& s = *d.model.relay;
            out << ",\"model\":" << json(d.model.name) << ",\"ron\":" << s.ron
                << ",\"roff\":" << s.roff << ",\"lower\":" << s.lower << ",\"upper\":" << s.upper
                << ",\"initial\":" << json(d.ic ? "on" : "off");
            if (s.current) out << ",\"control\":" << json(c.names[d.control]);
        } else if (bipolar) {
            out << ",\"model\":" << json(d.model.name) << ",\"area\":" << d.value;
            for (const auto& [name, field] : bipolar_fields)
                out << ",\"" << name << "\":" << (*d.model.bipolar).*field;
            for (const auto& tc : d.model.bipolar->temperature)
                out << ",\"" << tc.prefix << "1\":" << tc.first
                    << ",\"" << tc.prefix << "2\":" << tc.second;
        } else if (mos || d.kind == Kind::D) {
            const auto& m = d.model;
            out << ",\"model\":" << json(m.name);
            if (!mos) {
                const auto& diode = m.diode();
                auto [is, scale] = diode_data(m, c.opt.temp_c);
                out << ",\"is\":" << diode.is << ",\"n\":" << diode.n << ",\"eg\":" << diode.eg
                    << ",\"xti\":" << diode.xti << ",\"tnom\":" << diode.tnom
                    << ",\"is_at_temp\":" << is << ",\"nvt\":" << scale;
            } else {
#ifdef MIRCH_OSDI
                if (m.psp()) {
                    cards[m.name].try_emplace("", Card{"103.8.2", m.level, m.osdi_params.get()});
                    internal_nodes(d.osdi_start, d.osdi_count);
                }
                if (m.cmg()) {
                    out << ",\"nfin\":" << d.nfin;
                    cards[m.name].try_emplace("", Card{m.level == 107 ? "107.0.0" : "111.2.1",
                                                    m.level, m.osdi_params.get()});
                    internal_nodes(d.osdi_start, d.osdi_count);
                } else
#endif
                    out << ",\"w\":" << d.w;
#ifdef MIRCH_BSIM4
                if (m.level == 54) {
                    out << ",\"version\":" << json(m.bsim_version);
                    if (m.bsim_family) out << ",\"bin_rule\":" << json(m.bsim_family->rule());
                    if (m.bsim_origin) out << ",\"model_origin\":" << json(*m.bsim_origin);
                    const auto* evaluator = mirch_bsim4_version(d.bsim.get());
                    out << ",\"evaluator_version\":" << json(evaluator);
                    cards[m.name].try_emplace(m.bsim_origin ? *m.bsim_origin : "",
                                              Card{evaluator, m.level, m.bsim_params.get()});
                    parameters(&d.bsim_params);
                    internal_nodes(d.bsim_start, d.bsim_count);
                }
#endif
                out << ",\"l\":" << d.l << ",\"level\":" << m.level;
                if (d.delvto != 0) out << ",\"delvto\":" << d.delvto;
                if (m.level == 1)
                    out << ",\"vto\":" << m.vto << ",\"kp\":" << m.kp << ",\"lambda\":" << m.lambda
                        << ",\"gamma\":" << m.gamma << ",\"phi\":" << m.phi << ",\"cgs\":" << m.cgs
                        << ",\"cgd\":" << m.cgd;
                if (std::isfinite(m.vth0)) out << ",\"vth0\":" << m.vth0;
                if (std::isfinite(m.u0)) out << ",\"u0\":" << m.u0;
            }
        } else if (d.kind == Kind::V || d.kind == Kind::I) {
            out << ",\"ac\":" << d.source.ac;
            if (d.source.wave == Wave::DC) out << ",\"value\":" << d.value;
            else {
                static constexpr const char* waves[] = {"dc", "pwl", "pulse", "tone", "mix", "sin"};
                out << ',' << json(waves[int(d.source.wave)]) << ":[";
                for (size_t i=0; i<d.source.args.size(); ++i)
                    out << (i ? "," : "") << d.source.args[i];
                out << ']';
            }
        } else if (d.kind == Kind::T) {
            out << ",\"z0\":" << d.value << ",\"td\":" << d.td;
        } else {
            out << ",\"value\":" << d.value;
            if ((d.kind == Kind::R || d.kind == Kind::C) && !d.model.name.empty()) {
                out << ",\"model\":" << json(d.model.name);
                if (d.kind == Kind::R) out << ",\"noiseless\":" << (d.model.noiseless ? "true" : "false");
            }
            if ((d.kind == Kind::R || d.kind == Kind::C) && d.model.basic_card) {
                const auto& p = d.model.basic().passive;
                out << ",\"nominal\":" << d.nominal_value() << ",\"tnom\":" << p.tnom
                    << ",\"temp\":" << p.celsius(c.opt.temp_c);
                if (!p.fixed_temp) out << ",\"dtemp\":" << p.dtemp;
                if (p.has_mult || p.has_scale)
                    out << ",\"m\":" << p.mult << ",\"scale\":" << p.scale;
                if (d.l>0 && d.w>0 && d.model.basic().geometry.active())
                    out << ",\"effective_l\":" << d.l << ",\"effective_w\":" << d.w;
                if (p.exponential) out << ",\"tce\":" << p.tce;
                if (p.polynomial) out << ",\"tc1\":" << p.tc1 << ",\"tc2\":" << p.tc2;
            }
            if (d.control >= 0) out << ",\"control\":" << json(c.names[d.control]);
            if (d.kind == Kind::L || d.kind == Kind::C) out << ",\"ic\":" << d.ic;
        }
        out << '}';
    }
    out << ']';
#if defined(MIRCH_BSIM4) || defined(MIRCH_OSDI)
    if (!cards.empty()) {
        out << ",\"compact_models\":{";
        first = true;
        for (const auto& [name, variants] : cards) {
            if (!first) out << ',';
            first = false;
            out << json(name) << ':';
            const bool ambiguous = variants.size() > 1;
            if (ambiguous) out << "{\"variants\":[";
            bool comma = false;
            for (const auto& [origin, card] : variants) {
                if (comma) out << ',';
                comma = true;
                out << '{';
                if (ambiguous) out << "\"model_origin\":" << json(origin) << ',';
                if (card.level == -1) out << "\"module\":" << json(card.version);
                else out << "\"level\":" << card.level << ",\"version\":" << json(card.version);
                parameters(card.params);
                out << '}';
            }
            if (ambiguous) out << "]}";
        }
        out << '}';
    }
#endif
    out << ",\"cascades\":[";
    first = true;
    for (const auto& a : c.cascades) {
        if (!selected.all && !selected.cascades.contains(a.name)) continue;
        if (!first) out << ',';
        first = false;
        out << "{\"name\":" << json(a.name) << ",\"origin\":" << json(a.origin)
            << ",\"left\":" << json(node(a.left)) << ",\"right\":" << json(node(a.right))
            << ",\"sections\":" << a.sections << ",\"r\":" << a.r << ",\"c\":" << a.c
            << ",\"taps\":[";
        bool comma = false;
        for (const auto& t : a.taps) {
            if (comma) out << ',';
            out << "{\"index\":" << t.index << ",\"node\":" << json(node(t.node)) << '}';
            comma = true;
        }
        out << "],\"edits\":[";
        comma = false;
        for (const auto& e : a.edits) {
            if (comma) out << ',';
            out << "{\"index\":" << e.index << ",\"r\":" << e.r << ",\"c\":" << e.c << '}';
            comma = true;
        }
        out << "]}";
    }
    out << ']';
    if (design) {
        out << ",\"bindings\":{";
        bool comma = false;
        for (const auto& [name,b] : design->parameters) {
            if (!selected.all && !selected.bindings.contains(name)) continue;
            if (comma) out << ',';
            out << json(name) << ":{\"unit\":" << json(mi::unit_name(b.value.dim))
                << ",\"value\":" << b.value.value << ",\"source\":" << json(b.source.location())
                << ",\"declaration\":" << json(b.declaration.location())
                << ",\"overridden\":" << (b.overridden ? "true" : "false") << ",\"dependencies\":[";
            for (size_t i=0; i<b.dependencies.size(); ++i)
                out << (i ? "," : "") << json(b.dependencies[i]);
            out << "]}";
            comma = true;
        }
        out << "},\"occurrences\":{";
        comma = false;
        for (const auto& [name,d] : design->occurrences) {
            if (!selected.all && !selected.occurrences.contains(name)) continue;
            if (comma) out << ',';
            out << json(name) << ":{\"type\":" << json(d.type) << ",\"source\":" << json(d.source.location());
            if (d.definition) out << ",\"definition\":" << json(d.definition->location());
            out << ",\"pins\":{";
            for (size_t i=0; i<d.terminals.size(); ++i) {
                const auto& t = d.terminals[i];
                out << (i ? "," : "") << json(t.name) << ':' << json(t.net);
            }
            out << "}}";
            comma = true;
        }
        out << '}';
    }
    out << "}\n";
}
} // namespace mirch
