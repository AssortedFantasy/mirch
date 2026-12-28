#include "vswitch.hpp"
#include "diode.hpp"
#include "cli.hpp"
#include "deck_source.hpp"
#include "diagnose.hpp"
#include "mi.hpp"
#include "bipolar.hpp"
#include "magnetics.hpp"
#include "storage.hpp"
#include <map>
#include <set>
#ifdef MIRCH_BSIM4
#include "../models/bsim4/bsim4.h"
#endif

#include <cmath>
#include <ostream>

namespace mirch {
string json(const string& s) {
    string out = "\"";
    constexpr char hex[] = "0123456789abcdef";
    for (unsigned char c : s) {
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
    const auto& grid = c.sweep;
    const auto& drive = c.devices.at(grid.device);
    out << ",\"sweep\":{\"source\":" << json(drive.name)
        << ",\"unit\":\"" << (drive.kind == Kind::V ? "V" : "A")
        << "\",\"start\":" << grid.start << ",\"stop\":" << grid.stop
        << ",\"step\":" << grid.step << ",\"count\":" << grid.count;
}

void write_dc_stats(const Circuit& c, std::ostream& out, const Stats& stats) {
    if (stats.dc_shunts) out << ",\"dc_shunt_attempts\":" << stats.dc_shunts;
    if (!stats.dc_floating.empty()) {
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
    out << ",\"prebias\":{\"current_ramp\":" << c.prebias.current_ramp << ",\"clamps\":[";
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
            if (matches(c.queries[i].name)) queries.insert(i);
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
    static constexpr const char* analyses[] = {"op","tran","ac","hb","dc"};
    out << "{\"analysis\":" << json(analyses[int(c.opt.analysis)])
        << ",\"given\":" << (c.opt.given ? "true" : "false") << ",\"stop\":" << c.opt.stop
        << ",\"temp\":" << c.opt.temp_c << ",\"freq\":" << c.opt.freq
        << ",\"rtol\":" << c.opt.rtol << ",\"atol\":" << c.opt.atol
        << ",\"maxsteps\":" << c.opt.maxsteps << ",\"maxstep\":";
    if (std::isfinite(c.opt.maxstep)) out << c.opt.maxstep;
    else out << "null";
    if (c.opt.bdf) out << ",\"method\":\"bdf\"";
    inspect_prebias(c,out);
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
                                               "real","imag","mag","phase","settled"};
    bool first_query = true;
    for (size_t i=0; i<c.queries.size(); ++i) {
        if (!selected.all && !selected.queries.contains(i)) continue;
        const auto& q = c.queries[i];
        if (!first_query) out << ',';
        first_query = false;
        out << "{\"name\":" << json(q.name) << ",\"probe\":" << json(q.probe)
            << ",\"metric\":" << json(metrics[int(q.metric)]) << ",\"unit\":" << json(unit(q));
        if (c.opt.analysis == Analysis::Tran) {
            if (q.metric == Metric::Value) out << ",\"at\":" << q.at;
            else out << ",\"from\":" << q.from << ",\"to\":" << q.to;
            // Event times are in seconds. Their limits have the unit of
            // the signal, including thermal nodes spelled like voltages.
            if (q.metric == Metric::Settled || q.metric == Metric::Rise || q.metric == Metric::Fall)
                out << ",\"signal_unit\":" << json(q.current ? "A" : q.thermal ? "K" : "V");
            if (q.metric == Metric::Settled) {
                if (q.lower != -infinity) out << ",\"lower\":" << q.lower;
                if (q.upper != infinity) out << ",\"upper\":" << q.upper;
            }
            if (q.metric == Metric::Rise || q.metric == Metric::Fall)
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
}

void inspect(const Circuit& c, std::ostream& out, const mi::Design* design,
             const string& record, const string& id, bool experiment_only, const string& item) {
    auto node = [&](int i) { return i < 0 ? string("0") : c.names[i]; };
#if defined(MIRCH_BSIM4) || defined(MIRCH_OSDI)
    using Params = vector<std::pair<string,double>>;
    struct Card { const char* version; int level; const Params* params; };
    std::map<string, Card> cards;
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
    static constexpr const char* types[] = {"r","c","l","v","i","d","nmos","pmos","g","e","t","npn","pnp","physics","k","f","h","s"};
    Selection selected(c,design,item);
    experiment(c,out,design,selected);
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
                    continuous_switch(d) ? "s" : types[int(d.kind)];
        out << "{\"name\":" << json(d.name) << ",\"type\":" << json(type) << ",\"origin\":" << json(d.origin) << ",\"pins\":[";
        if (d.kind == Kind::K) {
            auto [a,b] = d.windings;
            out << "],\"windings\":[" << json(c.devices[a].name) << ',' << json(c.devices[b].name)
                << "],\"value\":" << d.value << ",\"mutual\":" << mutual_inductance(c,d) << '}';
            continue;
        }
        bool package = d.physics && d.physics->model == &thermal_case_model();
        bool jfet = d.physics && d.physics->model == &jfet_model();
        bool behavior = d.physics && d.physics->behavior;
        int pins = behavior ? d.physics->model->num_external_ports() :
            package ? 0 : jfet ? 3 : mos || control || bipolar ? 4 : 2;
        for (int i=0; i<pins; ++i)
            out << (i ? "," : "") << json(node(behavior ? d.physics->resolved_pins.at(i) : d.pin[i]));
        out << ']';
        const auto& noise = d.model.basic().noise;
        if (noise != NoiseCard{}) {
            out << R"(,"kf":)" << noise.kf << R"(,"af":)" << noise.af;
            if (mos) out << R"(,"nlev":)" << noise.nlev << R"(,"noise_cox":)" << noise.cox;
        }
        if (d.physics) {
            const auto& law = *d.physics->model;
            out << ",\"law\":" << json(law.id);
            if (!d.model.name.empty()) out << ",\"model\":" << json(d.model.name);
            if (capacitor_device(d)) out << ",\"ic\":" << d.ic;
            if (d.physics_count) internal_nodes(d.physics_start,d.physics_count);
            if (int slot = thermal_sink_pin(d); slot >= 0 && d.pin[slot] >= 0)
                out << ",\"thermal_sink\":" << json(node(d.pin[slot]));
            for (size_t i=0; i<law.params.size(); ++i)
                if (int(i) != law.temp_k_param)
                    out << ',' << json(law.params[i].name) << ':' << d.physics->params.at(i);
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
                    cards.try_emplace(m.name, Card{"103.8.2", m.level, m.osdi_params.get()});
                    internal_nodes(d.osdi_start, d.osdi_count);
                }
                if (m.cmg()) {
                    out << ",\"nfin\":" << d.nfin;
                    cards.try_emplace(m.name, Card{m.level == 107 ? "107.0.0" : "111.2.1",
                                                    m.level, m.osdi_params.get()});
                    internal_nodes(d.osdi_start, d.osdi_count);
                } else
#endif
                    out << ",\"w\":" << d.w;
#ifdef MIRCH_BSIM4
                if (m.level == 54) {
                    out << ",\"version\":" << json(m.bsim_version);
                    cards.try_emplace(m.name, Card{mirch_bsim4_version(d.bsim.get()), m.level, m.bsim_params.get()});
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
            if (d.kind == Kind::R && !d.model.name.empty())
                out << ",\"model\":" << json(d.model.name)
                    << ",\"noiseless\":" << (d.model.noiseless ? "true" : "false");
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
        for (const auto& [name, card] : cards) {
            if (!first) out << ',';
            first = false;
            out << json(name) << ":{\"level\":" << card.level << ",\"version\":" << json(card.version);
            parameters(card.params);
            out << '}';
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
