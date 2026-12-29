#include "analysis_record.hpp"
#include "error.hpp"
#include "stamp.hpp"
#include "bias.hpp"
#include "cli.hpp"
#include "analysis_cli.hpp"

#include <iomanip>
#include <iostream>
#include <sstream>

namespace mirch {
namespace {

constexpr auto help = R"(usage: mirch bias DECK [DEVICE] [NAME=VALUE ...] [--json]
       [--mi | --legacy] [--experiment NAME] [--osdi FILE] [--record | --record-inputs]

Solve the DC operating point with time-zero source values. Print node voltages
and signed currents into each terminal. DEVICE limits the report to one part.
Tied pins stay separate. Charges include private electrical nodes. MOS and BJT
slopes include internal series resistances. See docs/bias.md for conventions.
)";

void text_device(std::ostream& out, const Device& d, const BiasPoint& p) {
    out << '\n' << d.name << "  " << p.type;
    if (!d.model.name.empty()) out << "  " << d.model.name;
    if (!p.version.empty()) out << "  " << p.version;
    if (!p.law.empty()) out << "  " << p.law;
    if (!p.region.empty()) out << "  " << p.region;
    auto fields = [&](const auto& group, const char* label) {
        for (size_t j=0; j<group.size(); ++j) {
            const auto& [name,value,unit] = group[j];
            if (j%4==0) out << '\n' << label;
            out << "  " << name << '=' << engineering(value,unit);
        }
    };
    fields(p.fields,"");
    fields(p.opvars,"  opvars");
    out << '\n';
    for (const auto& pin : p.terminals) {
        out << "  " << std::left << std::setw(4) << pin.name << std::setw(14) << pin.node
            << std::right << ' ' << std::setw(16) << engineering(pin.v,pin.thermal ? "K" : "V")
            << "  " << std::setw(16) << engineering(pin.i,pin.thermal ? "W" : "A");
        if (d.kind != Kind::T) out << "  " << std::setw(16) << engineering(pin.q,pin.thermal ? "J" : "C");
        out << '\n';
    }
    for (const auto& pin : p.internal)
        out << "  internal " << pin.node << "  " << engineering(pin.v,pin.thermal ? "K" : "V")
            << "  " << engineering(pin.q,pin.thermal ? "J" : "C") << '\n';
}

void json_device(std::ostream& out, const Device& d, const BiasPoint& p) {
    out << json(d.name) << ":{\"type\":" << json(p.type);
    if (!d.model.name.empty()) out << ",\"model\":" << json(d.model.name);
    if (!p.version.empty()) out << ",\"version\":" << json(p.version);
    if (!p.region.empty()) out << ",\"region\":" << json(p.region);
    if (!p.law.empty()) out << ",\"law\":" << json(p.law);
    for (const auto& f : p.fields) out << ',' << json(f.name) << ':' << f.value;
    if (!p.opvars.empty()) {
        out << ",\"opvars\":{";
        bool first = true;
        for (const auto& f : p.opvars) {
            if (!first) out << ',';
            first = false;
            out << json(f.name) << ':' << f.value;
        }
        out << '}';
    }
    out << ",\"terminals\":{";
    bool comma = false;
    for (const auto& pin : p.terminals) {
        if (comma) out << ',';
        comma = true;
        out << json(pin.name) << ":{\"node\":" << json(pin.node)
            << (pin.thermal ? ",\"kelvin\":" : ",\"v\":") << pin.v
            << (pin.thermal ? ",\"watts\":" : ",\"i\":") << pin.i;
        if (d.kind != Kind::T) out << (pin.thermal ? ",\"joules\":" : ",\"q\":") << pin.q;
        out << '}';
    }
    out << "},\"internal\":{";
    comma = false;
    for (const auto& pin : p.internal) {
        if (comma) out << ',';
        comma = true;
        out << json(pin.node) << (pin.thermal ? ":{\"kelvin\":" : ":{\"v\":") << pin.v
            << (pin.thermal ? ",\"joules\":" : ",\"q\":") << pin.q << '}';
    }
    out << "}}";
}

void report(const Circuit& c, int selected, bool machine, const string& prefix = {}) {
    BiasSolution bias(c);
    // Buffer the report so a model or derivative failure can never leave
    // a partial JSON object or a plausible-looking truncated device list.
    std::ostringstream out;
    if (machine) {
        out << std::setprecision(17) << '{' << prefix << "\"solve\":\"ok\",\"analysis\":\"bias\",\"temp_c\":" << c.opt.temp_c
            << ",\"has_parallel\":" << (c.has_parallel ? "true" : "false")
            << ",\"ignored_initial_conditions\":" << (c.opt.given ? "true" : "false");
        if (bias.stack_update) out << ",\"stats\":{\"dc_stack_update_V\":" << bias.stack_update << '}';
        if (selected < 0) {
            out << ",\"nodes\":{\"0\":0";
            for (int j=0; j<c.nodes; ++j)
                if (!bias.thermal[j]) out << ',' << json(c.names[j]) << ':' << bias.x[j];
            out << '}';
        }
        out << ",\"devices\":{";
    } else {
        out << std::setprecision(7) << "DC bias at " << c.opt.temp_c << " °C"
            << "  /  currents into pins  /  sources at t=0\n";
        if (bias.stack_update)
            out << "Weak MOS stack bias, last Newton correction up to " << engineering(bias.stack_update,"V") << '\n';
        if (c.opt.given) out << "Solving DC independently of transient initial conditions.\n";
        if (c.has_parallel) out << "Currents and charges sum synchronized replicas.\n";
        if (selected < 0) {
            out << "\nNodes\n  0  0 V\n";
            for (int j=0; j<c.nodes; ++j)
                if (!bias.thermal[j]) out << "  " << c.names[j] << "  " << engineering(bias.x[j],"V") << '\n';
        }
    }
    bool comma = false;
    for (size_t k=0; k<c.devices.size(); ++k) {
        const auto& d = c.devices[k];
        if (selected>=0 ? int(k)!=selected : bipolar_contact(d)) continue;
        auto point = bias.read(k);
        if (machine) {
            if (comma) out << ',';
            comma = true;
            json_device(out,d,point);
        } else text_device(out,d,point);
    }
    if (machine) out << "}}\n";
    std::cout << out.view();
}

} // namespace

void stream_bias(BoundCase& data, const vector<string>& args, bool& solving, const string& prefix) {
    if (args.size()>2 || (args.size()==2 && (args[1].empty() || args[1].starts_with("--") ||
                                             args[1].find('=')!=string::npos)))
        throw Error("E_OPTION","Use --bias [DEVICE] after all overrides.");
    int selected = args.size()==1 ? -1 : data.device(args[1]);
    solving = true;
    report(data.circuit(),selected,true,prefix);
}

int bias_cli(int argc, char** argv, string& module) {
    AnalysisRecord record(module,"--bias");
    bool machine = false, solving = false, text = false;
    try {
        CliInput input;
        string item;
        for (int k=1; k<argc; ++k) {
            string arg = argv[k];
            if (arg=="--help" || arg=="-h") { std::cout << help; return 0; }
            if (arg=="--json") machine = true;
            else if (arg=="--text") text = true;
            else if (record.option(arg)) machine = true;
            else if (arg!="--ask" && input.option(argc,argv,k)) continue;
            else if (arg.starts_with("--"))
                throw Error("E_OPTION","Unknown or incomplete bias option " + arg + ". See mirch bias --help.");
            else if (!input.path.empty() && arg.find('=')==string::npos) {
                if (!item.empty() || arg.empty()) throw Error("E_OPTION","Select one device or omit it for all.");
                item = arg;
            } else input.argument(arg);
        }
        if (input.path.empty()) throw Error("E_OPTION",help);
        if (text && machine) throw Error("E_OPTION","Choose --text or JSON output. Records require JSON.");
        if (!item.empty()) record.analysis.push_back(item);
        record.prepare(input);
        BoundCase data(input);
        int selected = item.empty() ? -1 : data.device(item);
        data.prepare_models();
        record.bind(input,data);
        solving = true;
        report(data.circuit(),selected,machine,record.prefix);
        return std::cout.flush() ? 0 : 1;
    } catch (const Error& e) {
        std::cerr << e.code << ' ' << e.what() << '\n';
        if (machine) std::cout << '{' << record.prefix << "\"solve\":\"" << (solving ? "failed" : "not_run")
            << "\",\"error\":" << json_error(e) << "}\n";
        return solving ? 1 : 2;
    } catch (const std::exception& e) {
        std::cerr << "E_INTERNAL " << e.what() << '\n';
        return 1;
    }
}

} // namespace mirch
