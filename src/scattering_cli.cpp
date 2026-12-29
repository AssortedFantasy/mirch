#include "analysis_record.hpp"
#include "stamp.hpp"
#include "scattering.hpp"
#include "deck_source.hpp"
#include "prepared.hpp"
#include "ac_grid.hpp"
#include "cli.hpp"
#include "analysis_cli.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace mirch {
namespace {
constexpr auto help = R"(usage: mirch ports [AC_DECK] --port POS,NEG,Z [--port POS,NEG,Z ...]
       [--network FILE POS,NEG[,POS,NEG...] [--network-delays T1,T2,...]
        [--passivity-tol EPS | --network-active] ...]
       [--freq F ... | --band LO HI COUNT | --linear LO HI COUNT]
       [--touchstone] [--generic] [NAME=VALUE ...] [--mi | --legacy] [--experiment NAME]

Measure the full scattering matrix. Define each port in order, using two
nodes and a positive real reference resistance. Use no independent AC drive.
The reference loads do not change the DC operating point. With --freq,
the given frequencies replace the deck's AC frequency in the requested order.
--band spaces points logarithmically and --linear uses equal Hz steps.

  mirch ports line.cir --port in,0,50 --port out,0,75 --freq 1Meg --freq 2Meg
  mirch ports pair.mi --port hi,lo,100Ohm --freq 1MHz
  mirch ports --network cable.s2p tx,0,rx,0 --port tx,0,50 --port rx,0,50
  mirch ports load.cir --network cable.s2p @tx,0,rx,0 --port @tx,0,50

--network connects Touchstone S data in file port order, after bias.
For a transient model with a DC assumption, see mirch channel --help.
Use deck nodes or @name for a new AC junction. With no deck, --network
defines the nodes and the first file supplies the default frequency grid.
By default every sample must have coherent wave gain below 1 + 1e-12.
--passivity-tol EPS allows gain below 1 + EPS for measurement ripple.
Use a dimensionless decimal EPS >= 1e-12. --network-active allows gain
without a bound. Both apply only to the preceding file and preserve its S.
Neither establishes stability.

Mirch interpolates complex S linearly in Hz inside the sampled band.
With --network-delays, remove known one-way
port delays before interpolation and restore them at the target frequency.
This applies to the preceding --network. Use dense data to resolve delay.

JSON points contain s[receiver][drive] as [real, imaginary].
Use --record or --record-inputs with JSON output from an AC deck alone.
--generic skips the passive RC mesh reduction and direct file readback.
--touchstone writes a Touchstone 2.0 file to stdout. Use increasing frequencies.
)";

struct NetworkSpec {
    string path, pins;
    std::optional<string> delays;
    std::optional<double> tolerance = Touchstone::gain_tolerance;
    bool policy_set = false;
};

// A normal deck binding, optionally augmented by AC-only terminals, or
// a connection of Touchstone networks alone. Never extend the DC system.
struct PortCase {
    BoundCase* deck;
    Circuit& circuit;
    std::unordered_map<string,int> junctions;
    vector<WaveNetwork> networks;
    vector<string> mappings;

    PortCase(BoundCase* deck, Circuit& circuit) : deck(deck), circuit(circuit) {}

    double quantity(const string& literal, mi::Dimension dim, std::string_view name) const {
        return deck ? deck->quantity(literal,dim,name) : parse_literal(literal,false);
    }

    int node(const string& name, bool create = false) {
        if (deck && !name.starts_with('@')) return deck->node(name);
        if (name == "0") return -1;
        auto key = deck ? deck->key(name) : input::lower(name);
        auto it = junctions.find(key);
        if (it != junctions.end()) return it->second;
        if (!create) {
            if (deck) return deck->node(name);
            throw Error("E_NODE","Unknown network node " + name);
        }
        if (key.empty() || key == "@" || key.find_first_of(" \t\r\n") != string::npos)
            throw Error("E_NODE","Invalid network junction name " + name);
        if (deck) {
            // Do not shadow a deck or thermal node with a new junction.
            try {
                return deck->node(name);
            } catch (const Error& e) {
                if (e.code != "E_NODE") throw;
            }
        }
        if (junctions.size() + circuit.nodes >= size_t(std::numeric_limits<int>::max()/2))
            throw Error("E_AC_SIZE","Too many network nodes.");
        return junctions.emplace(key,circuit.nodes+int(junctions.size())).first->second;
    }

    void load(const NetworkSpec& file) {
        const auto& path = file.path;
        const auto& mapping = file.pins;
        const auto& delays = file.delays;
        std::ifstream in(path);
        if (!in) throw Error("E_TOUCHSTONE","Could not open " + path);
        WaveNetwork net{read_touchstone(in,path,file.tolerance),{},{}};
        const size_t count = net.data.ohms.size();
        if (size_t(std::count(mapping.begin(),mapping.end(),','))+1 != 2*count)
            throw Error("E_PORT",path + " needs " + std::to_string(count) +
                        " terminal pairs in file order. Use POS,NEG[,POS,NEG...].");
        std::istringstream pins(mapping);
        for (size_t i=0; i<count; ++i) {
            string p,n;
            if (!std::getline(pins,p,',') || !std::getline(pins,n,',') || p.empty() || n.empty())
                throw Error("E_PORT","Missing --network terminal in " + mapping);
            net.pins.push_back({node(p,true),node(n,true)});
        }
        if (delays) {
            std::istringstream times(*delays);
            for (string field; std::getline(times,field,',');) {
                auto t = quantity(field,mi::time_dim,"network port delay");
                if (!(t >= 0 && std::isfinite(t)))
                    throw Error("E_PORT","Expected a finite nonnegative port delay.");
                net.delays.push_back(t);
            }
            if (net.delays.size() != count || delays->ends_with(','))
                throw Error("E_PORT","Supply one --network-delays time per file port.");
        }
        networks.push_back(std::move(net));
        mappings.push_back(mapping);
    }

    string describe(const Vec& hz) const {
        if (networks.empty()) return {};
        std::ostringstream out;
        out << std::setprecision(17) << R"("networks":[)";
        for (size_t i=0; i<networks.size(); ++i) {
            const auto& data = networks[i].data;
            auto interpolated = std::count_if(hz.begin(),hz.end(),[&](double f){
                return !std::binary_search(data.hz.begin(),data.hz.end(),f);
            });
            out << (i?",":"") << R"({"pins":)" << json(mappings[i]) << R"(,"ohms":[)";
            for (size_t k=0; k<data.ohms.size(); ++k) out << (k?",":"") << data.ohms[k];
            const auto& delays = networks[i].delays;
            if (!delays.empty()) {
                out << R"(],"port_delays_s":[)";
                for (size_t k=0; k<delays.size(); ++k) out << (k?",":"") << delays[k];
            }
            out << R"(],"samples":)" << data.hz.size()
                << R"(,"min_hz":)" << data.hz.front() << R"(,"max_hz":)" << data.hz.back()
                << R"(,"interpolation":"linear_complex","interpolated":)" << interpolated
                << R"(,"samples_over_default":)" << data.samples_over_default;
            if (data.allowed_excess)
                out << R"(,"passivity_gain_tolerance":)" << *data.allowed_excess
                    << R"(,"passivity":)" << (*data.allowed_excess == Touchstone::gain_tolerance
                                               ? R"("strict")" : R"("tolerant")");
            else out << R"(,"passivity_gain_tolerance":null,"passivity":"active")";
            out << '}';
        }
        out << "],";
        return out.str();
    }
};

struct Spec {
    string p, n;
    double z;

    Spec(const PortCase& data, const string& arg) {
        size_t a = arg.find(','), b = arg.rfind(',');
        if (a == b || !a || b == a+1 || b+1 == arg.size() || arg.find(',',a+1) != b)
            throw Error("E_PORT", "Expected --port POS,NEG,Z. Got " + arg);
        p = arg.substr(0,a);
        n = arg.substr(a+1,b-a-1);
        z = data.quantity(arg.substr(b+1),mi::resistance_dim,"port impedance");
    }
};

void report(const vector<Spec>& ports, const Vec& hz, const vector<vector<Phasor>>& points,
            const Stats& stats, const string& prefix) {
    std::ostringstream out;
    out << std::setprecision(17) << '{' << prefix << R"("solve":"ok","analysis":"scattering","ports":[)";
    for (size_t i=0; i<ports.size(); ++i) {
        const auto& [p,n,z] = ports[i];
        out << (i?",":"") << "{\"p\":" << json(p) << ",\"n\":" << json(n) << ",\"ohms\":" << z << '}';
    }
    out << "],\"points\":[";
    const size_t count = ports.size();
    for (size_t k=0; k<hz.size(); ++k) {
        out << (k?",":"") << "{\"hz\":" << hz[k] << ",\"s\":[";
        for (size_t i=0; i<count; ++i) {
            out << (i?",[":"[");
            for (size_t j=0; j<count; ++j) {
                auto z = points[k][i*count+j];
                out << (j?",[":"[") << z.real() << ',' << z.imag() << ']';
            }
            out << ']';
        }
        out << "]}";
    }
    out << "],\"stats\":{\"method\":" << json(stats.method) << ",\"factors\":" << stats.factors
        << ",\"solves\":" << stats.solves << ",\"newton\":" << stats.newton
        << ",\"worst_backward_error\":" << stats.worst_backward_error << "}}\n";
    std::cout << out.view();
}

struct PortOptions {
    vector<string> specs, frequencies;
    std::optional<std::array<string,3>> grid;
    bool log = false;

    bool option(const string& arg, size_t remaining, auto next) {
        if (arg == "--port" && remaining>=1) specs.push_back(next());
        else if (arg == "--freq" && !grid && remaining>=1) frequencies.push_back(next());
        else if ((arg == "--band" || arg == "--linear") && !grid && frequencies.empty() && remaining>=3) {
            grid = std::array{next(),next(),next()};
            log = arg == "--band";
        } else return false;
        return true;
    }

    void measure(PortCase& data, bool generic, bool export_file, bool& solving, const string& prefix) {
        vector<Spec> names;
        vector<WavePort> ports;
        for (const auto& arg : specs) {
            const auto& [p,n,z] = names.emplace_back(data,arg);
            ports.push_back({data.node(p),data.node(n),z});
        }
        Vec hz;
        for (const auto& f : frequencies) {
            auto value = data.quantity(f,mi::frequency_dim,"frequency");
            if (!((value > 0 || (!data.deck && value == 0)) && std::isfinite(value)))
                throw Error("E_AC_FREQ","Expected a positive frequency. Got " + f);
            hz.push_back(value);
        }
        if (grid) {
            const auto& [lo,hi,count] = *grid;
            hz = ac_grid(data.quantity(lo,mi::frequency_dim,"low frequency"),
                         data.quantity(hi,mi::frequency_dim,"high frequency"),
                         data.quantity(count,mi::scalar_dim,"point count"),log,"E_AC_FREQ");
        }
        if (hz.empty()) {
            if (data.deck && data.circuit.opt.band.count) hz = data.circuit.opt.band.frequencies();
            else if (data.deck) hz.push_back(data.circuit.opt.freq);
            else hz = data.networks.front().data.hz;
        }
        if (export_file && std::adjacent_find(hz.begin(),hz.end(),std::greater_equal<>()) != hz.end())
            throw Error("E_TOUCHSTONE","Use strictly increasing frequencies for Touchstone export.");
        Stats stats;
        solving = true;
        auto points = scattering(data.circuit,ports,hz,stats,generic,data.networks);
        if (export_file) {
            Vec ohms;
            for (const auto& p : ports) ohms.push_back(p.ohms);
            std::cout << touchstone(ohms,hz,points);
        } else report(names,hz,points,stats,prefix+data.describe(hz));
    }
};
} // namespace

void stream_ports(BoundCase& data, const vector<string>& args, bool generic, bool& solving,
                  const string& prefix) {
    PortOptions options;
    for (size_t i=1; i<args.size(); ++i) {
        if (!options.option(args[i],args.size()-i-1,[&]{ return args[++i]; }))
            throw Error("E_OPTION","Unknown or incomplete port option " + args[i]);
    }
    try {
        PortCase binding(&data,data.circuit());
        options.measure(binding,generic,false,solving,prefix);
    } catch (const Error& e) {
        if (e.code == "E_PORT" || e.code == "E_PORT_DRIVE") solving = false;
        throw;
    }
}

int ports_cli(int argc, char** argv, string& module) {
    AnalysisRecord record(module,"--ports");
    bool solving = false, generic = false;
    bool export_file = false, json_output = false;
    try {
        CliInput input;
        vector<NetworkSpec> files;
        PortOptions options;
        for (int i=1; i<argc; ++i) {
            string arg = argv[i];
            int start = i;
            if (arg == "--help" || arg == "-h") { std::cout << help; return 0; }
            if (arg == "--touchstone") export_file = true;
            else if (arg == "--json") json_output = true;
            else if (arg == "--generic") generic = true;
            else if (arg == "--network" && i+2<argc) {
                files.push_back({argv[i+1],argv[i+2],{}});
                i += 2;
            } else if (arg == "--network-delays" && i+1<argc) {
                if (files.empty() || files.back().delays)
                    throw Error("E_OPTION","Use --network-delays once after each applicable --network.");
                files.back().delays = argv[++i];
            } else if (arg == "--network-active" || arg == "--passivity-tol") {
                if (files.empty() || files.back().policy_set)
                    throw Error("E_OPTION","Use one of --network-active or --passivity-tol EPS once after a --network.");
                auto& file = files.back();
                file.policy_set = true;
                if (arg == "--network-active") file.tolerance.reset();
                else {
                    std::string_view value = i+1<argc ? argv[++i] : "";
                    auto end = value.data()+value.size();
                    auto [ptr,ec] = std::from_chars(value.data(),end,*file.tolerance);
                    if (ec != std::errc{} || ptr != end)
                        throw Error("E_OPTION","Expected --passivity-tol EPS as a decimal wave gain tolerance.");
                }
            } else if (record.option(arg)) continue;
            else if (options.option(arg,argc-i-1,[&]{ return string(argv[++i]); })) {
                record.analysis.insert(record.analysis.end(),argv+start,argv+i+1);
            } else if (arg != "--ask" && input.option(argc,argv,i)) continue;
            else if (arg.starts_with("--"))
                throw Error("E_OPTION","Unknown or incomplete option " + arg + ". See mirch ports --help.");
            else input.argument(arg);
        }
        if (record.requested() && (export_file || !files.empty()))
            throw Error("E_OPTION","Records require JSON from an AC deck without --network.");
        if (export_file && json_output) throw Error("E_OPTION","Choose --json or --touchstone.");
        if ((input.path.empty() && files.empty()) || options.specs.empty()) throw Error("E_OPTION",help);
        if (input.path.empty() && (input.typed || input.legacy || !input.experiment.empty() || !input.modules.empty()))
            throw Error("E_OPTION","Supply an AC deck when using deck options.");
        record.prepare(input);
        std::optional<BoundCase> deck;
        Circuit empty;
        empty.opt.analysis = Analysis::AC;
        if (!input.path.empty()) {
            deck.emplace(input);
            // Compact models can add private nodes. Allocate AC junctions last.
            deck->prepare_models();
            record.bind(input,*deck,generic);
        }
        PortCase data(deck ? &*deck : nullptr,deck ? deck->circuit() : empty);
        for (const auto& file : files) data.load(file);
        options.measure(data,generic,export_file,solving,record.prefix);
        return std::cout.flush() ? 0 : 1;
    } catch (const Error& e) {
        if (e.code == "E_PORT" || e.code == "E_PORT_DRIVE") solving = false;
        std::cerr << e.code << ' ' << e.what() << '\n';
        if (!export_file) std::cout << '{' << record.prefix << "\"solve\":\"" << (solving ? "failed" : "not_run")
                  << "\",\"error\":" << json_error(e) << "}\n";
        return solving ? 1 : 2;
    } catch (const std::exception& e) {
        std::cerr << "E_INTERNAL " << e.what() << '\n';
        return 1;
    }
}

} // namespace mirch
