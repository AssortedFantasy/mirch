#include "stamp.hpp"
#include "scattering.hpp"
#include "touchstone.hpp"
#include "ac_grid.hpp"
#include "cli.hpp"
#include "analysis_cli.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace mirch {
namespace {
constexpr auto help = R"(usage: mirch ports AC_DECK --port POS,NEG,Z [--port POS,NEG,Z ...]
       [--freq F ... | --band LO HI COUNT | --linear LO HI COUNT]
       [--touchstone] [--generic] [NAME=VALUE ...] [--mi | --legacy] [--experiment NAME]

Measure the full scattering matrix. Define each port in order, using two
nodes and a positive real reference resistance. Use no independent AC drive.
The reference loads do not change the DC operating point. With --freq,
the given frequencies replace the deck's AC frequency in the requested order.
--band spaces points logarithmically and --linear uses equal Hz steps.

  mirch ports line.cir --port in,0,50 --port out,0,75 --freq 1Meg --freq 2Meg
  mirch ports pair.mi --port hi,lo,100Ohm --freq 1MHz

JSON points contain s[receiver][drive] as [real, imaginary].
--generic skips the passive RC mesh reduction.
--touchstone writes a Touchstone 2.0 file to stdout. Use increasing frequencies.
)";

struct Spec {
    string p, n;
    double z;

    Spec(const BoundCase& data, const string& arg) {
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

    void measure(BoundCase& data, bool generic, bool export_file, bool& solving, const string& prefix) {
        vector<Spec> names;
        vector<WavePort> ports;
        for (const auto& arg : specs) {
            const auto& [p,n,z] = names.emplace_back(data,arg);
            ports.push_back({data.node(p),data.node(n),z});
        }
        Vec hz;
        for (const auto& f : frequencies) {
            auto value = data.quantity(f,mi::frequency_dim,"frequency");
            if (!(value > 0 && std::isfinite(value)))
                throw Error("E_AC_FREQ","Expected a positive frequency. Got " + f);
            hz.push_back(value);
        }
        if (grid) {
            const auto& [lo,hi,count] = *grid;
            hz = ac_grid(data.quantity(lo,mi::frequency_dim,"low frequency"),
                         data.quantity(hi,mi::frequency_dim,"high frequency"),
                         data.quantity(count,mi::scalar_dim,"point count"),log,"E_AC_FREQ");
        }
        if (hz.empty()) hz.push_back(data.circuit().opt.freq);
        if (export_file && std::adjacent_find(hz.begin(),hz.end(),std::greater_equal<>()) != hz.end())
            throw Error("E_TOUCHSTONE","Use strictly increasing frequencies for Touchstone export.");
        Stats stats;
        solving = true;
        auto points = scattering(data.circuit(),ports,hz,stats,generic);
        if (export_file) {
            Vec ohms;
            for (const auto& p : ports) ohms.push_back(p.ohms);
            std::cout << touchstone(ohms,hz,points);
        } else report(names,hz,points,stats,prefix);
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
        options.measure(data,generic,false,solving,prefix);
    } catch (const Error& e) {
        if (e.code == "E_PORT" || e.code == "E_PORT_DRIVE") solving = false;
        throw;
    }
}

int ports_cli(int argc, char** argv, [[maybe_unused]] string library) {
    bool solving = false, generic = false;
    const bool export_file = std::any_of(argv+1,argv+argc,[](std::string_view s){return s=="--touchstone";});
    try {
        InputSpec input;
        PortOptions options;
        for (int i=1; i<argc; ++i) {
            string arg = argv[i];
            if (arg == "--help" || arg == "-h") { std::cout << help; return 0; }
            if (arg == "--touchstone") continue;
            else if (arg == "--generic") generic = true;
            else if (options.option(arg,argc-i-1,[&]{ return string(argv[++i]); })) continue;
#ifdef MIRCH_OSDI
            else if (arg == "--osdi" && library.empty() && i+1<argc && *argv[i+1]) library = argv[++i];
#endif
            else if (arg != "--ask" && input.option(argc,argv,i)) continue;
            else if (arg.starts_with("--"))
                throw Error("E_OPTION","Unknown or incomplete option " + arg + ". See mirch ports --help.");
            else input.argument(arg);
        }
        if (input.path.empty() || options.specs.empty()) throw Error("E_OPTION",help);
#ifdef MIRCH_OSDI
        if (!library.empty()) load_osdi(library);
#endif
        BoundCase data(input);
        data.prepare_models();
        options.measure(data,generic,export_file,solving,{});
        return std::cout.flush() ? 0 : 1;
    } catch (const Error& e) {
        if (e.code == "E_PORT" || e.code == "E_PORT_DRIVE") solving = false;
        std::cerr << e.code << ' ' << e.what() << '\n';
        if (!export_file) std::cout << "{\"solve\":\"" << (solving ? "failed" : "not_run")
                  << "\",\"error\":" << json_error(e) << "}\n";
        return solving ? 1 : 2;
    } catch (const std::exception& e) {
        std::cerr << "E_INTERNAL " << e.what() << '\n';
        return 1;
    }
}

} // namespace mirch
