#include "error.hpp"
#include "cli_help.hpp"
#include "tolerance.hpp"
#include "tolerance_net.hpp"
#include "cli_input.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace mirch {
namespace {
using namespace tolerance;
const char* usage = "usage: mirch --tolerance FRACTION DECK [--min VOLTS] [--max VOLTS] "
                    "[--vary RNAME=FRACTION]... [--witness FILE] [--refine] [--experiment NAME] "
                    "[--observe NAME] [NAME=VALUE ...]";

string quote(const string& text) {
    string result = "\"";
    for (unsigned char c : text) {
        if (c == '"' || c == '\\') result += '\\';
        result += c < 32 ? ' ' : c;
    }
    return result + '"';
}

void array(std::ostream& out, const Vec& x) {
    out << '[';
    for (size_t i = 0; i < x.size(); ++i) {
        if (!std::isfinite(x[i])) throw Error("E_RANGE", "nonfinite proof data");
        out << (i ? "," : "") << x[i];
    }
    out << ']';
}

void proof(std::ostream& out, const Proof& p) {
    out << "{\"alpha\":" << p.alpha << ",\"v\":";
    array(out,p.voltage);
    out << ",\"u\":";
    array(out,p.flow);
    out << '}';
}

void side(std::ostream& out, const Side& result) {
    out << "{\"outer\":" << result.outer
        << ",\"witness_lo\":" << result.witness_lo
        << ",\"witness_hi\":" << result.witness_hi
        << ",\"signs\":" << quote(result.signs)
        << ",\"mix_steps\":" << result.mixed_steps;
    out << ",\"steps\":[";
    bool comma = false;
    for (const auto& step : result.steps) {
        if (comma) out << ',';
        comma = true;
        out << "{\"fixed\":" << quote(step.fixed) << ",\"x\":";
        array(out,step.x);
        out << ",\"z\":";
        array(out,step.z);
        out << ",\"dx\":";
        array(out,step.dx);
        out << ",\"dz\":";
        array(out,step.dz);
        out << '}';
    }
    out << ']';
    out << ",\"global\":";
    proof(out,result.global);
    out << ",\"upper\":";
    proof(out,result.upper);
    out << ",\"lower\":";
    proof(out,result.lower);
    out << '}';
}

void write_witness(const string& path, const Network& net, const Envelope& answer) {
    std::ostringstream out;
    out << std::setprecision(17) << "{\"nodes\":[";
    for (int i = 0; i < net.n; ++i) out << quote(net.deck.names[i]) << ',';
    out << "\"0\"],\"resistors\":[";
    for (size_t k = 0; k < net.edges.size(); ++k)
        out << (k ? "," : "") << '[' << quote(net.names[k]) << ',' << net.edges[k].tol << ']';
    out << "],\"probe\":[" << net.p << ',' << net.q << "],\"neg\":";
    side(out,answer.low);
    out << ",\"pos\":";
    side(out,answer.high);
    out << "}\n";
    auto data = out.str();
    std::FILE* file = std::fopen(path.c_str(),"wx");
    if (!file) throw Error("E_IO", "cannot create a new witness file " + path);
    auto size = std::fwrite(data.data(),1,data.size(),file);
    if (std::fclose(file) || size != data.size())
        throw Error("E_IO", "failed to finish writing " + path);
}

int run(int argc, char** argv) {
    auto start = std::chrono::steady_clock::now();
    if (argc < 3) throw Error("E_OPTION", usage);
    CliInput input;
    int first = input.first_operand(argc,argv);
    std::optional<string> min, max, observation;
    string witness;
    Overrides changes;
    bool refine = false;
    for (int i = first+1; i < argc; ++i) {
        if (std::string_view(argv[i]) == "--json" || input.option(argc,argv,i)) continue;
        string arg = argv[i];
        if (!arg.starts_with("--")) {
            input.argument(arg);
            continue;
        }
        if (arg == "--refine" && !refine) {
            refine = true;
            continue;
        }
        if (++i >= argc) throw Error("E_OPTION", usage);
        string value = argv[i];
        if (arg == "--min" && !min) min = value;
        else if (arg == "--max" && !max) max = value;
        else if (arg == "--observe" && !observation) observation = value;
        else if (arg == "--witness" && witness.empty() && !value.empty()) witness = value;
        else if (arg == "--vary" && value.find('=') != string::npos) {
            auto sep = value.find('=');
            changes.emplace_back(value.substr(0,sep),value.substr(sep+1));
        } else throw Error("E_OPTION", usage);
    }
    input.load_modules();
    BoundCase data(input);
    data.select_one("tolerance",observation);
    data.prepare_models();
    double fraction = data.quantity(argv[first],mi::scalar_dim,"tolerance");
    double lower = min ? data.quantity(*min,mi::voltage_dim,"--min") : -infinity;
    double upper = max ? data.quantity(*max,mi::voltage_dim,"--max") : infinity;
    if (lower > upper) throw Error("E_OPTION", "minimum exceeds maximum");
    const auto& deck = data.circuit();
    std::unordered_map<string,double> individual;
    for (const auto& [key,value] : changes) {
        const auto& name = deck.devices[data.device(key)].name;
        if (!individual.emplace(name,data.quantity(value,mi::scalar_dim,"--vary")).second)
            throw Error("E_TOLERANCE", "duplicate fraction for " + key);
    }
    Network net(deck,fraction,std::move(individual));
    auto answer = optimize(net,refine);
    if (!witness.empty()) write_witness(witness,net,answer);
    const auto& a = answer.low;
    const auto& b = answer.high;
    bool pass = -a.outer >= lower && b.outer <= upper;
    bool fail = -a.witness_lo < lower || b.witness_lo > upper;
    const char* decision = !min && !max ? "range" :
                           pass ? "pass" : fail ? "fail" : "unresolved";
    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    auto counts = [](const Side& side) {
        string out = "[";
        for (auto& step : side.steps) {
            if (out.size() > 1) out += ",";
            out += std::to_string(std::count(step.fixed.begin(),step.fixed.end(),'?'));
        }
        return out + "]";
    };
    std::cout << std::setprecision(17) << "{\"status\":\"ok\",\"unit\":\"V\",\"decision\":\""
              << decision << "\",\"minimum\":{\"lower\":" << -a.outer
              << ",\"upper\":" << -a.witness_lo << ",\"witness_lower\":" << -a.witness_hi
              << ",\"mix_steps\":" << a.mixed_steps << ",\"remaining\":" << counts(a)
              << "},\"maximum\":{\"lower\":" << b.witness_lo << ",\"upper\":" << b.outer
              << ",\"witness_upper\":" << b.witness_hi << ",\"mix_steps\":" << b.mixed_steps << ",\"remaining\":" << counts(b)
              << "},\"stats\":{\"method\":\"resistor-box\",\"resistors\":" << net.edges.size()
              << ",\"refine\":" << quote(answer.refinement)
              << ",\"factors\":" << answer.stats.factors << ",\"solves\":" << answer.stats.solves
              << ",\"seconds\":" << elapsed << "}}\n";
    if (!std::cout.flush()) return 3;
    return pass ? 0 : fail ? 1 : 2;
}
} // namespace

int tolerance_cli(int argc, char** argv) {
    if (argc == 2 && help::option(argv[1])) { std::cout << usage << '\n'; return 0; }
    try {
        return run(argc,argv);
    } catch (const std::exception& e) {
        auto typed = dynamic_cast<const Error*>(&e);
        string code = typed ? typed->code : "E_TOLERANCE";
        std::cerr << code << ' ' << e.what() << '\n';
        std::cout << "{\"status\":\"error\",\"error\":{\"code\":" << quote(code)
                  << ",\"message\":" << quote(e.what()) << "}}\n";
        return 3;
    }
}
} // namespace mirch
