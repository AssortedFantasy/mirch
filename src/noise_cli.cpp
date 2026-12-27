#include "noise.hpp"
#include "cli.hpp"
#include "frontend.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>

namespace mirch {
namespace {
constexpr auto usage = "usage: mirch --noise --input SOURCE [--band LO_HZ HI_HZ POINTS] "
    "[--kelvin T] [--mute-noise RNAME] [--inject-current-noise INAME A_PER_SQRT_HZ] "
    "[--contributors] [--sampled] [--mi|--legacy] [--experiment NAME] "
    "[--ask MEASUREMENT] [--observe NAME] AC_DECK [NAME=VALUE ...]";

Vec band(double lo, double hi, double points) {
    if (!(lo > 0 && hi > lo && points >= 2 && points <= 1000000 && std::trunc(points)==points))
        throw Error("E_NOISE_FREQ", "Expected 0 < low < high and 2 to 1000000 logarithmic points");
    Vec hz(static_cast<size_t>(points));
    hz.front() = lo;
    hz.back() = hi;
    for (size_t i=1;i+1<hz.size();++i)
        hz[i]=std::exp(std::lerp(std::log(lo),std::log(hi),i/(points-1)));
    return hz;
}

void strings(std::ostream& out, const vector<string>& names) {
    out << '[';
    for (size_t k=0;k<names.size();++k) out << (k?",":"") << json(names[k]);
    out << ']';
}

int print(const NoiseReport& data, const NoiseRequest& req, const Stats& stats) {
    bool complete = true;
    std::ostringstream out;
    out << std::setprecision(17) << "{\"input\":" << json(data.input)
        << ",\"input_unit\":" << json(data.input_unit)
        << ",\"input_psd_unit\":" << json(data.input_unit+"^2/Hz")
        << ",\"spectrum\":\"one_sided\",\"resistor_kelvin\":" << data.resistor_kelvin
        << ",\"muted_resistors\":";
    strings(out,req.mute_resistors);
    out << ",\"source_count\":" << data.sources.size();
    if (req.contributors) {
        out << ",\"sources\":";
        strings(out,data.sources);
    }
    out << ",\"results\":{";
    for (size_t k=0;k<data.traces.size();++k) {
        const auto& t=data.traces[k];
        if (k) out << ',';
        out << json(t.name) << ":{\"unit\":" << json(t.unit)
            << ",\"output_psd_unit\":" << json(t.unit+"^2/Hz")
            << ",\"gain_unit\":" << json(t.unit+"/"+data.input_unit)
            << ",\"points\":[";
        string referred = "ok";
        for (size_t j=0;j<t.points.size();++j) {
            const auto& p=t.points[j];
            if (j) out << ',';
            out << "{\"hz\":" << data.hz[j] << ",\"gain_real\":" << p.gain.real()
                << ",\"gain_imag\":" << p.gain.imag() << ",\"output_psd\":" << p.output_psd;
            if (p.input_psd) out << ",\"input_psd\":" << *p.input_psd;
            else {
                string reason=p.uncertain_gain ? "uncertain_gain" : "zero_gain";
                out << ",\"input_psd\":null,\"input_status\":" << json(reason);
                if (referred=="ok" || p.uncertain_gain) referred=reason;
                complete=false;
            }
            if (req.contributors) {
                out << ",\"source_output_psd\":[";
                for (size_t i=0;i<p.source_psd.size();++i) out << (i?",":"") << p.source_psd[i];
                out << ']';
            }
            out << '}';
        }
        if (referred=="ok" && !t.input_rms && data.hz.size()>1)
            referred=t.input_integration;
        out << "],\"input_status\":" << json(referred);
        if (data.hz.size()>1) {
            out << ",\"output_integration\":" << json(t.output_integration)
                << ",\"input_integration\":" << json(t.input_integration)
                << ",\"output_rms\":";
            if (t.output_rms) out << *t.output_rms;
            else out << "null";
            if (!t.output_rms || !t.input_rms) complete=false;
            out << ",\"input_rms\":";
            if (t.input_rms) out << *t.input_rms;
            else out << "null";
        }
        out << '}';
    }
    out << "},\"status\":\"" << (complete?"ok":"incomplete")
        << "\",\"stats\":{\"method\":" << json(stats.method) << ",\"factors\":" << stats.factors
        << ",\"contour_nodes\":" << stats.steps << ",\"solves\":" << stats.solves << ",\"worst_backward_error\":" << stats.worst_backward_error
        << "}}\n";
    if (!(std::cout << out.str() << std::flush)) return 3;
    return complete ? 0 : 1;
}

int run(int argc,char** argv) {
    NoiseRequest request;
    InputSpec input;
    vector<std::pair<string,string>> extra;
    vector<string> observations;
    std::optional<std::array<string,3>> range;
    std::optional<string> kelvin;
    for (int i=1;i<argc;++i) {
        auto next = [&]() -> string {
            if (++i==argc) throw Error("E_OPTION",usage);
            return argv[i];
        };
        if (input.option(argc,argv,i)) continue;
        string arg=argv[i];
        if (arg=="--input" && request.input.empty()) request.input=next();
        else if (arg=="--observe") observations.push_back(next());
        else if (arg=="--band" && !range) range=std::array{next(),next(),next()};
        else if (arg=="--kelvin" && !kelvin) kelvin=next();
        else if (arg=="--mute-noise") request.mute_resistors.push_back(next());
        else if (arg=="--inject-current-noise") {
            string name=next();
            extra.emplace_back(name,next());
        } else if (arg=="--contributors" && !request.contributors) request.contributors=true;
        else if (arg=="--sampled" && !request.sampled_only) request.sampled_only=true;
        else if (arg.starts_with("--")) throw Error("E_OPTION",usage);
        else input.argument(arg);
    }
    if (input.path.empty() || request.input.empty()) throw Error("E_OPTION",usage);
    BoundCase bound(input);
    bound.require_primitive("noise");
    const auto& c=bound.circuit();
    if (c.opt.analysis!=Analysis::AC)
        throw Error("E_NOISE","Noise requires an AC analysis.");
    bound.prepare_models();
    request.case_sensitive_names=bound.typed();
    if (range) {
        const auto& [lo,hi,count]=*range;
        request.hz=band(bound.quantity(lo,mi::frequency_dim,"--band low"),
                        bound.quantity(hi,mi::frequency_dim,"--band high"),
                        bound.quantity(count,mi::scalar_dim,"--band count"));
    }
    if (kelvin) request.resistor_kelvin=bound.quantity(*kelvin,mi::scalar_dim,"--kelvin");
    std::set<int> selected;
    for (const auto& name : observations) {
        int i=bound.observation(name);
        if (!selected.insert(i).second)
            throw Error("E_NOISE_PROBE","Duplicate observation "+name);
        request.observations.push_back(c.queries[i]);
    }
    for (const auto& q : request.observations.empty() ? c.queries : request.observations)
        if (q.metric!=Metric::Mag)
            throw Error("E_NOISE_PROBE",q.name+" is not a magnitude. Use --observe NAME "
                        "to select a mag observation for noise.");
    for (const auto& [name,literal] : extra) {
        const auto wanted=bound.key(name);
        auto it=std::find_if(c.devices.begin(),c.devices.end(),[&](const Device& d) {
            return d.kind==Kind::I && bound.key(d.name)==wanted;
        });
        if (it==c.devices.end())
            throw Error("E_NOISE_SOURCE", "Expected an independent current source named "+name);
        // Specify the RMS current in a 1 Hz bandwidth.
        double asd=bound.quantity(literal,mi::current_dim,"--inject-current-noise");
        double psd=asd*asd;
        if (asd<0 || !std::isfinite(psd) || (asd>0 && !psd))
            throw Error("E_NOISE_SOURCE",name+" requires representable nonnegative A/sqrt(Hz)");
        request.injections.push_back({it->name,{{it->pin[0],it->pin[1]}},
                                      [psd](double){return psd;}});
    }
    Stats stats;
    auto data=noise_sweep(c,request,stats);
    return print(data,request,stats);
}
} // namespace

int noise_cli(int argc,char** argv) {
    try {
        return run(argc,argv);
    } catch (const Error& error) {
        std::cerr << error.code << ' ' << error.what() << '\n';
        std::cout << "{\"status\":\"failed\",\"error\":{\"code\":" << json(error.code)
                  << ",\"message\":" << json(error.what()) << "}}\n";
        return 3;
    }
}
} // namespace mirch
