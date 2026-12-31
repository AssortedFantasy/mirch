#include "analysis_record.hpp"
#include "cli_help.hpp"
#include "noise.hpp"
#include "stability_cli.hpp"
#include "ac_grid.hpp"
#include "cli.hpp"
#include "analysis_cli.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>

namespace mirch {
namespace {
constexpr auto usage = "usage: mirch noise --input SOURCE [--band LO_HZ HI_HZ POINTS [--reference HZ]] "
    "[--source-resistor RNAME] [--kelvin T] [--mute-noise RNAME] [--inject-current-noise INAME A_PER_SQRT_HZ] "
    "[--contributors] [--cross FIRST SECOND] [--sampled] [--mi|--legacy] [--experiment NAME] "
    "[--junction-shot bidirectional|net] [--ask MEASUREMENT] [--observe NAME] [--record | --record-inputs] AC_DECK [NAME=VALUE ...]\n"
    "       mirch noise AC_DECK --difference FIRST SECOND LAG [--difference ...] [--aperture TIME] [--kelvin T]";

int show_help() {
    std::cout << usage << R"(

Select an AC magnitude measurement with --observe NAME. Use the drive
source name for --input. The logarithmic band includes both endpoints.

  mirch noise bench/noise/divider.cir --input V1 --contributors
)";
    return 0;
}

void strings(std::ostream& out, const vector<string>& names) {
    out << '[';
    for (size_t k=0;k<names.size();++k) out << (k?",":"") << json(names[k]);
    out << ']';
}

int print(const NoiseReport& data, const NoiseRequest& req, const Stats& stats, const string& prefix) {
    bool complete = true;
    std::ostringstream out;
    out << std::setprecision(17) << '{' << prefix << "\"input\":" << json(data.input)
        << ",\"input_unit\":" << json(data.input_unit)
        << ",\"input_psd_unit\":" << json(data.input_unit+"^2/Hz")
        << ",\"spectrum\":\"one_sided\",\"resistor_kelvin\":" << data.resistor_kelvin
        << ",\"muted_resistors\":";
    strings(out,req.mute_resistors);
    auto temperatures = [&](const char* field, const auto& values) {
        if (values.empty()) return;
        out << ',' << json(field) << ":{";
        for (size_t i=0; i<values.size(); ++i) {
            const auto& [name,kelvin] = values[i];
            out << (i ? "," : "") << json(name) << ':' << kelvin;
        }
        out << '}';
    };
    temperatures("local_resistor_kelvin",data.local_kelvin);
    temperatures("local_device_kelvin",data.local_device_kelvin);
    if (!data.laws.empty()) {
        out << R"(,"device_kelvin":)" << data.device_kelvin << R"(,"noise_laws":)";
        strings(out,data.laws);
    }
    write_stability(out,data.stability);
    out << R"(,"assumptions":["stationary_small_signal","independent_noise_sources")";
    if (std::any_of(data.laws.begin(), data.laws.end(), [](const string& law) {
            return law.starts_with("diode_net_current_shot");
        }))
        out << R"(,"net_diode_shot_omits_equilibrium_fluctuations")";
    if (std::any_of(data.laws.begin(), data.laws.end(), [](const string& law) {
            return law.starts_with("mos1_channel_nlev") && !law.starts_with("mos1_channel_nlev3");
        }))
        out << R"(,"gm_only_mos1_omits_zero_bias_channel_noise")";
    out << ']';
    out << ",\"source_count\":" << data.sources.size();
    if (data.reference_hz) out << R"(,"reference_hz":)" << *data.reference_hz;
    if (!data.source_resistor.empty())
        out << R"(,"source_resistor":)" << json(data.source_resistor)
            << R"(,"source_resistance_ohm":)" << data.source_resistance_ohm
            << R"(,"noise_reference_kelvin":)" << NoiseReport::noise_reference_kelvin;
    if (req.contributors) {
        out << ",\"sources\":";
        strings(out,data.sources);
    }
    if (!data.cross.empty()) {
        out << ",\"cross\":[";
        for (size_t i=0;i<data.cross.size();++i) {
            const auto& pair=data.cross[i];
            const auto& a=data.traces[pair.first];
            const auto& b=data.traces[pair.second];
            out << (i?",":"") << "{\"first\":" << json(a.name) << ",\"second\":" << json(b.name)
                << ",\"unit\":" << json(a.unit==b.unit ? a.unit+"^2/Hz" : a.unit+"*"+b.unit+"/Hz")
                << ",\"points\":[";
            for (size_t k=0;k<data.hz.size();++k) {
                out << (k?",":"") << "{\"hz\":" << data.hz[k]
                    << ",\"real\":" << pair.psd[k].real() << ",\"imag\":" << pair.psd[k].imag();
                if (!pair.difference_psd.empty())
                    out << ",\"difference_psd\":" << pair.difference_psd[k];
                out << '}';
            }
            out << "]}";
        }
        out << ']';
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
            if (!data.source_resistor.empty()) {
                if (p.figure)
                    out << R"(,"noise_factor":)" << p.figure->factor
                        << R"(,"noise_figure_db":)" << p.figure->db;
                else out << R"(,"noise_factor":null,"noise_figure_db":null)";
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
        if (data.reference_hz) {
            out << R"(,"reference_status":)" << json(t.reference_status)
                << R"(,"reference_gain":)" << t.reference_gain
                << R"(,"reference_input_rms":)";
            if (t.reference_input_rms) out << *t.reference_input_rms;
            else { out << "null"; complete=false; }
        }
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

int differences(const BoundCase& bound,const vector<std::array<string,3>>& args,double kelvin,
                double aperture, const string& prefix, bool& solving) {
    vector<NoiseDifference> pairs;
    const auto& c=bound.circuit();
    auto probe=[&](const string& name) {
        const auto& q=c.queries[bound.observation(name)];
        if (q.band!=Metric::Value || q.metric!=Metric::Mag || q.current)
            throw Error("E_NOISE_PROBE",name+" must be an AC voltage magnitude observation.");
        return q;
    };
    for (const auto& [x,y,lag]:args)
        pairs.push_back({probe(x),probe(y),bound.quantity(lag,mi::time_dim,"sample lag")});
    Stats stats;
    solving=true;
    auto result=noise_differences(c,kelvin,pairs,stats,aperture);
    bool complete=true;
    std::ostringstream out;
    out << std::setprecision(17) << '{' << prefix << "\"resistor_kelvin\":" << kelvin;
    auto stability=equilibrium_stability(c);
    stability.equilibrium="source_free";
    write_stability(out,stability);
    out << R"(,"assumptions":["thermal_equilibrium","independent_noise_sources"])"
        << ",\"aperture_s\":" << aperture << ",\"unit\":\"V\",\"differences\":[";
    for (size_t i=0;i<pairs.size();++i) {
        const auto& pair=pairs[i];
        out << (i?",":"") << "{\"first\":" << json(pair.first.name)
            << ",\"second\":" << json(pair.second.name) << ",\"lag_s\":" << pair.lag;
        if (result[i]) out << ",\"status\":\"ok\",\"rms\":" << *result[i];
        else {
            out << ",\"status\":\"unbounded_white_noise\",\"rms\":null";
            complete=false;
        }
        out << '}';
    }
    out << "],\"status\":" << json(complete?"ok":"incomplete") << ",\"stats\":{\"method\":"
        << json(stats.method) << ",\"factors\":" << stats.factors << ",\"solves\":" << stats.solves
        << ",\"moment_tables\":" << stats.steps << ",\"direct_retries\":" << stats.rejected << "}}\n";
    if (!(std::cout << out.str() << std::flush)) return 3;
    return complete ? 0:1;
}

struct NoiseOptions {
    NoiseRequest request;
    vector<std::pair<string,string>> extra;
    vector<string> observations;
    vector<std::array<string,3>> pairs;
    std::optional<std::array<string,3>> range;
    std::optional<string> kelvin, aperture, reference;

    bool option(const string& arg, auto next) {
        if (arg=="--input" && request.input.empty()) request.input=next();
        else if (arg=="--observe") observations.push_back(next());
        else if (arg=="--difference") pairs.push_back({next(),next(),next()});
        else if (arg=="--cross") request.cross.push_back({next(),next()});
        else if (arg=="--band" && !range) range=std::array{next(),next(),next()};
        else if (arg=="--reference" && !reference) reference=next();
        else if (arg=="--source-resistor" && request.source_resistor.empty()) {
            request.source_resistor=next();
            if (request.source_resistor.empty()) throw Error("E_OPTION","Expected a source resistor name.");
        } else if (arg=="--kelvin" && !kelvin) kelvin=next();
        else if (arg=="--aperture" && !aperture) aperture=next();
        else if (arg=="--mute-noise") request.mute_resistors.push_back(next());
        else if (arg=="--inject-current-noise") {
            string name=next();
            extra.emplace_back(name,next());
        } else if (arg=="--contributors" && !request.contributors) request.contributors=true;
        else if (arg=="--sampled" && !request.sampled_only) request.sampled_only=true;
        else if (arg=="--junction-shot" && request.junction_shot == JunctionShot::Auto) {
            string mode = next();
            if (mode == "bidirectional") request.junction_shot = JunctionShot::Bidirectional;
            else if (mode == "net") request.junction_shot = JunctionShot::Net;
            else throw Error("E_OPTION","Expected --junction-shot bidirectional or net.");
        } else return false;
        return true;
    }

    void validate() const {
        if (request.input.empty() && pairs.empty()) throw Error("E_OPTION",usage);
        if (!pairs.empty() && request.junction_shot != JunctionShot::Auto)
            throw Error("E_OPTION","--junction-shot is for spectral noise only.");
        if (pairs.empty() && aperture) throw Error("E_OPTION","--aperture requires --difference.");
        if (!pairs.empty() && (!request.input.empty() || range || reference || !observations.empty() ||
            !request.cross.empty() || !request.mute_resistors.empty() || request.contributors ||
            !request.source_resistor.empty() ||
            request.sampled_only || !extra.empty()))
            throw Error("E_OPTION","Use --difference separately from spectral noise options.");
    }

    int measure(BoundCase& bound, bool& solving, const string& fields) try {
        const string prefix = fields + R"("solve":"ok","analysis":"noise",)";
        bound.require_primitive("noise");
        const auto& c=bound.circuit();
        if (c.opt.analysis!=Analysis::AC)
            throw Error("E_NOISE","Noise requires an AC analysis.");
        request.case_sensitive_names=bound.typed();
        if (range) {
            const auto& [lo,hi,count]=*range;
            request.hz=ac_grid(bound.quantity(lo,mi::frequency_dim,"--band low"),
                            bound.quantity(hi,mi::frequency_dim,"--band high"),
                            bound.quantity(count,mi::scalar_dim,"--band count"),true,"E_NOISE_FREQ");
        }
        if (reference) request.reference_hz=bound.quantity(*reference,mi::frequency_dim,"--reference");
        if (kelvin) request.resistor_kelvin=bound.quantity(*kelvin,mi::scalar_dim,"--kelvin");
        if (!pairs.empty()) {
            double width=aperture ? bound.quantity(*aperture,mi::time_dim,"sample aperture") : 0;
            if (aperture && !(width>0)) throw Error("E_NOISE_LAG","--aperture needs a positive duration.");
            auto common = request.resistor_kelvin;
            if (!common) for (const auto& d : c.devices) if (d.kind == Kind::R) {
                double t = d.model.basic().passive.celsius(c.opt.temp_c)+273.15;
                if (common && *common != t)
                    throw Error("E_NOISE_UNSUPPORTED", d.name+" violates thermal equilibrium for --difference.");
                common = t;
            }
            return differences(bound,pairs,common.value_or(c.opt.temp_c+273.15),width,prefix,solving);
        }
        std::set<int> selected;
        for (const auto& name : observations) {
            int i=bound.observation(name);
            if (!selected.insert(i).second)
                throw Error("E_NOISE_PROBE","Duplicate observation "+name);
            request.observations.push_back(c.queries[i]);
        }
        for (const auto& q : request.observations.empty() ? c.queries : request.observations)
            if (q.band!=Metric::Value || q.metric!=Metric::Mag)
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
        solving=true;
        auto data=noise_sweep(c,request,stats);
        return print(data,request,stats,prefix);
    } catch (const Error& e) {
        // Some request checks live in the electrical API. Both the command
        // and the stream must classify these as input errors.
        if (e.code=="E_NOISE" || e.code=="E_NOISE_INPUT" || e.code=="E_NOISE_FREQ" ||
            e.code=="E_NOISE_PROBE" || e.code=="E_NOISE_LAG" || e.code=="E_NOISE_MODEL" ||
            e.code=="E_NOISE_UNSUPPORTED") solving = false;
        throw;
    }
};

int run(int argc,char** argv, AnalysisRecord& record, bool& solving) {
    NoiseOptions options;
    CliInput input;
    for (int i=1;i<argc;++i) {
        auto next = [&]() -> string {
            if (++i==argc) throw Error("E_OPTION",usage);
            return argv[i];
        };
        if (std::string_view(argv[i]) == "--json" || input.option(argc,argv,i)) continue;
        string arg=argv[i];
        if (help::option(arg)) return show_help();
        if (record.option(arg)) continue;
        int start = i;
        if (options.option(arg,next)) {
            record.analysis.insert(record.analysis.end(),argv+start,argv+i+1);
        } else if (arg.starts_with("--")) throw Error("E_OPTION",usage);
        else input.argument(arg);
    }
    if (input.path.empty()) throw Error("E_OPTION",usage);
    options.validate();
    record.prepare(input);
    BoundCase bound(input);
    bound.prepare_models();
    record.bind(input,bound);
    return options.measure(bound,solving,record.prefix);
}
} // namespace

bool stream_noise(BoundCase& bound, const vector<string>& args, bool& solving, const string& prefix) {
    NoiseOptions options;
    for (size_t i=1; i<args.size(); ++i) {
        auto next=[&] {
            if (++i==args.size()) throw Error("E_OPTION",usage);
            return args[i];
        };
        if (!options.option(args[i],next)) throw Error("E_OPTION","Unknown noise option " + args[i]);
    }
    options.validate();
    return options.measure(bound,solving,prefix)==0;
}

int noise_cli(int argc, char** argv, string& module) {
    AnalysisRecord record(module,"--noise");
    if (argc == 2 && help::option(argv[1])) return show_help();
    bool solving=false;
    try {
        return run(argc,argv,record,solving);
    } catch (const Error& error) {
        cli_error(error,true,solving,record.prefix);
        return 3;
    } catch (const std::exception& e) {
        cli_error(Error("E_INTERNAL",e.what()),true,solving,record.prefix);
        return 3;
    }
}
} // namespace mirch
