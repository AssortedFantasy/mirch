#include "stb.hpp"
#include "ac_grid.hpp"
#include "cli_help.hpp"
#include "analysis_record.hpp"
#include "stability_cli.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <set>
#include <sstream>

namespace mirch {
namespace {

constexpr auto usage =
    "usage: mirch stb AC_DECK (--probe Vloop | --diff-probe Vp,Vn [--common-mode])\n"
    "       [--band LOW_HZ HIGH_HZ COUNT] [--wrt DEVICE.FIELD ...] [--text|--json]\n"
    "       [--record|--record-inputs] [--mi|--legacy] [--experiment NAME]\n"
    "       [--osdi FILE ...] [--seed INTEGER] [NAME=VALUE ...]\n"
    "Use a series 0 V source. Differential probes must point the same way.\n"
    "The logarithmic band includes both endpoints. T is positive for negative feedback.\n"
    "Repeat --wrt for phase-margin derivatives, e.g. Cc.c Rz.r L1.l K1.k T1.z0 T1.td M1.w M1.l.";

string status(const vector<Crossing>& hits) {
    if (hits.empty()) return "none_in_band";
    if (hits.size()>1) return "multiple";
    auto direction = hits.front().direction;
    return direction=="falling" || direction=="rising" ? "unique" : direction;
}

void summary(std::ostream& out, const vector<Crossing>& hits, bool unity, bool unresolved=false) {
    const char* freq = unity ? "unity_hz" : "phase_crossover_hz";
    const char* margin = unity ? "phase_margin_deg" : "gain_margin_db";
    const char* kind = unity ? "unity" : "phase";
    auto state = unresolved ? "unresolved" : status(hits);
    out << ",\"" << kind << "_status\":" << json(state)
        << ",\"" << freq << "\":";
    if (state=="unique") out << hits[0].hz;
    else out << "null";
    out << ",\"" << margin << "\":";
    if (state=="unique") out << hits[0].margin;
    else out << "null";
    out << ",\"" << kind << "_crossings\":[";
    for (size_t i=0; i<hits.size(); ++i) {
        const auto& hit = hits[i];
        out << (i ? "," : "") << "{\"hz\":" << hit.hz
            << ",\"" << margin << "\":" << hit.margin
            << ",\"direction\":" << json(hit.direction) << '}';
    }
    out << ']';
}

struct OptionsStb {
    vector<string> names, fields;
    std::optional<std::array<string,3>> band;
    bool common = false, human = false;

    bool option(const string& arg, auto next) {
        if (arg=="--probe" && names.empty()) names.push_back(next());
        else if (arg=="--diff-probe" && names.empty()) {
            string pair=next();
            auto i=pair.find(',');
            if (!i || i==string::npos || i+1==pair.size() || pair.find(',',i+1)!=string::npos)
                throw Error("E_OPTION","Expected --diff-probe Vp,Vn.");
            names={pair.substr(0,i),pair.substr(i+1)};
        } else if (arg=="--common-mode" && !common) common=true;
        else if (arg=="--band" && !band) band=std::array{next(),next(),next()};
        else if (arg=="--wrt") fields.push_back(next());
        else return false;
        return true;
    }

    void validate() const {
        if (names.empty() || (common && names.size()!=2)) throw Error("E_OPTION",usage);
        for (const auto& field : fields) {
            auto pos=field.rfind('.');
            if (pos==string::npos || !pos || pos+1==field.size())
                throw Error("E_OPTION","Expected --wrt DEVICE.FIELD, e.g. Cc.c or M1.w.");
        }
    }

    void print(const LoopReport& r, const string& prefix) const {
        std::ostringstream out;
        const char* mode = names.size()==1 ? "single" : common ? "common" : "differential";
        if (human) {
            out << std::setprecision(8) << "Tian return ratio (1 + T), " << mode
                << " mode, " << r.points.size() << " samples\nDC feedback  " << r.polarity;
            if (r.dc) out << "  T(0) = " << *r.dc;
            else out << "  " << r.dc_status << " " << r.dc_error;
            out << "\nClosed-loop equilibrium  " << r.stability.status << '\n';
            auto show = [&](const vector<Crossing>& hits, const string& label, const string& units, bool unresolved=false) {
                out << label << "  " << (unresolved ? "unresolved" : status(hits)) << '\n';
                for (const auto& hit : hits)
                    out << "  " << hit.margin << units << " at " << hit.hz << " Hz (" << hit.direction << ")\n";
            };
            show(r.unity,"Phase margin"," deg");
            show(r.phase,"Gain margin"," dB",r.phase_unresolved);
            for (size_t i=0; i<r.gradient.size(); ++i)
                out << "dPM/d" << fields[i] << "  " << r.gradient[i] << " deg/SI\n";
            if (!fields.empty() && r.gradient.empty()) out << "No unique falling unity crossing for --wrt.\n";
            std::cout << out.str();
            return;
        }
        out << std::setprecision(17) << '{' << prefix
            << R"("analysis":"stb","solve":"ok","status":"ok","method":"tian","mode":)" << json(mode)
            << R"(,"probe":)" << json(names.front());
        if (names.size()==2) out << R"(,"second_probe":)" << json(names.back());
        out << R"(,"polarity":)" << json(r.polarity) << R"(,"dc_status":)" << json(r.dc_status)
            << R"(,"dc_return_ratio":)";
        if (r.dc) out << *r.dc;
        else out << "null";
        if (!r.dc_error.empty()) out << R"(,"dc_error":)" << json(r.dc_error);
        write_stability(out,r.stability);
        summary(out,r.unity,true);
        summary(out,r.phase,false,r.phase_unresolved);
        if (!fields.empty()) {
            out << R"(,"phase_margin_gradient":)";
            if (r.gradient.empty()) out << "null";
            else {
                out << '{';
                for (size_t i=0; i<fields.size(); ++i)
                    out << (i ? "," : "") << json(fields[i]) << ':' << r.gradient.at(i);
                out << R"(},"gradient_method":)" << json(r.gradient_method);
            }
        }
        out << R"(,"points":[)";
        for (size_t i=0; i<r.points.size(); ++i) {
            auto [hz,t,resolved] = r.points[i];
            double mag = std::abs(t);
            out << (i ? "," : "") << R"({"hz":)" << hz << R"(,"real":)" << t.real()
                << R"(,"imag":)" << t.imag() << R"(,"mag":)" << mag;
            if (mag && resolved) out << R"(,"db":)" << 20*std::log10(mag)
                         << R"(,"phase_deg":)" << std::arg(t)*(180/std::numbers::pi);
            else out << R"(,"db":null,"phase_deg":null,"status":"unresolved_phase")";
            out << '}';
        }
        out << R"(],"stats":{"ac_evaluations":)" << r.evaluations
            << R"(,"newton":)" << r.stats.newton << R"(,"factors":)" << r.stats.factors
            << R"(,"solves":)" << r.stats.solves << R"(,"worst_backward_error":)" << r.stats.worst_backward_error
            << R"(,"gradient_factors":)" << r.gradient_factors
            << R"(,"gradient_solves":)" << r.gradient_solves << "}}\n";
        std::cout << out.str() << std::flush;
    }

    void run(BoundCase& bound, bool& solving, const string& prefix) const {
        const auto& c = bound.circuit();
        StbRequest request;
        request.common=common;
        for (const auto& name : names) request.probes.push_back(bound.device(name));
        if (c.opt.band.count && band)
            throw Error("E_STB_FREQ","Choose the AC deck grid or --band on a scalar deck.");
        if (c.opt.band.count) request.hz=c.opt.band.frequencies();
        else if (band) {
            const auto& [lo,hi,count]=*band;
            request.hz=ac_grid(bound.quantity(lo,mi::frequency_dim,"--band low"),
                               bound.quantity(hi,mi::frequency_dim,"--band high"),
                               bound.quantity(count,mi::scalar_dim,"--band count"),true,"E_STB_FREQ");
        } else request.hz={c.opt.freq};
        std::set<string> unique;
        for (const auto& field : fields) {
            auto pos=field.rfind('.');
            const auto& d=c.devices.at(bound.device(field.substr(0,pos)));
            auto key=bound.key(field.substr(pos+1));
            if (!((d.kind==Kind::R && key=="r") || (d.kind==Kind::C && key=="c") ||
                  (d.kind==Kind::L && key=="l") || (d.kind==Kind::K && key=="k") ||
                  (d.kind==Kind::T && (key=="z0" || key=="td")) ||
                  ((d.kind==Kind::NMOS || d.kind==Kind::PMOS) && (key=="w" || key=="l"))))
                throw Error("E_OPTION","Expected a passive value or MOS geometry for --wrt "+field);
            if (!unique.insert(d.name+"."+key).second) throw Error("E_OPTION","Repeated --wrt "+field);
            request.fields.push_back(d.name+"."+key);
        }
        solving=true;
        try {
            print(stb(c,request),prefix);
        } catch (const Error& e) {
            if (e.code=="E_STB" || e.code=="E_STB_FREQ" || e.code=="E_STB_PROBE") solving=false;
            throw;
        }
    }
};
} // namespace

void stream_stb(BoundCase& bound, const vector<string>& args, bool& solving, const string& prefix) {
    OptionsStb options;
    for (size_t i=1; i<args.size(); ++i) {
        auto next=[&] {
            if (++i==args.size() || args[i].empty() || args[i].starts_with("--"))
                throw Error("E_OPTION",usage);
            return args[i];
        };
        if (!options.option(args[i],next)) throw Error("E_OPTION","Unexpected stb option "+args[i]);
    }
    options.validate();
    options.run(bound,solving,prefix);
}

int stb_cli(int argc, char** argv, string& module) {
    AnalysisRecord record(module,"--stb");
    OptionsStb options;
    bool solving=false, explicit_json=false;
    try {
        CliInput input;
        for (int i=1; i<argc; ++i) {
            auto next=[&]() -> string {
                if (++i==argc || !*argv[i] || std::string_view(argv[i]).starts_with("--"))
                    throw Error("E_OPTION",usage);
                return argv[i];
            };
            if (input.option(argc,argv,i)) continue;
            string arg=argv[i];
            if (help::option(arg)) {
                std::cout << usage << R"(

Insert the probe in series with the feedback path before closing the loop.
Check the crossings in the chosen band. See docs/feedback.md.

  mirch stb bench/stb/regulator.cir --probe Vloop --band 1 1Meg 91 --text
)";
                return 0;
            }
            if (record.option(arg)) continue;
            int start=i;
            if (options.option(arg,next)) {
                record.analysis.insert(record.analysis.end(),argv+start,argv+i+1);
            } else if (arg=="--text") options.human=true;
            else if (arg=="--json") explicit_json=true;
            else if (arg.starts_with("--")) throw Error("E_OPTION",usage);
            else input.argument(arg);
        }
        if (input.path.empty() || !input.asks.empty()) throw Error("E_OPTION",usage);
        if (options.human && (explicit_json || record.requested()))
            throw Error("E_OPTION","Choose --text or JSON output. Records require JSON.");
        options.validate();
        record.prepare(input);
        BoundCase bound(input);
        bound.prepare_models();
        record.bind(input,bound);
        options.run(bound,solving,record.prefix);
        return std::cout ? 0 : 3;
    } catch (const Error& e) {
        cli_error(e,!options.human || record.requested() || json_requested(argc,argv),solving,record.prefix);
        return 3;
    } catch (const std::exception& e) {
        cli_error(Error("E_INTERNAL",e.what()),!options.human || record.requested() || json_requested(argc,argv),solving,record.prefix);
        return 3;
    }
}
} // namespace mirch
