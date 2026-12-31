#include "error.hpp"
#include "analysis.hpp"
#include "analysis_cli.hpp"
#include "stamp.hpp"
#include "session.hpp"
#include "simulate.hpp"
#include "dc_sweep.hpp"
#include "ac_band.hpp"
#include "cli.hpp"
#include "utf8.hpp"
#include "cli_help.hpp"
#include "cli_input.hpp"
#include "cli_route.hpp"
#include "step_cli.hpp"
#include "gradient_cli.hpp"
#include "ac_gradient_grid.hpp"
#include "native_edit.hpp"
#include "parameter_gradient.hpp"
#include "bias.hpp"
#include "noise.hpp"
#include "shooting.hpp"
#include "scattering.hpp"
#include "stability_cli.hpp"
#include "stb.hpp"
#include <algorithm>
#include <filesystem>
#ifdef _WIN32
#include "windows_host.hpp"
#include <fcntl.h>
#include <io.h>
#else
#include <unistd.h>
#endif
#include "quantity.hpp"
#include "skew.hpp"
#include "disturb.hpp"
#include "fault.hpp"
#include "tolerance.hpp"
#include "version.hpp"
#include "record.hpp"
#include "profile.hpp"
#include <bit>
#include <cstdint>
#include <chrono>
#include <cctype>
#include <cmath>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <optional>
#include <sstream>

namespace mirch {
namespace {
using Clock = std::chrono::steady_clock;
constexpr auto usage = help::overview;

struct Flags : Request {
    CliInput input;
    bool batch = false, check = false, inspect = false, experiment_only = false;
    bool human = false, explicit_json = false, explain = false, gradients = false, geometry = false, delvto = false;
    bool no_geometry = false;
    bool record = false, inputs_only = false, profiling = false, newton_log = false;
    bool record_module = false;
    bool recording() const { return record || inputs_only; }
    string item, wrt, module;
    vector<string> race_names;
    vector<string> trace_names;
    vector<string> ac_request;
    string window_start, window_end;

    // Return the number of tokens consumed. The same options apply at
    // startup and after a per-request --sensitivity selector.
    int gradient_option(const string& arg, std::string_view next) {
        if (arg == "--compact-geometry" || arg == "--no-compact-geometry") {
            if (arg == "--compact-geometry") geometry = true;
            else no_geometry = true;
            if (geometry && no_geometry)
                throw Error("E_OPTION", "Choose only one of --compact-geometry and --no-compact-geometry.");
        } else if (arg == "--delvto") delvto = true;
        else if (arg == "--wrt") {
            if (!wrt.empty() || next.empty() || next.starts_with("--"))
                throw Error("E_OPTION", "Supply one --wrt NAME per sensitivity request.");
            wrt = next;
            return 2;
        } else return 0;
        return 1;
    }
};

// Resolve against this row's binding, before any solver can accept or
// decline the circuit. A stream can alternate checked and native decks.
Request bind_request(const Flags& flags, const BoundCase& data) {
    Request request = flags;
    for (const auto& name : flags.trace_names) {
        const int index = data.observation(name);
        auto& probes = request.trace_probes;
        if (std::find(probes.begin(),probes.end(),index) != probes.end())
            throw Error("E_PROBE", "Duplicate --trace-probe " + name);
        probes.push_back(index);
    }
    request.trace_from = data.circuit().opt.tstart;
    if (!flags.window_start.empty()) {
        request.trace_from = data.quantity(flags.window_start,mi::time_dim,"--trace-window start");
        request.trace_to = data.quantity(flags.window_end,mi::time_dim,"--trace-window end");
        if (!(0 <= request.trace_from && request.trace_from < request.trace_to &&
              request.trace_to <= data.circuit().opt.stop))
            throw Error("E_WINDOW", "Expected --trace-window 0 <= START < END <= transient stop.");
    }
    auto crossing = [&](const string& name) {
        int index;
        try {
            index = data.observation(name);
        } catch (const Error& e) {
            if (e.code != "E_PROBE") throw;
            throw Error("E_MEASURE", "Unknown --race measurement " + name);
        }
        const auto metric = data.circuit().queries[index].metric;
        if (metric != Metric::Rise && metric != Metric::Fall)
            throw Error("E_MEASURE", "--race needs a crossing measurement for " + name);
        return index;
    };
    for (const auto& pair : flags.race_names) {
        auto comma = pair.find(',');
        if (comma == 0 || comma == string::npos || comma+1 == pair.size() ||
            pair.find(',',comma+1) != string::npos)
            throw Error("E_MEASURE", "Expected --race first,second");
        int a = crossing(pair.substr(0,comma)), b = crossing(pair.substr(comma+1));
        if (a == b) throw Error("E_MEASURE", "Expected two distinct measurements in a race.");
        request.races.emplace_back(a,b);
    }
    return request;
}

int host_command(int argc, char** argv) {
    // Bind to this installation. Never search the working directory for
    // code to execute and never pass deck contents through a shell.
    std::error_code ec;
    auto exe = executable_path(ec);
    const std::string_view command = argv[1];
    auto tool = exe.parent_path().parent_path() / "tools";
    if (command == "compare") tool /= "decision.py";
    else if (command == "import") tool /= "import.py";
    else if (command == "pdk") tool /= "pdk.py";
    else if (command == "step") tool /= "step.py";
    else if (command == "plot") tool /= "plot.py";
    else if (command == "spef") tool /= "spef.py";
    else if (command == "channel") tool /= "fit_channel.py";
    else return 2;
    if (ec || !std::filesystem::is_regular_file(tool,ec))
        throw Error("E_TOOL","Cannot find " + tool.string() + " alongside this build.");
    vector<string> words{"python3","-E","-s",tool.string()};
    if (command == "pdk") {
        // Render a runnable example even if this build is not on PATH.
        // Local profiles also use this build to inspect the active input tree.
        words.insert(words.end(), {"--mirch", exe.string()});
#ifdef MIRCH_BSIM4
        words.insert(words.end(), {"--bsim4-solver", exe.string()});
#endif
#ifdef MIRCH_OSDI
        words.insert(words.end(), {"--osdi-solver", exe.string()});
#endif
    } else if (command == "step") {
        words.push_back(exe.string());
    } else if (command == "compare" || command == "channel") {
        words.insert(words.end(), {"--mirch",exe.string()});
    }
    for (int k=2; k<argc; ++k) words.emplace_back(argv[k]);
#ifdef _WIN32
    return windows_python(words);
#else
    vector<char*> pointers;
    for (auto& w : words) pointers.push_back(w.data());
    pointers.push_back(nullptr);
    execvp("python3", pointers.data());
    throw Error("E_TOOL",string("Could not start python3. ") + std::strerror(errno));
#endif
}

// Stream failed trials immediately. A terminal error need not produce a
// results row with stats, and a long run must not buffer its retry history.
void log_trial(const string& id, const Circuit& c, const NewtonLog::Trial& trial,
               const char* method, int order, double t, double end, int retry,
               std::string_view reason, double error) {
    std::ostringstream out;
    auto ticks = [](double t) { return std::bit_cast<std::uint64_t>(std::abs(t)); };
    out << std::setprecision(17) << "trial {\"case\":" << json(id)
        << ",\"method\":" << json(method) << ",\"order\":" << order
        << ",\"t\":" << t << ",\"end\":" << end << ",\"h\":" << end-t
        << ",\"ticks\":" << ticks(end)-ticks(t) << ",\"retry\":" << retry
        << ",\"reason\":" << json(string(reason));
    auto field = [&](const char* name, double value) {
        out << ",\"" << name << "\":";
        if (std::isfinite(value)) out << value;
        else out << "null";
    };
    if (error) field("defect",error);
    if (trial.iteration) {
        out << ",\"stage\":" << trial.stage << ",\"iteration\":" << trial.iteration;
        field("update",trial.update);
    }
    const auto& b = trial.balance;
    if (b.row>=0 && reason=="E_NEWTON") {
        out << ",\"row\":" << json(c.names[b.row])
            << ",\"differential\":" << (b.differential ? "true" : "false");
        field("residual",b.residual);
        field("newton_limit",b.newton_limit);
        if (b.kcl_limit!=infinity) field("kcl_limit",b.kcl_limit);
        field("roundoff",b.roundoff);
        field("accepted_x",b.accepted);
        field("trial_x",b.trial);
        field("accepted_q",b.accepted_q);
        field("trial_q",b.trial_q);
        field("flow",b.flow);
        field("dynamic",b.dynamic);
    }
    out << "}\n";
    std::cerr << out.str();
}

void report_profile(std::ostream& out, const TransientProfile& p, double elapsed, bool human) {
    double initial = p.initial.seconds(), device = p.device.seconds(), linear = p.linear.seconds();
    double other = std::max(0.,elapsed - (initial + device + linear));
    if (human) {
        out << "Wall time   initial " << engineering(initial,"s",4)
            << "   devices + stamps " << engineering(device,"s",4) << " (" << p.device.calls << " evaluations)"
            << "   linear " << engineering(linear,"s",4) << " (" << p.linear.calls << " calls)"
            << "   other " << engineering(other,"s",4) << '\n'
            << "Retries    Newton " << p.newton_retries << "   other solve " << p.other_solve_retries
            << "   charge probe " << p.probe_retries << '\n';
    } else {
        out << ",\"profile\":{\"initial_seconds\":" << initial << ",\"device_seconds\":" << device
            << ",\"linear_seconds\":" << linear << ",\"other_seconds\":" << other
            << ",\"device_evaluations\":" << p.device.calls << ",\"linear_calls\":" << p.linear.calls
            << ",\"newton_retries\":" << p.newton_retries << ",\"other_solve_retries\":" << p.other_solve_retries
            << ",\"probe_retries\":" << p.probe_retries;
    }
    if (p.bsim_predictions) {
        if (human) out << "BSIM4 device predictions  " << p.bsim_predictions << '\n';
        else out << ",\"bsim_predictions\":" << p.bsim_predictions;
    }
    if (p.osdi_predictions) {
        if (human) out << "OSDI device predictions   " << p.osdi_predictions << '\n';
        else out << ",\"osdi_predictions\":" << p.osdi_predictions;
    }
    auto histogram = [&](const char* name, const TransientProfile::Counts& counts) {
        if (human) out << "Largest error (" << name << ")";
        else out << "," << json(name) << ":{";
        for (size_t i=0; i<counts.size(); ++i) {
            if (human) out << "   " << p.names[i] << " " << counts[i];
            else out << (i ? "," : "") << json(p.names[i]) << ":" << counts[i];
        }
        out << (human ? '\n' : '}');
    };
    histogram("accepted",p.accepted);
    histogram("rejected",p.rejected);
    if (!human) out << '}';
}

bool report(const string& id, const Results& results, const Circuit& c, const RunStats& s,
            int before, double elapsed, const string& mode, const Flags& flags, const string& record,
            const Stability& stability, const TransientProfile* profile, bool typed) {
    if (results.size() != c.queries.size())
        throw Error("E_RESULTS", "Incomplete measurement vector.");
    const bool ok = std::all_of(results.begin(), results.end(),
                                [](const Result& r) { return r.status == "ok"; });
    for (const auto& r : results)
        if (!std::isfinite(r.value)) throw Error("E_RESULTS", "Nonfinite measurement.");
    if (flags.human) {
        report_model_compatibility(c,std::cout,true);
        show(c,results,s,elapsed,flags.input.asks,typed);
        if (c.opt.analysis == Analysis::AC) {
            std::cout << "Small-signal equilibrium stability  " << stability.status;
            if (stability.growing_modes>0)
                std::cout << "  (" << stability.growing_modes << " growing)";
            std::cout << '\n';
        }
        if (profile) report_profile(std::cout,*profile,elapsed,true);
        return ok;
    }
    std::ostringstream out;
    out << std::setprecision(17) << "{\"case\":" << json(id)
        << ",\"solve\":\"ok\",\"status\":\"" << (ok ? "ok" : "incomplete") << "\",\"results\":{";
    write_results(out,c,results,s.measured_by);
    out << '}';
    if (c.opt.analysis == Analysis::AC) write_stability(out,stability);
    report_model_compatibility(c,out,false);
    if (!record.empty()) out << ",\"record\":" << record;
    out << ",\"stats\":{\"method\":" << json(s.method) << ",\"elaboration\":" << json(mode)
        << ",\"original_unknowns\":" << before << ",\"unknowns\":" << c.size()
        << ",\"steps\":" << s.steps << ",\"rejected\":" << s.rejected
        << ",\"newton\":" << s.newton << ",\"solves\":" << s.solves
        << ",\"factors\":" << s.factors << ",\"worst_backward_error\":" << s.worst_backward_error
        << ",\"factor_columns\":" << s.factor_columns
        << ",\"seconds\":" << elapsed;
    write_dc_stats(c,out,s);

    if (!s.dispatch.empty()) out << ",\"dispatch\":" << json(s.dispatch);
    if (s.bdf_order_limit)
        out << ",\"control\":\"projected\",\"order_limit\":" << s.bdf_order_limit
            << ",\"peak_order\":" << s.bdf_peak_order
            << ",\"order_drops\":" << s.bdf_order_drops
            << ",\"scaled_residual\":" << s.bdf_scaled_residual;
    if (s.trap_restarts) out << ",\"trap_restarts\":" << s.trap_restarts;
    if (!s.ac_references.empty()) {
        out << ",\"ac_references\":[";
        for (size_t i=0; i<s.ac_references.size(); ++i)
            out << (i ? "," : "") << json(c.names[s.ac_references[i]]);
        out << ']';
    }
    if (c.opt.analysis == Analysis::Tran) {
        bool any = false;
        for (size_t i=0; i<results.size(); ++i) {
            if (results[i].status != "ok") continue;
            bool first = true;
            for (auto [begin,end,segments] : results[i].sampling) {
                if (begin < 0 && !segments) continue;
                if (first) {
                    out << (any ? "," : ",\"sampling\":{") << json(c.queries[i].name) << ":[";
                    first = false;
                    any = true;
                } else out << ',';
                if (segments) out << segments;
                else out << '[' << begin << ',' << end << ']';
            }
            if (!first) out << ']';
        }
        if (any) out << '}';
        auto timestamps = [&](const char* name, double Result::* field) {
            bool first = true;
            for (size_t i=0; i<results.size(); ++i) {
                const auto& r = results[i];
                if (r.status != "ok" || r.*field < 0) continue;
                if (first) out << ',' << json(name) << ":{";
                else out << ',';
                out << json(c.queries[i].name) << ':' << r.*field;
                first = false;
            }
            if (!first) out << '}';
        };
        timestamps("confirmed_at",&Result::confirmed_at);
        timestamps("extremum_at",&Result::extremum_at);
        bool first = true;
        for (size_t i=0; i<results.size(); ++i) {
            const auto& r = results[i];
            if (r.status != "ok" || !r.jump_quadratures) continue;
            out << (first ? ",\"jump_quadratures\":{" : ",") << json(c.queries[i].name)
                << ':' << r.jump_quadratures;
            first = false;
        }
        if (!first) out << '}';
    }
    if (profile) report_profile(out,*profile,elapsed,false);
    inspect_prebias(c,out,&s);
    if (!s.regions.empty()) {
        out << ",\"largest_region\":" << s.largest << ",\"regions\":{";
        bool comma = false;
        for (const auto& [method,n] : s.regions) {
            if (comma) out << ',';
            out << json(method) << ':' << n;
            comma = true;
        }
        out << '}';
    }
    if (s.underflow_rows) out << ",\"underflow_rows\":" << s.underflow_rows;
    if (s.hb_samples) out << ",\"hb_samples\":" << s.hb_samples;
    if (!s.hb_order_probe.empty()) out << ",\"hb_order_probe\":" << json(s.hb_order_probe);
    if (s.active_states) out << ",\"active_states\":" << s.active_states;
    if (s.device_evals) out << ",\"device_evals\":" << s.device_evals;
    if (s.logic_pruned) out << ",\"logic_pruned\":" << s.logic_pruned;
    if (s.logic_reused || s.logic_computed)
        out << ",\"logic_reused\":" << s.logic_reused << ",\"logic_computed\":" << s.logic_computed;
    if (s.feed_ramps)
        out << ",\"feed_step\":" << s.feed_step << ",\"feed_ramps\":" << s.feed_ramps;
    if (s.feed_reused || s.feed_computed)
        out << ",\"feed_reused\":" << s.feed_reused << ",\"feed_computed\":" << s.feed_computed;
    if (c.opt.stop > 0 && elapsed > 0 && std::isfinite(c.opt.stop / elapsed))
        out << ",\"simulated_per_second\":" << c.opt.stop / elapsed;
    std::cout << out.str() << "}}\n";
    return ok;
}

bool run(const Flags& startup, const string& id, const vector<string>& args, Session* session = nullptr) {
    bool solving = false;
    const bool snapshot = session && args.size() > 1 && args[1] == "--snapshot";
    string record;
    bool replacing = session && (args.empty() || args.front() != "-");
    auto failure = [&](const Error& error) {
        if (replacing) session->discard();
        bool machine = !startup.human && (!startup.check || startup.explicit_json || startup.recording());
        cli_error(error,machine,solving,record.empty() ? "" : "\"record\":" + record + ",",id);
        return false;
    };
    try {
        const auto start = Clock::now();
        if (startup.batch && !valid_utf8(id))
            throw Error("E_CASE","Expected a UTF-8 case ID.");
        if (args.empty() || (startup.batch && !session && args.front() == "-"))
            throw Error("E_CASE", "Expected an explicit deck path.");
        InputSpec input = startup.input;
        if (startup.batch && args.size() > 1 && args[1] == "--step-plan") {
            if (!session || args.size() != 2 || startup.gradients || startup.inspect)
                throw Error("E_OPTION","Expected ID DECK --step-plan under --stream --reuse.");
            input.argument(args[0]);
            std::cout << step_plan(*session, id, input);
            return true;
        }
        vector<string> analysis = startup.ac_request;
        string item = startup.item;
        bool selected = false;
        for (size_t i=0; i<args.size(); ++i) {
            if (snapshot && i == 1) continue;
            const auto& arg = args[i];
            if (startup.batch && i && (arg=="--ports" || arg=="--noise" || arg=="--bias" ||
                                     arg=="--sensitivity" || arg=="--stb" || arg=="--pss" ||
                                     arg=="--ac" || arg=="--dc")) {
                if (snapshot) throw Error("E_OPTION", "--snapshot cannot select an analysis.");
                // The remainder of this row belongs to a single command.
                // Bind and record the same frozen inputs as an ordinary run.
                if (!analysis.empty()) throw Error("E_OPTION","Choose one analysis per case.");
                analysis.assign(args.begin()+i,args.end());
                break;
            }
            if (startup.batch && i && (arg=="--ask" || arg=="--experiment" || arg=="--seed" || arg=="--sampling")) {
                if (i+1 == args.size() || args[i+1].empty())
                    throw Error("E_OPTION",arg+" requires a value in this case.");
                if (arg=="--ask") input.asks.push_back(args[++i]);
                else if (arg=="--sampling") input.set_sampling(args[++i]);
                else if (arg=="--seed") input.set_seed(args[++i]);
                else {
                    if (selected) throw Error("E_OPTION","Choose one experiment per case.");
                    input.experiment = args[++i];
                    selected = true;
                }
            } else if (startup.batch && i && startup.inspect && !startup.experiment_only &&
                       !arg.starts_with("--") && arg.find('=') == string::npos && item.empty()) {
                if (arg.empty()) throw Error("E_NAME","Expected a nonempty item name.");
                item = arg;
            } else input.argument(arg);
        }
        // A stream selector must not affect the following request. Reuse
        // the CLI path so --wrt reaches the binder before elaboration.
        std::optional<Flags> gradient;
        if (!analysis.empty() && analysis.front() == "--sensitivity") {
            if (startup.gradients || startup.inspect || startup.profiling || startup.specialized())
                throw Error("E_OPTION", "--sensitivity requires a general simulation stream.");
            gradient = startup;
            gradient->gradients = true;
            for (size_t i=1; i<analysis.size();) {
                if (analysis[i] == "--ac") {
                    gradient->ac_request.assign(analysis.begin()+i,analysis.end());
                    break;
                }
                int n = gradient->gradient_option(analysis[i], i+1 < analysis.size() ?
                                                  std::string_view(analysis[i+1]) : std::string_view());
                if (!n) throw Error("E_OPTION", "Unknown --sensitivity option " + analysis[i]);
                i += n;
            }
        }
        const Flags& flags = gradient ? *gradient : startup;
        replacing = false;
        RunRecord captured;
        if (snapshot) {
            // Another process can join a study only with the identical frozen
            // source tree. Load the first binding without duplicating the solve.
            // A bad edit can still capture a usable tree. Report both outcomes.
            if (flags.gradients || flags.inspect)
                throw Error("E_OPTION","--snapshot requires a simulation stream.");
            if (!flags.input.modules.empty() && flags.module.empty())
                throw Error("E_OPTION","Start the stream with --record or --record-module.");
            string issue;
            if (input.path != "-") {
                try { BoundCase first(input, session); }
                catch (const Error& e) {
                    if (e.code == "E_INTERNAL") throw;
                    issue = ",\"binding_error\":" + json_error(e);
                }
            } else if (args.size() != 2)
                throw Error("E_OPTION","Supply only - --snapshot to read a frozen snapshot.");
            captured.observe(input);
            const string sources = session->visit_snapshot(input.visit) ? captured.inputs() : "[]";
            const string build = version_json();
            std::cout << "{\"case\":" << json(id) << ",\"status\":\"ok\",\"solve\":\"not_run\","
                      << "\"record\":{\"schema\":\"mirch.snapshot.v1\",\"build\":" << build
                      // Built-in models load on demand with a pinned digest.
                      << (flags.input.modules.empty() ? "" : ",\"osdi\":" + flags.module)
                      << ",\"inputs\":" << sources << "}" << issue << "}\n";
            return true;
        }
        if (flags.recording()) captured.observe(input);
        BoundCase data(input,session,flags.wrt);
        Circuit& full = data.circuit();
        // A row-local axis also appears in --record. Never leave it on
        // the retained scalar binding, even when validation or a solve fails.
        const bool ac_override = !flags.ac_request.empty() || (!analysis.empty() && analysis.front()=="--ac");
        struct RestoreBand {
            Options& opt;
            double freq;
            AcBand band;
            ~RestoreBand() { opt.freq = freq; opt.band = band; }
        } restore_band{full.opt,full.opt.freq,full.opt.band};
        if (ac_override) {
            full.opt.band = requested_band(data,flags.ac_request.empty() ? analysis : flags.ac_request,
                                           input.overrides);
            full.opt.freq = full.opt.band.start;
        }
        if (full.opt.band.count && flags.specialized())
            throw Error("E_OPTION","AC sweeps support auto or --generic.");
        if (full.opt.band.count && full.queries.size() > 1000000u / full.opt.band.count)
            throw Error("E_RANGE","AC exceeds one million measurements. Reduce the probes or point count.");
        DCOverride dc_override(data,input.overrides,analysis);
        if (full.opt.analysis == Analysis::DC && full.queries.size() > 1000000u / full.sweep.size())
            throw Error("E_RANGE", ".dc exceeds one million measurements. Reduce the probes or point count.");
        if (full.opt.analysis == Analysis::TF && (flags.gradients || flags.specialized() || !flags.race_names.empty()))
            throw Error("E_OPTION", ".tf uses the general solver without sensitivity or races.");
        if (full.opt.analysis == Analysis::DC && (flags.gradients || flags.specialized()))
            throw Error("E_OPTION", ".dc uses the general solver without sensitivity.");
        if (full.opt.analysis != Analysis::Tran && (!flags.trace.empty() || flags.strategy == Strategy::Fold))
            throw Error("E_OPTION", "--trace and --fold require a transient analysis.");
        if (full.opt.method != TranMethod::Auto && (flags.specialized() ||
                !flags.race_names.empty() || (full.opt.projected() && flags.gradients)))
            throw Error("E_OPTION", string("method=") + method_name(full.opt.method) +
                        " conflicts with this workflow. Use tran.method=auto.");
        if (flags.profiling && (full.opt.analysis != Analysis::Tran || has_line(full)))
            throw Error("E_OPTION","--profile requires a transient analysis without transmission lines.");
        Request request = bind_request(flags,data);
        TransientProfile profile;
        if (flags.profiling) request.profile = &profile;
        NewtonLog log;
        if (flags.newton_log) {
            log.write = [&](auto&&... args) { log_trial(id,args...); };
            profile.log = &log;
        }
        data.prepare_models();
        if (flags.record) record = captured.encode(input,data,request,flags.module,flags.race_names,analysis);
        if (flags.inputs_only)
            record = "{\"schema\":\"mirch.inputs.v1\",\"inputs\":" + captured.inputs() + "}";
        if (!analysis.empty() && !gradient && !ac_override && !dc_override) {
            const string& command = analysis.front();
            if (flags.inspect || flags.gradients || flags.profiling || flags.explain ||
                (flags.strategy!=Strategy::Auto && !(flags.strategy==Strategy::Generic && command=="--ports")))
                throw Error("E_OPTION",command+" requires a simulation stream. Only ports supports --generic.");
            if (command!="--noise" && !input.asks.empty())
                throw Error("E_OPTION",command+" cannot take --ask measurements.");
            string prefix = "\"case\":" + json(id) + ",";
            if (!record.empty()) prefix += "\"record\":" + record + ",";
            if (command=="--pss") {
                stream_pss(data,analysis,solving,prefix);
                return true;
            }
            if (command=="--stb") {
                stream_stb(data,analysis,solving,prefix);
                return true;
            }
            if (command=="--noise") return stream_noise(data,analysis,solving,prefix);
            if (command=="--ports")
                stream_ports(data,analysis,flags.strategy==Strategy::Generic,solving,prefix);
            else stream_bias(data,analysis,solving,prefix);
            return true;
        }
        if (flags.check) {
            if (flags.recording() || flags.explicit_json)
                std::cout << "{\"case\":" << json(id)
                          << ",\"solve\":\"not_run\",\"status\":\"ok\""
                          << (record.empty() ? "" : ",\"record\":" + record) << "}\n";
            return true;
        }
        if (flags.inspect) {
            if (flags.human) {
                if (!data.typed() || !describe_binding(*data.design(), item))
                    describe_item(full, item, data.typed());
            } else if (flags.batch || !item.empty()) {
                // A late inspection error must not leave a partial JSON object.
                std::ostringstream row;
                row << std::setprecision(17);
                inspect(full, row, data.design(), record, id, flags.experiment_only, item);
                std::cout << row.view();
            } else {
                // Preserve the unwrapped experiment consumed by record tools.
                inspect(full, std::cout, data.design(), record,
                        flags.explicit_json ? id : string{}, flags.experiment_only);
            }
            return true;
        }
        // Reporting appends labels for derived results. A retained session
        // must never hand those labels to the solver on the next request.
        struct RestoreQueries {
            Circuit& c;
            size_t count = c.queries.size();
            ~RestoreQueries() { c.queries.resize(count); }
        } restore{full};
        auto suggest_probe = [&] {
            if (!flags.human || !flags.trace.empty() || !full.queries.empty()) return;
            if (data.typed()) std::cout << "No measurements requested. See mirch --help mi for probes.\n";
            else if (full.opt.analysis == Analysis::AC)
                std::cout << "No measurements requested. Add --ask 'v(NODE) mag' with a circuit node.\n";
            else if (full.opt.analysis == Analysis::Tran)
                std::cout << "No measurements requested. Add --ask 'v(NODE) max' or --trace FILE.\n";
            else if (full.opt.analysis == Analysis::Op || full.opt.analysis == Analysis::DC)
                std::cout << "No measurements requested. Add --ask 'v(NODE)' with a circuit node.\n";
        };
        solving = true;
        if (full.opt.band.count && !flags.gradients) {
            Stats stats;
            auto series = ac_sweep(full,stats,flags.strategy == Strategy::Generic);
            const double elapsed = std::chrono::duration<double>(Clock::now()-start).count();
            if (flags.explain)
                std::cerr << "AC uses one fixed equilibrium, with frequency-dependent stamps and "
                          << "a separate checked solution at each grid point.\n";
            suggest_probe();
            return report_ac_sweep(full,series,stats,elapsed,id,session ? session->mode() : "fresh",
                                   record,flags.human);
        }
        if (full.opt.analysis == Analysis::DC) {
            Stats stats;
            auto series = dc_sweep(full,stats);
            const double elapsed = std::chrono::duration<double>(Clock::now()-start).count();
            if (flags.explain) {
                std::cerr << "Each .dc point starts from the previous bias when determined. ";
                if (full.sweep.outer.count)
                    std::cerr << "Row starts continue from the preceding row's first point. ";
                std::cerr << "Refine and reverse the grid to check branch selection.\n";
            }
            suggest_probe();
            return report_sweep(full,series,stats,elapsed,id,session ? session->mode() : "fresh",
                                record,flags.human);
        }
        if (flags.gradients) {
            if (data.parameter_deck()) {
                if (flags.specialized())
                    throw Error("E_OPTION","A native .param derivative requires the general solver. Omit --feed.");
                return parameter_gradient(input, data, id, flags.human, flags.explain, flags.no_geometry,
                                          session ? session->mode() : "", gradient ? &record : nullptr);
            }
            Sensitivity grad;
            ExperimentLinks moving;
            CheckedEdit native;
            const auto* links = data.typed() ? &data.design()->links : nullptr;
            const CheckedEdit* edit = nullptr;
            if (!flags.wrt.empty()) {
                if (data.typed()) edit = &data.design()->edit;
                else {
                    native = native_edit(data,flags.wrt,moving);
                    edit = &native;
                    links = &moving;
                }
            }
            std::optional<bool> geometry;
            if (flags.geometry || flags.no_geometry) geometry = flags.geometry;
            bool shift = flags.delvto || (edit && std::any_of(edit->fields.begin(),edit->fields.end(),
                [](const auto& path) { return path.first.ends_with(".delvto"); }));
            if (full.opt.band.count)
                return report_ac_gradients(full,geometry,links,edit,shift,data.typed(),id,
                                           flags.human,flags.explain,session ? session->mode() : "",
                                           gradient ? &record : nullptr);
            if (!session || flags.strategy == Strategy::Feed ||
                !session->measure_sensitivity(full, grad, geometry, links, edit, shift))
                grad = sensitivity(full, flags.strategy == Strategy::Feed, geometry, links, edit, shift);
            grad.checked = data.typed();
            complete_gradients(full, grad);
            if (flags.explain) {
                RunStats work;
                static_cast<Stats&>(work) = grad.forward;
                explain(full, work, flags, std::cerr);
                std::cerr << grad.reverse.solves << " reverse solves. ";
                if (!grad.checked || grad.edit.name.empty()) std::cerr << "Derivatives hold other physical fields fixed.\n";
                else std::cerr << "Following the checked override of " << grad.edit.name << ".\n";
            }
            return report_gradients(full, grad, id, flags.human, false, flags.geometry,
                                    session ? session->mode() : "", gradient ? &record : nullptr);
        }
        Circuit compact;
        const bool folded = flags.strategy == Strategy::Fold && !has_line(full) && quotient(full,compact);
        // A declined quotient leaves the entire circuit available, including
        // compact replicas with identical terminal voltage histories.
        if (!folded && flags.strategy == Strategy::Fold && full.opt.method == TranMethod::Auto)
            request.strategy = Strategy::Auto;
        const bool replicas = request.strategy == Strategy::Auto && request.trace.empty() &&
                              request.races.empty() && repeated_voltages(full,compact);
        Circuit& c = replicas || folded ? compact : full;
        RunStats stats;
        Results results;
        Stability stability;
        request.stability = &stability;
        if (!session || flags.specialized() ||
            !session->measure(c, results, stats, flags.strategy == Strategy::Generic))
            results = simulate(c, request, stats);
        else if (c.opt.analysis == Analysis::AC)
            stability = session->stability(c);
        if (!folded && flags.strategy == Strategy::Fold)
            stats.dispatch = "Fold unavailable. " + stats.dispatch;
        if (replicas) stats.dispatch += " Solved identical voltage-driven components once.";
        if (!full.derived.empty()) {
            append_derived(full.derived,c,results);
            if (!stats.measured_by.empty()) stats.measured_by.resize(results.size(),"derived");
        }
        const double elapsed = std::chrono::duration<double>(Clock::now()-start).count();
        if (flags.explain) explain(c,stats,request,std::cerr);
        suggest_probe();
        return report(id, results, c, stats, full.size(), elapsed, session ? session->mode() : "fresh",
                      flags, record, stability, request.profile, data.typed());
    } catch (const Error& e) {
        return failure(e);
    } catch (const std::exception& e) {
        return failure(Error("E_INTERNAL", e.what()));
    }
}

int dispatch(int argc, char** argv) {
    route_command(argc,argv);
    Flags flags;
#if defined(MIRCH_OSDI) && !defined(_WIN32)
    // The public and portable executables use the module pinned by tools/models.py.
    // Verify it on first use, before dlopen, even without --record. Resolve
    // against the running image, never argv[0], a deck or the caller's cwd.
    set_default_cmg([&flags] {
        std::error_code ec;
        auto exe = executable_path(ec);
        if (ec) return;
        auto dir = exe.parent_path();
        if (exe.filename() == "mirch") dir /= "models/ng";
        else if (exe.filename() == "solver" && dir.filename() == "bin") dir = dir.parent_path();
        else return;
#ifdef MIRCH_CMG_SHA256
        constexpr auto pin = MIRCH_CMG_SHA256;
#elif defined(__linux__) && defined(__aarch64__)
        constexpr auto pin = "fa35ad51638a2f66dd19517b205e96d3332a746e57c8ea973cadac3b144c6070";
#else
        constexpr auto pin = "e4f510cc290b127e0ee7b8ed2b55106bc74d163cceb729f7854d6ac623b7540b";
#endif
        flags.module = load_recorded_module(dir / "bsimcmg.osdi", pin);
    });
#endif
    // Both help spellings reach the command's own parser, without
    // treating a topic as a path or opening a file called "mi".
    if (argc == 3 && (help::option(argv[1]) || help::option(argv[2]))) {
        bool leading = help::option(argv[1]);
        std::string_view name = argv[leading ? 2 : 1];
        if (name.starts_with("--")) name.remove_prefix(2);
        if (auto topic = help::topic(name)) { help::print(std::cout,topic,argv[0]); return 0; }
        if (leading) {
            if (name != "ports" && name != "bias" && name != "compare" && name != "pdk" &&
                name != "noise" && name != "disturb" && name != "skew" && name != "fault" &&
                name != "tolerance" && name != "import" && name != "plot" && name != "step" &&
                name != "channel" && name != "spef" && name != "stb" && name != "pss") {
                throw Error("E_OPTION","Unknown help topic " + string(name) + ". See mirch --help.");
            }
            std::swap(argv[1],argv[2]);
        }
    }
    int start = 1;
    if (argc > 1) {
        string cmd = argv[1];
        // Preserve explicit module bindings for scripts that prepend them
        // to every invocation, including the two deck-free utilities.
        if (cmd == "--version" || cmd == "--quantity") {
            int out = 2;
            for (int i=2; i<argc; ++i) {
                std::string_view arg = argv[i];
                if (arg == "--osdi" && flags.input.option(argc,argv,i)) continue;
                if (cmd == "--quantity" && arg == "--json") continue;
                argv[out++] = argv[i];
            }
            argc = out;
            flags.input.load_modules();
        }
        if (cmd == "--version") return version_cli(argc-1, argv+1);
        if (cmd == "run") { flags.human = true; start = 2; }
        if (cmd == "sensitivity") { flags.gradients = true; flags.human = true; start = 2; }
        if (cmd == "check") { flags.check = true; start = 2; }
        if (cmd == "inspect") { flags.inspect = true; start = 2; }
        if (cmd == "outline") return outline_cli(argc-1,argv+1);
        if (cmd == "stb") return stb_cli(argc-1,argv+1,flags.module);
        if (cmd == "ports") return ports_cli(argc-1,argv+1,flags.module);
        if (cmd == "bias") return bias_cli(argc-1,argv+1,flags.module);
        if (cmd == "compare" || cmd == "pdk" || cmd == "import" || cmd == "plot" ||
            cmd == "channel" || cmd == "spef" || cmd == "step") return host_command(argc,argv);
        if (cmd == "--quantity") {
            if (argc < 3) throw Error("E_OPTION","Expected one or more physical quantities.");
            for (int k=2; k<argc; ++k) {
                const auto q = mi::parse_quantity(argv[k]);
                std::cout << "{\"unit\":" << json(mi::unit_name(q.dim))
                          << ",\"value\":" << q.value << "}\n";
            }
            return std::cout.flush() ? 0 : 1;
        }
        if (cmd == "pss") return shooting_cli(argc-1,argv+1,flags.module);
        if (cmd == "--noise" || cmd == "noise") return noise_cli(argc-1,argv+1,flags.module);
        if (cmd == "--disturb" || cmd == "disturb") return disturb_cli(argc-1, argv+1);
        if (cmd == "--skew" || cmd == "skew") return skew_cli(argc-1, argv+1);
        if (cmd == "--fault" || cmd == "fault") return fault_cli(argc-1, argv+1);
        if (cmd == "--tolerance" || cmd == "tolerance") return tolerance_cli(argc-1, argv+1);
    }
    vector<string> args;
    bool positional = false, explicit_text = false;
    auto argument = [&](const string& arg) {
        if (flags.inspect && !args.empty() && flags.item.empty() && arg.find('=')==string::npos) {
            if (arg.empty()) throw Error("E_OPTION","Expected a nonempty item name.");
            flags.item = arg;
        } else args.push_back(arg);
    };
    for (int k=start; k<argc; ++k) {
        string arg = argv[k];
        if (positional) {
            argument(arg);
            continue;
        }
        if (arg == "--") { positional = true; continue; }
        if (arg == "--help" || arg == "-h") {
            auto topic = start == 2 ? help::topic(argv[1]) : nullptr;
            help::print(std::cout,topic ? topic : usage,argv[0]);
            return 0;
        }
        if (flags.input.option(argc,argv,k)) continue;
        if (flags.gradients) {
            if (int count = flags.gradient_option(arg, k+1 < argc ? argv[k+1] : "")) {
                k += count-1;
                continue;
            }
        }
        auto operands = [&](int count) {
            if (k + count >= argc) return false;
            for (int i=1; i<=count; ++i)
                if (!*argv[k+i] || std::string_view(argv[k+i]).starts_with("--")) return false;
            return true;
        };
        if (arg == "--explain") flags.explain = true;
        else if (arg == "--profile") flags.profiling = true;
        else if (arg == "--newton-log") flags.profiling = flags.newton_log = true;
        else if (arg == "--record") flags.record = true;
        else if (arg == "--record-module") flags.record_module = true;
        else if (arg == "--record-inputs") flags.inputs_only = true;
        else if (arg == "--json" || arg == "--text") {
            flags.explicit_json |= arg == "--json";
            explicit_text |= arg == "--text";
            flags.human = !flags.explicit_json;
        } else if (arg == "--race" && operands(1)) flags.race_names.emplace_back(argv[++k]);
        else if (arg == "--ac" && flags.ac_request.empty() && operands(4)) {
            flags.ac_request.assign(argv+k,argv+k+5);
            k += 4;
        }
        else if (arg == "--reuse") flags.reuse = true;
        else if (arg == "--stage-charge" && flags.strategy == Strategy::Auto) flags.strategy = Strategy::StageCharge;
        else if (arg == "--generic" && flags.strategy == Strategy::Auto) flags.strategy = Strategy::Generic;
        else if (arg == "--feed" && flags.strategy == Strategy::Auto) flags.strategy = Strategy::Feed;
        else if (arg == "--fold" && flags.strategy == Strategy::Auto) flags.strategy = Strategy::Fold;
        else if (arg == "--logic" && flags.strategy == Strategy::Auto) flags.strategy = Strategy::Logic;
        else if (arg == "--extract" && flags.strategy == Strategy::Auto) flags.strategy = Strategy::Extract;
        else if (arg == "--memory" && flags.strategy == Strategy::Auto) flags.strategy = Strategy::Memory;
        else if (arg == "--batch" || arg == "--stream") flags.batch = true;
        else if (arg == "--check") flags.check = true;
        else if (arg == "--inspect") flags.inspect = true;
        else if (arg == "--experiment-only") flags.experiment_only = true;
        else if (arg == "--trace" && flags.trace.empty() && operands(1))
            flags.trace = argv[++k];
        else if (arg == "--trace-probe" && operands(1))
            flags.trace_names.emplace_back(argv[++k]);
        else if (arg == "--trace-points" && !flags.trace_points && operands(1))
            flags.trace_points = CliInput::positive_count("--trace-points",argv[++k]);
        else if (arg == "--trace-window" && flags.window_start.empty() && operands(2)) {
            flags.window_start = argv[++k];
            flags.window_end = argv[++k];
        }
        else if (arg.starts_with("--")) {
            throw Error("E_OPTION","Unknown or incomplete option " + arg + ". See mirch --help.");
        } else argument(arg);
    }
    flags.input.configure_threads();
    if (explicit_text && (flags.explicit_json || flags.recording())) {
        throw Error("E_OPTION","Choose --text or JSON output. Records require JSON.");
    }
    if (!flags.item.empty()) flags.human = !flags.explicit_json;
    if (flags.inspect && flags.item.empty() && flags.human) {
        throw Error("E_OPTION","Text inspection requires an item name. Omit --text for the full JSON circuit.");
    }
    if (flags.profiling && flags.strategy == Strategy::Auto) flags.strategy = Strategy::Generic;
    if (flags.profiling && (flags.strategy != Strategy::Generic || flags.gradients || flags.check || flags.inspect)) {
        throw Error("E_OPTION","--profile requires a --generic transient solve.");
    }
    if (flags.experiment_only && (!flags.inspect || !flags.item.empty())) {
        throw Error("E_OPTION","--experiment-only requires inspection without an item name.");
    }
    if (flags.record_module && !flags.reuse) {
        throw Error("E_OPTION","--record-module requires --stream --reuse.");
    }
    if (flags.inputs_only && (flags.record || flags.gradients || (!flags.item.empty() && flags.human))) {
        throw Error("E_OPTION","--record-inputs requires run, check, a simulation stream or JSON inspection without --record.");
    }
    if (flags.recording()) {
        if ((flags.record && flags.inspect) || flags.gradients) {
            throw Error("E_OPTION","--record is for run, check and simulation streams.");
        }
        flags.human = false;
    }
    if (flags.gradients && (flags.check || flags.inspect || !flags.trace.empty() ||
                            (flags.specialized() && flags.strategy != Strategy::Feed))) {
        throw Error("E_OPTION","sensitivity supports the general solver and --feed, without --trace.");
    }
    if (flags.trace.empty() && (!flags.trace_names.empty() || !flags.window_start.empty())) {
        throw Error("E_OPTION","--trace-probe and --trace-window require --trace FILE.");
    }
    if (flags.trace_points && (flags.trace.empty() || flags.trace_names.empty() || flags.trace_points<2))
        throw Error("E_OPTION","--trace-points N needs --trace FILE, at least one --trace-probe NAME and N >= 2.");
    const bool incompatible_trace=flags.specialized() &&
                                  !(flags.trace_points && flags.strategy==Strategy::Extract);
    if (!flags.trace.empty() && incompatible_trace) {
        throw Error("E_OPTION","--trace requires a complete trajectory. Remove the specialized solver option.");
    }
    if ((!flags.race_names.empty() && (flags.strategy != Strategy::Logic || flags.check || flags.inspect)) ||
        (flags.check && flags.inspect) || (flags.reuse && !flags.batch) ||
        (!flags.trace.empty() && (incompatible_trace || flags.batch || flags.check || flags.inspect)) ||
        (flags.batch ? flags.human || !args.empty() || flags.check : args.empty())) {
        throw Error("E_OPTION",usage);
    }
#ifdef MIRCH_OSDI
    if (!flags.input.modules.empty()) {
        if (flags.record || flags.record_module) flags.module = load_recorded_modules(flags.input.modules);
        else flags.input.load_modules();
    }
#endif
    if (!flags.batch) return run(flags, "default", args) && std::cout.flush() ? 0 : 1;

    Session session;
    bool ok = true, any = false;
    string line;
    while (std::getline(std::cin, line)) {
        std::istringstream fields(line);
        string id, field;
        if (!(fields >> id)) continue;
        any = true;
        args.clear();
        while (fields >> std::ws && fields.peek() != EOF) {
            if (!(fields >> std::quoted(field)) || (fields.good() && !std::isspace(fields.peek()) && !fields.eof())) {
                args.clear();
                break;
            }
            args.push_back(field);
        }
        if (!run(flags, id, args, flags.reuse ? &session : nullptr)) ok = false;
        if (!std::cout.flush()) return 1;
    }
    if (!any) cli_error(Error("E_CASE","No cases supplied."),flags.explicit_json);
    return ok && any && std::cin.eof() ? 0 : 1;
}
} // namespace
} // namespace mirch

int main(int argc, char** argv) {
    using namespace mirch;
#ifdef _WIN32
    // Keep CRLF and Ctrl-Z in the input bytes used for replay and hashes.
    _setmode(_fileno(stdin),_O_BINARY);
#endif
    std::ios::sync_with_stdio(false);
    std::cout << std::setprecision(17);
    const bool machine = json_requested(argc,argv);
    try {
        return dispatch(argc,argv);
    } catch (const Error& e) {
        cli_error(e,machine);
        return 2;
    } catch (const std::exception& e) {
        cli_error(Error("E_INTERNAL",e.what()),machine);
        return 1;
    }
}
