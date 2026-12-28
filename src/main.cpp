#include "error.hpp"
#include "analysis.hpp"
#include "analysis_cli.hpp"
#include "stamp.hpp"
#include "session.hpp"
#include "simulate.hpp"
#include "dc_sweep.hpp"
#include "cli.hpp"
#include "cli_help.hpp"
#include "frontend.hpp"
#include "gradient_cli.hpp"
#include "bias.hpp"
#include "noise.hpp"
#include "scattering.hpp"
#include "stability_cli.hpp"
#include <algorithm>
#include <filesystem>
#include <unistd.h>
#include "quantity.hpp"
#include "skew.hpp"
#include "disturb.hpp"
#include "fault.hpp"
#include "tolerance.hpp"
#include "version.hpp"
#include "record.hpp"
#include "profile.hpp"
#include <chrono>
#include <cctype>
#include <cmath>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace mirch {
namespace {
using Clock = std::chrono::steady_clock;
constexpr auto usage = help::overview;

struct Flags : Request {
    InputSpec input;
    bool batch = false, check = false, inspect = false, experiment_only = false;
    bool human = false, explicit_json = false, explain = false, gradients = false, geometry = false, delvto = false;
    bool record = false, inputs_only = false, profiling = false;
    bool record_module = false;
    bool recording() const { return record || inputs_only; }
    string osdi, item, wrt, module;
    vector<string> race_names;
    vector<string> trace_names;
    string window_start, window_end;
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

int host_command(int argc, char** argv, const string& library) {
    // Bind to this installation. Never search the working directory for
    // code to execute and never pass deck contents through a shell.
    std::error_code ec;
    auto exe = std::filesystem::read_symlink("/proc/self/exe",ec);
    const std::string_view command = argv[1];
    const auto tool = exe.parent_path().parent_path() / "tools" /
        (command == "pdk" ? "pdk.py" : command == "import" ? "import.py" : "decision.py");
    if (ec || !std::filesystem::is_regular_file(tool,ec)) {
        std::cerr << "E_TOOL Cannot find " << tool << " alongside this build.\n";
        return 2;
    }
    vector<string> words{"python3","-E","-s",tool.string()};
    if (command == "pdk") {
        // Render a runnable example even if this build is not on PATH.
        // The host tool only prints these paths. It never runs the solver.
#ifdef MIRCH_BSIM4
        words.insert(words.end(), {"--bsim4-solver", exe.string()});
#endif
#ifdef MIRCH_OSDI
        words.insert(words.end(), {"--osdi-solver", exe.string()});
#endif
    } else if (command == "compare") {
        words.insert(words.end(), {"--mirch",exe.string()});
        if (!library.empty()) words.insert(words.end(), {"--osdi",library});
    }
    for (int k=2; k<argc; ++k) words.emplace_back(argv[k]);
    vector<char*> pointers;
    for (auto& w : words) pointers.push_back(w.data());
    pointers.push_back(nullptr);
    execvp("python3", pointers.data());
    std::cerr << "E_TOOL Could not start python3. " << std::strerror(errno) << '\n';
    return 2;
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
            const Stability& stability, const TransientProfile* profile) {
    if (results.size() != c.queries.size())
        throw Error("E_RESULTS", "Incomplete measurement vector.");
    const bool ok = std::all_of(results.begin(), results.end(),
                                [](const Result& r) { return r.status == "ok"; });
    for (const auto& r : results)
        if (!std::isfinite(r.value)) throw Error("E_RESULTS", "Nonfinite measurement.");
    if (flags.human) {
        show(c,results,s,elapsed,flags.input.asks);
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
    if (!record.empty()) out << ",\"record\":" << record;
    out << ",\"stats\":{\"method\":" << json(s.method) << ",\"elaboration\":" << json(mode)
        << ",\"original_unknowns\":" << before << ",\"unknowns\":" << c.size()
        << ",\"steps\":" << s.steps << ",\"rejected\":" << s.rejected
        << ",\"newton\":" << s.newton << ",\"solves\":" << s.solves
        << ",\"factors\":" << s.factors << ",\"worst_backward_error\":" << s.worst_backward_error
        << ",\"factor_columns\":" << s.factor_columns
        << ",\"seconds\":" << elapsed;
    write_dc_stats(c,out,s);

    if (s.bdf_order_limit)
        out << ",\"control\":\"projected\",\"order_limit\":" << s.bdf_order_limit
            << ",\"peak_order\":" << s.bdf_peak_order
            << ",\"scaled_residual\":" << s.bdf_scaled_residual;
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

bool run(const Flags& flags, const string& id, const vector<string>& args, Session* session = nullptr) {
    bool solving = false;
    const bool snapshot = session && args.size() > 1 && args[1] == "--snapshot";
    string record;
    bool replacing = session && (args.empty() || args.front() != "-");
    auto failure = [&](const Error& error) {
        if (replacing) session->discard();
        std::cerr << id << " " << error.code << " " << error.what() << '\n';
        if ((!flags.check || flags.explicit_json || flags.recording()) && !flags.human)
            std::cout << "{\"case\":" << json(id)
                      << ",\"solve\":\"" << (solving ? "failed" : "not_run")
                      << "\",\"status\":\"" << (solving ? "failed" : "invalid")
                      << "\",\"error\":" << json_error(error)
                      << (record.empty() ? "" : ",\"record\":" + record) << "}\n";
        return false;
    };
    try {
        const auto start = Clock::now();
        if (args.empty() || (flags.batch && !session && args.front() == "-"))
            throw Error("E_CASE", "Expected an explicit deck path.");
        InputSpec input = flags.input;
        vector<string> analysis;
        string item = flags.item;
        bool selected = false;
        for (size_t i=0; i<args.size(); ++i) {
            if (snapshot && i == 1) continue;
            const auto& arg = args[i];
            if (flags.batch && i && (arg=="--ports" || arg=="--noise" || arg=="--bias")) {
                if (snapshot) throw Error("E_OPTION", "--snapshot cannot select an analysis.");
                // The remainder of this row belongs to a single command.
                // Bind and record the same frozen inputs as an ordinary run.
                analysis.assign(args.begin()+i,args.end());
                break;
            }
            if (flags.batch && i && (arg=="--ask" || arg=="--experiment")) {
                if (i+1 == args.size() || args[i+1].empty())
                    throw Error("E_OPTION",arg+" requires a value in this case.");
                if (arg=="--ask") input.asks.push_back(args[++i]);
                else {
                    if (selected) throw Error("E_OPTION","Choose one experiment per case.");
                    input.experiment = args[++i];
                    selected = true;
                }
            } else if (flags.batch && i && flags.inspect && !flags.experiment_only &&
                       !arg.starts_with("--") && arg.find('=') == string::npos && item.empty()) {
                if (arg.empty()) throw Error("E_NAME","Expected a nonempty item name.");
                item = arg;
            } else input.argument(arg);
        }
        replacing = false;
        RunRecord captured;
        if (snapshot) {
            // Another process can join a study only with the identical frozen
            // source tree. Load the first binding without duplicating the solve.
            // A bad edit can still capture a usable tree. Report both outcomes.
            if (flags.gradients || flags.inspect)
                throw Error("E_OPTION","--snapshot requires a simulation stream.");
            if (!flags.osdi.empty() && flags.module.empty())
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
                      << (flags.osdi.empty() ? "" : ",\"osdi\":" + flags.module)
                      << ",\"inputs\":" << sources << "}" << issue << "}\n";
            return true;
        }
        if (flags.recording()) captured.observe(input);
        BoundCase data(input,session,flags.wrt);
        Circuit& full = data.circuit();
        if (full.opt.analysis == Analysis::DC && full.queries.size() > 1000000u / full.sweep.count)
            throw Error("E_RANGE", ".dc exceeds one million measurements. Reduce the probes or point count.");
        if (full.opt.analysis == Analysis::DC && (flags.gradients || flags.specialized()))
            throw Error("E_OPTION", ".dc uses the general solver without sensitivity.");
        if (full.opt.analysis != Analysis::Tran && (!flags.trace.empty() || flags.strategy == Strategy::Fold))
            throw Error("E_OPTION", "--trace and --fold require a transient analysis.");
        if (full.opt.bdf && (flags.gradients || flags.specialized() || flags.profiling))
            throw Error("E_OPTION", "method=bdf requires a direct transient run without sensitivity, "
                        "profiling or a specialized solver. Use tran.method=auto for these workflows.");
        if (flags.profiling && (full.opt.analysis != Analysis::Tran || has_line(full)))
            throw Error("E_OPTION","--profile requires a transient analysis without transmission lines.");
        Request request = bind_request(flags,data);
        TransientProfile profile;
        if (flags.profiling) request.profile = &profile;
        data.prepare_models();
        if (flags.record) record = captured.encode(input,data,request,flags.module,flags.race_names,analysis);
        if (flags.inputs_only)
            record = "{\"schema\":\"mirch.inputs.v1\",\"inputs\":" + captured.inputs() + "}";
        if (!analysis.empty()) {
            const string& command = analysis.front();
            if (flags.inspect || flags.gradients || flags.profiling || flags.explain ||
                (flags.strategy!=Strategy::Auto && !(flags.strategy==Strategy::Generic && command=="--ports")))
                throw Error("E_OPTION",command+" requires a simulation stream. Only ports supports --generic.");
            if (command!="--noise" && !input.asks.empty())
                throw Error("E_OPTION",command+" cannot take --ask measurements.");
            string prefix = "\"case\":" + json(id) + ",";
            if (!record.empty()) prefix += "\"record\":" + record + ",";
            if (command=="--noise") {
                try {
                    return stream_noise(data,analysis,solving,prefix+R"("solve":"ok","analysis":"noise",)");
                } catch (const Error& e) {
                    // Several request checks live in the electrical API.
                    if (e.code=="E_NOISE" || e.code=="E_NOISE_INPUT" || e.code=="E_NOISE_FREQ" ||
                        e.code=="E_NOISE_PROBE" || e.code=="E_NOISE_LAG" || e.code=="E_NOISE_MODEL" ||
                        e.code=="E_NOISE_UNSUPPORTED") solving = false;
                    throw;
                }
            }
            prefix += R"("status":"ok",)";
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
                inspect(full, std::cout, data.design(), record, {}, flags.experiment_only);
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
        solving = true;
        if (full.opt.analysis == Analysis::DC) {
            Stats stats;
            auto series = dc_sweep(full,stats);
            const double elapsed = std::chrono::duration<double>(Clock::now()-start).count();
            if (flags.explain)
                std::cerr << "Each .dc point starts from the previous bias when determined. "
                          << "Refine and reverse the grid to check branch selection.\n";
            return report_sweep(full,series,stats,elapsed,id,session ? session->mode() : "fresh",
                                record,flags.human);
        }
        if (flags.gradients) {
            Sensitivity grad;
            const auto* links = data.typed() ? &data.design()->links : nullptr;
            const auto* edit = flags.wrt.empty() ? nullptr : &data.design()->edit;
            if (!session || flags.strategy == Strategy::Feed ||
                !session->measure_sensitivity(full, grad, flags.geometry, links, edit, flags.delvto))
                grad = sensitivity(full, flags.strategy == Strategy::Feed, flags.geometry, links, edit, flags.delvto);
            complete_gradients(full, grad);
            if (flags.explain) {
                RunStats work;
                static_cast<Stats&>(work) = grad.forward;
                explain(full, work, flags, std::cerr);
                std::cerr << grad.reverse.solves << " reverse solves. ";
                if (grad.edit.name.empty()) std::cerr << "Derivatives hold other physical fields fixed.\n";
                else std::cerr << "Following the checked override of " << grad.edit.name << ".\n";
            }
            return report_gradients(full, grad, id, flags.human, false, flags.geometry,
                                    session ? session->mode() : "");
        }
        Circuit compact;
        Circuit& c = flags.strategy == Strategy::Fold && !has_line(full) && quotient(full, compact) ? compact : full;
        RunStats stats;
        Results results;
        Stability stability;
        request.stability = &stability;
        if (!session || flags.specialized() ||
            !session->measure(c, results, stats, flags.strategy == Strategy::Generic))
            results = simulate(c, request, stats);
        else if (c.opt.analysis == Analysis::AC)
            stability = session->stability(c);
        if (!full.derived.empty()) {
            append_derived(full.derived,c,results);
            if (!stats.measured_by.empty()) stats.measured_by.resize(results.size(),"derived");
        }
        const double elapsed = std::chrono::duration<double>(Clock::now()-start).count();
        if (flags.explain) explain(c,stats,request,std::cerr);
        return report(id, results, c, stats, full.size(), elapsed, session ? session->mode() : "fresh",
                      flags, record, stability, request.profile);
    } catch (const Error& e) {
        return failure(e);
    } catch (const std::exception& e) {
        return failure(Error("E_INTERNAL", e.what()));
    }
}
} // namespace
} // namespace mirch

int main(int argc, char** argv) {
    using namespace mirch;
    std::ios::sync_with_stdio(false);
    std::cout << std::setprecision(17);
    Flags flags;
#ifdef MIRCH_OSDI
    // Only the public executable uses the module pinned by tools/models.py.
    // Verify it on first use, before dlopen, even without --record. Resolve
    // against the running image, never argv[0], a deck or the caller's cwd.
    set_default_cmg([&flags] {
        std::error_code ec;
        auto exe = std::filesystem::read_symlink("/proc/self/exe",ec);
        if (ec || exe.filename() != "mirch") return;
        flags.module = load_recorded_module(
            exe.parent_path() / "models/ng/bsimcmg.osdi",
            "e4f510cc290b127e0ee7b8ed2b55106bc74d163cceb729f7854d6ac623b7540b");
    });
    // A packaged launcher can bind its trusted library before *any*
    // command without injecting extra arguments into that command's
    // grammar. Compare starts a separate solver, so forward that binding.
    if (argc >= 3 && string(argv[1]) == "--osdi") {
        const string library = argv[2];
        if (library.empty()) {
            std::cerr << "E_OPTION Expected a trusted file path after --osdi.\n";
            return 2;
        }
        argc -= 2;
        argv += 2;
        if (argc > 1 && string(argv[1]) == "compare") return host_command(argc,argv,library);
        // Other commands have independent argument parsers. For normal
        // runs wait until we know if a module fingerprint was requested.
        string cmd = argc > 1 ? argv[1] : "";
        if (cmd.starts_with("--")) cmd.erase(0,2);
        if (cmd == "noise" || cmd == "disturb" || cmd == "skew" || cmd == "fault" ||
            cmd == "tolerance" || cmd == "quantity" || cmd == "version") {
            try { load_osdi(library); }
            catch (const Error& e) { std::cerr << e.code << ' ' << e.what() << '\n'; return 2; }
        } else flags.osdi = library;
    }
#endif
    // Both help spellings reach the command's own parser, without
    // treating a topic as a path or opening a file called "mi".
    if (argc == 3 && (help::option(argv[1]) || help::option(argv[2]))) {
        bool leading = help::option(argv[1]);
        std::string_view name = argv[leading ? 2 : 1];
        if (name.starts_with("--")) name.remove_prefix(2);
        if (auto topic = help::topic(name)) { std::cout << topic; return 0; }
        if (leading) {
            if (name != "ports" && name != "bias" && name != "compare" && name != "pdk" &&
                name != "noise" && name != "disturb" && name != "skew" && name != "fault" &&
                name != "tolerance" && name != "import") {
                std::cerr << "E_OPTION Unknown help topic " << name << ". See mirch --help.\n";
                return 2;
            }
            std::swap(argv[1],argv[2]);
        }
    }
    int start = 1;
    if (argc > 1) {
        string cmd = argv[1];
        if (cmd == "--version") return version_cli(argc-1, argv+1);
        if (cmd == "run") { flags.human = true; start = 2; }
        if (cmd == "sensitivity") { flags.gradients = true; flags.human = true; start = 2; }
        if (cmd == "check") { flags.check = true; start = 2; }
        if (cmd == "inspect") { flags.inspect = true; start = 2; }
        if (cmd == "outline") return outline_cli(argc-1,argv+1);
        if (cmd == "ports") return ports_cli(argc-1,argv+1,flags.osdi);
        if (cmd == "bias") return bias_cli(argc-1,argv+1,flags.osdi);
        if (cmd == "compare" || cmd == "pdk" || cmd == "import") return host_command(argc,argv,{});
        if (cmd == "--quantity") {
            if (argc < 3) { std::cerr << "Expected one or more physical quantities.\n"; return 2; }
            try {
                for (int k=2; k<argc; ++k) {
                    const auto q = mi::parse_quantity(argv[k]);
                    std::cout << "{\"unit\":" << json(mi::unit_name(q.dim))
                              << ",\"value\":" << q.value << "}\n";
                }
            } catch (const Error& e) { std::cerr << e.code << ' ' << e.what() << '\n'; return 2; }
            return std::cout.flush() ? 0 : 1;
        }
        if (cmd == "--noise" || cmd == "noise") return noise_cli(argc-1, argv+1);
        if (cmd == "--disturb" || cmd == "disturb") return disturb_cli(argc-1, argv+1);
        if (cmd == "--skew" || cmd == "skew") return skew_cli(argc-1, argv+1);
        if (cmd == "--fault" || cmd == "fault") return fault_cli(argc-1, argv+1);
        if (cmd == "--tolerance" || cmd == "tolerance") return tolerance_cli(argc-1, argv+1);
    }
    vector<string> args;
    for (int k=start; k<argc; ++k) {
        string arg = argv[k];
        if (arg == "--help" || arg == "-h") {
            std::cout << usage;
            return 0;
        }
        if (flags.input.option(argc,argv,k)) continue;
        if (arg == "--explain") flags.explain = true;
        else if (arg == "--profile") flags.profiling = true;
        else if (arg == "--record") flags.record = true;
        else if (arg == "--record-module") flags.record_module = true;
        else if (arg == "--record-inputs") flags.inputs_only = true;
        else if (arg == "--compact-geometry" && flags.gradients) flags.geometry = true;
        else if (arg == "--delvto" && flags.gradients) flags.delvto = true;
        else if (arg == "--wrt" && flags.gradients && flags.wrt.empty() && k+1 < argc && *argv[k+1])
            flags.wrt = argv[++k];
        else if (arg == "--json" || arg == "--text") {
            flags.explicit_json = arg == "--json";
            flags.human = !flags.explicit_json;
        } else if (arg == "--race" && k+1<argc) flags.race_names.emplace_back(argv[++k]);
        else if (arg == "--reuse") flags.reuse = true;
#ifdef MIRCH_OSDI
        else if (arg == "--osdi" && k+1<argc && flags.osdi.empty()) flags.osdi = argv[++k];
#else
        else if (arg == "--osdi") {
            std::cerr << "E_OPTION --osdi needs model support. "
                      << "Run 'python3 tools/models.py' in the checkout. See docs/models.md.\n";
            return 2;
        }
#endif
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
        else if (arg == "--trace" && flags.trace.empty() && k+1<argc && *argv[k+1])
            flags.trace = argv[++k];
        else if (arg == "--trace-probe" && k+1<argc && *argv[k+1])
            flags.trace_names.emplace_back(argv[++k]);
        else if (arg == "--trace-window" && flags.window_start.empty() &&
                 k+2<argc && *argv[k+1] && *argv[k+2]) {
            flags.window_start = argv[++k];
            flags.window_end = argv[++k];
        }
        else if (arg.starts_with("--")) {
            std::cerr << "E_OPTION Unknown or incomplete option " << arg << ". See mirch --help.\n";
            return 2;
        } else if (flags.inspect && args.size() && flags.item.empty() && arg.find('=')==string::npos) {
            if (arg.empty()) {
                std::cerr << "E_OPTION Expected a nonempty item name.\n";
                return 2;
            }
            flags.item = arg;
        } else args.push_back(arg);
    }
    if (!flags.item.empty()) flags.human = !flags.explicit_json;
    if (flags.inspect && flags.item.empty() && flags.human) {
        std::cerr << "E_OPTION Text inspection requires an item name. Omit --text for the full JSON circuit.\n";
        return 2;
    }
    if (flags.profiling && (flags.strategy != Strategy::Generic || flags.gradients || flags.check || flags.inspect)) {
        std::cerr << "E_OPTION --profile requires a --generic transient solve.\n";
        return 2;
    }
    if (flags.experiment_only && (!flags.inspect || !flags.item.empty())) {
        std::cerr << "E_OPTION --experiment-only requires inspection without an item name.\n";
        return 2;
    }
    if (flags.record_module && !flags.reuse) {
        std::cerr << "E_OPTION --record-module requires --stream --reuse.\n";
        return 2;
    }
    if (flags.inputs_only && (flags.record || flags.gradients || (!flags.item.empty() && flags.human))) {
        std::cerr << "E_OPTION --record-inputs requires run, check, a simulation stream or JSON inspection without --record.\n";
        return 2;
    }
    if (flags.recording()) {
        if ((flags.record && flags.inspect) || flags.gradients) {
            std::cerr << "E_OPTION --record is for run, check and simulation streams.\n";
            return 2;
        }
        flags.human = false;
    }
    if (flags.gradients && (flags.check || flags.inspect || !flags.trace.empty() ||
                            (flags.specialized() && flags.strategy != Strategy::Feed))) {
        std::cerr << "E_OPTION sensitivity supports the general solver and --feed, without --trace.\n";
        return 2;
    }
    if (flags.trace.empty() && (!flags.trace_names.empty() || !flags.window_start.empty())) {
        std::cerr << "E_OPTION --trace-probe and --trace-window require --trace FILE.\n";
        return 2;
    }
    if (!flags.trace.empty() && flags.specialized()) {
        std::cerr << "E_OPTION --trace requires a complete trajectory. Remove the specialized solver option.\n";
        return 2;
    }
    if ((!flags.race_names.empty() && (flags.strategy != Strategy::Logic || flags.check || flags.inspect)) ||
        (flags.check && flags.inspect) || (flags.reuse && !flags.batch) ||
        (!flags.trace.empty() && (flags.specialized() || flags.batch || flags.check || flags.inspect)) ||
        (flags.batch ? flags.human || !args.empty() || flags.check : args.empty())) {
        std::cerr << usage;
        return 2;
    }
#ifdef MIRCH_OSDI
    if (!flags.osdi.empty()) {
        try {
            if (flags.record || flags.record_module) flags.module = load_recorded_module(flags.osdi);
            else load_osdi(flags.osdi);
        }
        catch (const Error& e) { std::cerr << e.code << ' ' << e.what() << '\n'; return 2; }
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
    if (!any) std::cerr << "E_CASE No cases supplied.\n";
    return ok && any && std::cin.eof() ? 0 : 1;
}
