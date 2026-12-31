#include "shooting.hpp"
#include "cli.hpp"
#include "compact_noise.hpp"
#include "analysis_record.hpp"

#include <charconv>
#include <cmath>
#include <iomanip>
#include <iostream>

namespace mirch {
namespace {
constexpr auto usage = R"(mirch pss DECK [NAME=VALUE ...] [--warmup TIME] [--probe NODE] [--wave]
                (--period TIME | --rise NODE LEVEL)
                [--pac SOURCE HZ K | --pnoise DEVICE HZ K [--sample-at TIME]]
                [--phase-noise DEVICE OFFSET K | --crossing-noise DEVICE OFFSET K]
                [--frozen-compact-noise] [--record | --record-inputs]

  mirch pss examples/power/buck.cir --warmup 60u --period 2u --probe out
  mirch pss tests/transient/ring.cir --warmup 1n --rise a .9 --probe a

Use the transient experiment's devices, ICs, tolerances and step limits.
Output JSON gives periodic states in SI. It replaces transient measurements.
Warm up through all PWL knots and SIN delays. PULSE needs whole warmup
periods. Include enough for any pulse in progress at the start of the orbit.
With DC clamps, warm up past the .ic release or .prebias current ramp.
For a free oscillator capture two rising edges after all startup stimuli.
If a corrected trial fails or loses phase, one longer warmup may be tried
within the transient window. warmup_s reports the successful seed time.
--wave includes accepted time and probe voltage pairs for the final cycle.
With --period and --probe, --pac outputs complex gains to HZ + k / T.
--pnoise folds noise sources from HZ + k / T into HZ. Give a device
or @all for all supported thermal, shot and flicker sources.
Use --sample-at TIME for a voltage sampled once each period at that
time, with HZ below half the clock. The default is continuous voltage.
With --rise, --phase-noise projects those sources onto oscillator phase
at a positive offset in Hz. Use --crossing-noise instead for the phase
sampled at the rising threshold. Both assume small perturbations.
For BSIM4 or CMG noise, --frozen-compact-noise assumes instantaneous
stationary spectra modulate the same independent processes along the orbit.
All use -K through K. K can reach 4096 for --pnoise without
--frozen-compact-noise and 32 otherwise. Increase K and refine maxstep
independently.
For --stream, put --pss and the orbit options after the deck and edits.
Set --record on the command line to include the exact analysis arguments.
See docs/shooting.md for restrictions and convergence checks.
)";

void write_orbit(const Circuit& c, const Shooting& p, const Orbit& o, bool wave, const string& prefix) {
    auto& out = std::cout;
    out << std::setprecision(17) << '{' << prefix
        << R"("analysis":"pss","status":"ok","solve":"ok","method":"shooting-sdirk2","mode":)"
        << json(p.phase>=0 ? "autonomous" : "driven")
        << R"(,"period_s":)" << o.period << R"(,"frequency_hz":)" << 1/o.period
        << R"(,"warmup_s":)" << o.warmup << R"(,"iterations":)" << o.iterations
        << R"(,"contracting_power":)" << o.contracting_power
        << R"(,"scaled_residual":)" << o.residual << R"(,"scaled_correction":)" << o.correction
        << R"(,"stats":{"steps":)" << o.stats.steps << R"(,"rejected":)" << o.stats.rejected
        << R"(,"cycle_solver":)" << json(o.matrix_free ? "gmres" : "direct")
        << R"(,"krylov_products":)" << o.krylov_products
        << R"(,"krylov_max_relative_residual":)" << o.krylov_residual
        << R"(,"solves":)" << o.stats.solves << R"(,"orbit_steps":)" << o.steps.size();
    if (o.local_steps) out << R"(,"commutation_steps":)" << o.local_steps;
    if (o.warmup) out << R"(,"warmup_method":)" << json(o.warmup_method);
    if (o.warmup>p.warmup) out << R"(,"initial_warmup_s":)" << p.warmup;
    if (o.pulse_restart) out << R"(,"pulse_restart_s":)" << o.pulse_restart;
    if (o.sine_restart) out << R"(,"sine_restart_s":)" << o.sine_restart;
    if (o.projections) out << R"(,"restart_projections":)" << o.projections;
    if (o.continuations) out << R"(,"continuation_steps":)" << o.continuations;
    if (p.noise) out << R"(,"noise_refinements":)" << o.noise_refinements;
    inspect_prebias(c,out,&o.stats);
    out << R"(},"states":{)";
    for (int i=0; i<c.size(); ++i) {
        if (i) out << ',';
        out << json(c.names[i]) << R"(:{"start":)" << o.start[i] << R"(,"end":)" << o.steps.back().end[i]
            << R"(,"min":)" << o.min[i] << R"(,"max":)" << o.max[i] << R"(,"mean":)" << o.mean[i] << '}';
    }
    out << '}';
    if (p.probe>=0) {
        int i = p.probe;
        out << R"(,"probe":)" << json(c.names[i]) << R"(,"mean_v":)" << o.mean[i]
            << R"(,"ripple_pp_v":)" << o.max[i]-o.min[i];
        if (wave) {
            out << R"(,"wave_s_v":[[0,)" << o.start[i] << ']';
            for (const auto& step : o.steps) out << ",[" << step.time << ',' << step.end[i] << ']';
            out << ']';
        }
    }
    auto bands = [&](const auto& gains) {
        out << R"(,"sidebands":[)";
        for (int j=0; j<int(gains.size()); ++j) {
            int k = j-p.sidebands;
            if (j) out << ',';
            out << R"({"k":)" << k << R"(,"input_hz":)" << p.frequency+(p.noise ? k/o.period : 0)
                << R"(,"output_hz":)" << p.frequency+(p.noise ? 0 : k/o.period)
                << R"(,"re":)" << gains[j].real() << R"(,"im":)" << gains[j].imag() << '}';
        }
        out << ']';
    };
    if (p.noise) {
        const bool phase = p.phase>=0;
        auto power = phase ? R"(,"phase_rad2_per_hz":)" : R"(,"contribution_v2_per_hz":)";
        out << (phase ? R"(,"phase_noise":{"source":)" : R"(,"pnoise":{"source":)")
            << json(p.source<0 ? "@all" : c.devices[p.source].name)
            << (phase ? R"(,"offset_hz":)" : R"(,"frequency_hz":)") << p.frequency
            << power << o.output_psd;
        if (p.sample_at) out << R"(,"sample_at_s":)" << *p.sample_at;
        if (p.frozen_compact) out << R"(,"compact_assumption":"frozen_bias")";
        if (phase) {
            if (p.crossing_noise)
                out << R"(,"method":"crossing_projection","crossing_node":)" << json(c.names[p.phase])
                    << R"(,"level_v":)" << p.level << R"(,"edge_slope_v_per_s":)" << o.edge_slope;
            else out << R"(,"method":"phase_projection")";
            out << R"(,"neutral_left":)" << o.neutral_left
                << R"(,"neutral_right":)" << o.neutral_right
                << R"(,"large_phase_warning":)" << (p.frequency*o.output_psd>=.1 ? "true":"false")
                << R"(,"ssb_per_hz":)" << .5*o.output_psd << R"(,"ssb_dbc_per_hz":)";
            if (o.output_psd>0) out << 10*(std::log10(o.output_psd)-std::log10(2.));
            else out << "null";
        }
        if (!o.gains.empty()) {
            out << R"(,"resistor":)" << json(c.devices[p.source].name) << R"(,"gain_unit":"V/A")";
            bands(o.gains);
        }
        out << R"(,"contributors":[)";
        for (size_t i=0; i<o.contributors.size(); ++i) {
            const auto& source = o.contributors[i];
            if (i) out << ',';
            out << R"({"name":)" << json(source.name) << R"(,"law":)" << json(source.law)
                << power << source.psd << R"(,"unit":)" << json(phase ? "rad/sqrt(Hz)" : "V/sqrt(Hz)");
            if (source.compact) out << R"(,"spectrum":"frozen_bias")";
            if (source.exponent) out << R"(,"frequency_exponent":)" << source.exponent;
            bands(source.amplitudes);
            out << '}';
        }
        out << "]}";
    } else if (p.source>=0) {
        const auto& d = c.devices[p.source];
        out << R"(,"pac":{"source":)" << json(d.name) << R"(,"frequency_hz":)" << p.frequency
            << R"(,"gain_unit":)" << json(d.kind==Kind::V ? "V/V" : "V/A");
        bands(o.gains);
        out << '}';
    }
    out << "}\n";
}

// Capture raw spellings for the record. Resolve names and quantities
// against this row's native or checked binding, including all edits.
struct PssOptions {
    string period, warmup, phase, level, probe, source, frequency, sample_at;
    bool wave = false, noise = false, phase_noise = false, crossing_noise = false;
    bool frozen_compact = false;
    int sidebands = 0;

    bool option(const string& arg, auto take) {
        auto next = [&]() {
            string word = take();
            if (word.empty() || word.starts_with("--"))
                throw Error("E_OPTION","Missing operand for " + arg + ". See mirch pss --help.");
            return word;
        };
        if (arg=="--period" && period.empty()) period = next();
        else if (arg=="--frozen-compact-noise" && !frozen_compact) frozen_compact = true;
        else if (arg=="--sample-at" && sample_at.empty()) sample_at = next();
        else if (arg=="--warmup" && warmup.empty()) warmup = next();
        else if (arg=="--rise" && phase.empty()) {
            phase = next();
            level = next();
        } else if (arg=="--probe" && probe.empty()) probe = next();
        else if ((arg=="--pac" || arg=="--pnoise" || arg=="--phase-noise" ||
                  arg=="--crossing-noise") && source.empty()) {
            crossing_noise = arg=="--crossing-noise";
            phase_noise = crossing_noise || arg=="--phase-noise";
            noise = phase_noise || arg=="--pnoise";
            source = next();
            frequency = next();
            string count = next();
            auto end = count.data()+count.size();
            auto parsed = std::from_chars(count.data(),end,sidebands);
            if (parsed.ec!=std::errc{} || parsed.ptr!=end)
                throw Error("E_OPTION","Expected an integer sideband count for " + arg + ".");
        } else if (arg=="--wave" && !wave) wave = true;
        else if (arg.starts_with("--"))
            throw Error("E_OPTION","Unknown or repeated PSS option " + arg + ". See mirch pss --help.");
        else return false;
        return true;
    }

    void run(BoundCase& data, bool& solving, const string& prefix) const {
        if (period.empty() == phase.empty())
            throw Error("E_OPTION","Specify either --period or --rise. See mirch pss --help.");
        if (wave && probe.empty()) throw Error("E_OPTION","--wave requires --probe NODE.");
        if (phase_noise && phase.empty())
            throw Error("E_OPTION","Oscillator noise requires --rise NODE LEVEL.");
        if (!source.empty() && !phase_noise && (period.empty() || probe.empty()))
            throw Error("E_OPTION","--pac and --pnoise require --period and --probe NODE.");
        if (frozen_compact && !noise)
            throw Error("E_OPTION","--frozen-compact-noise requires a periodic noise analysis.");
        Shooting p;
        p.frozen_compact = frozen_compact;
        if (!sample_at.empty()) {
            if (!noise || phase_noise) throw Error("E_OPTION","--sample-at requires --pnoise.");
            p.sample_at = data.quantity(sample_at,mi::time_dim,"sample time");
        }
        if (!source.empty()) {
            if (!noise || source!="@all") p.source = data.device(source);
            p.frequency = data.quantity(frequency,mi::frequency_dim,"frequency");
            p.noise = noise;
            p.crossing_noise = crossing_noise;
            p.sidebands = sidebands;
        }
        if (!warmup.empty()) p.warmup = data.quantity(warmup,mi::time_dim,"warmup");
        if (!period.empty()) p.period = data.quantity(period,mi::time_dim,"period");
        auto node = [&](const string& name) {
            int i = data.node(name);
            if (i<0) throw Error("E_NODE","Select a non-ground node.");
            return i;
        };
        if (!phase.empty()) {
            p.phase = node(phase);
            p.level = data.quantity(level,mi::voltage_dim,"phase level");
        }
        if (!probe.empty()) p.probe = node(probe);
        solving = true;
        const Circuit* circuit = &data.circuit();
#ifdef MIRCH_BSIM4
        // All stages, including warmup, must see the noise topology. Keep
        // the extra contacts and their row numbers local to this request.
        auto bound = p.frozen_compact ? rebind_bsim_noise(*circuit,{},{&p.probe,&p.phase})
                                      : std::nullopt;
        if (bound) circuit = &bound->first;
#endif
        auto o = shoot(*circuit,p);
        write_orbit(*circuit,p,o,wave,prefix);
    }
};
} // namespace

void stream_pss(BoundCase& data, const vector<string>& args, bool& solving, const string& prefix) {
    PssOptions options;
    for (size_t i=1; i<args.size(); ++i) {
        auto next = [&]() { return ++i<args.size() ? args[i] : string{}; };
        if (!options.option(args[i],next))
            throw Error("E_OPTION","Unexpected PSS argument " + args[i] + ". Place edits before --pss.");
    }
    options.run(data,solving,prefix);
}

int shooting_cli(int argc, char** argv, string& module) {
    AnalysisRecord record(module,"--pss");
    bool solving = false;
    try {
        CliInput input;
        PssOptions options;
        for (int i=1; i<argc; ++i) {
            string arg = argv[i];
            if (arg == "--help" || arg == "-h") { std::cout << usage; return 0; }
            if (arg == "--json" || record.option(arg) || input.option(argc,argv,i)) continue;
            int start = i;
            auto next = [&]() { return ++i<argc ? string(argv[i]) : string{}; };
            if (options.option(arg,next))
                record.analysis.insert(record.analysis.end(),argv+start,argv+i+1);
            else input.argument(arg);
        }
        if (!input.asks.empty())
            throw Error("E_OPTION","PSS replaces transient measurements. Use --probe instead of --ask.");
        record.prepare(input);
        BoundCase data(input);
        data.prepare_models();
        record.bind(input,data);
        options.run(data,solving,record.prefix);
        return std::cout.flush() ? 0 : 1;
    } catch (const Error& e) {
        cli_error(e,true,solving,record.prefix + R"("analysis":"pss",)");
        return solving ? 1 : 2;
    } catch (const std::exception& e) {
        cli_error(Error("E_INTERNAL",e.what()),true,solving,record.prefix + R"("analysis":"pss",)");
        return 1;
    }
}
} // namespace mirch
