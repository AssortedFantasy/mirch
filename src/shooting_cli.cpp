#include "shooting.hpp"
#include "cli.hpp"
#include "cli_input.hpp"

#include <charconv>
#include <iomanip>
#include <iostream>

namespace mirch {
namespace {
constexpr auto usage = R"(mirch pss DECK [NAME=VALUE ...] [--warmup TIME] [--probe NODE] [--wave]
                (--period TIME | --rise NODE LEVEL)
                [--pac SOURCE HZ K | --pnoise RESISTOR HZ K]

  mirch pss examples/power/buck.cir --warmup 60u --period 2u --probe out
  mirch pss tests/transient/ring.cir --warmup 1n --rise a .9 --probe a

Use the transient experiment's devices, ICs, tolerances and step limits.
Output JSON gives periodic states in SI. It replaces transient measurements.
For a driven circuit warm up for whole periods through the last PWL knot.
For a free oscillator capture two rising edges after the last kick.
--wave includes accepted time and probe voltage pairs for the final cycle.
With --period and --probe, --pac outputs complex gains to HZ + k / T.
--pnoise folds just the named resistor from HZ + k / T into HZ.
Both use -K through K. Increase K and refine maxstep independently.
See docs/shooting.md for restrictions and convergence checks.
)";

void write_orbit(const Circuit& c, const Shooting& p, const Orbit& o, bool wave) {
    auto& out = std::cout;
    out << std::setprecision(17) << R"({"solve":"ok","method":"shooting-sdirk2","mode":)"
        << json(p.phase>=0 ? "autonomous" : "driven")
        << R"(,"period_s":)" << o.period << R"(,"frequency_hz":)" << 1/o.period
        << R"(,"warmup_s":)" << p.warmup << R"(,"iterations":)" << o.iterations
        << R"(,"contracting_power":)" << o.contracting_power
        << R"(,"scaled_residual":)" << o.residual << R"(,"scaled_correction":)" << o.correction
        << R"(,"stats":{"steps":)" << o.stats.steps << R"(,"rejected":)" << o.stats.rejected
        << R"(,"solves":)" << o.stats.solves << R"(,"orbit_steps":)" << o.steps.size()
        << R"(},"states":{)";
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
    if (p.source>=0) {
        const auto& d = c.devices[p.source];
        out << (p.noise ? R"(,"pnoise":{"resistor":)" : R"(,"pac":{"source":)") << json(d.name)
            << R"(,"frequency_hz":)" << p.frequency
            << R"(,"gain_unit":)" << json(d.kind==Kind::V ? "V/V" : "V/A");
        if (p.noise) out << R"(,"contribution_v2_per_hz":)" << o.output_psd;
        out << R"(,"sidebands":[)";
        for (int j=0; j<int(o.gains.size()); ++j) {
            int k = j-p.sidebands;
            if (j) out << ',';
            out << R"({"k":)" << k << R"(,"input_hz":)" << p.frequency+(p.noise ? k/o.period : 0)
                << R"(,"output_hz":)" << p.frequency+(p.noise ? 0 : k/o.period)
                << R"(,"re":)" << o.gains[j].real() << R"(,"im":)" << o.gains[j].imag() << '}';
        }
        out << "]}";
    }
    out << "}\n";
}
} // namespace

int shooting_cli(int argc, char** argv) {
    bool solving = false;
    try {
        CliInput input;
        string period, warmup, phase, level, probe, source, frequency;
        Shooting p;
        bool wave = false;
        for (int i=1; i<argc; ++i) {
            string arg = argv[i];
            if (arg == "--help" || arg == "-h") { std::cout << usage; return 0; }
            if (arg == "--json") continue;
            if (arg == "--period" && period.empty() && i+1<argc) period = argv[++i];
            else if (arg == "--warmup" && warmup.empty() && i+1<argc) warmup = argv[++i];
            else if (arg == "--rise" && phase.empty() && i+2<argc) {
                phase = argv[++i];
                level = argv[++i];
            } else if (arg == "--probe" && probe.empty() && i+1<argc) probe = argv[++i];
            else if ((arg=="--pac" || arg=="--pnoise") && source.empty() && i+3<argc) {
                p.noise = arg=="--pnoise";
                source = argv[++i];
                frequency = argv[++i];
                std::string_view count = argv[++i];
                auto end = count.data()+count.size();
                auto parsed = std::from_chars(count.data(),end,p.sidebands);
                if (source.empty() || parsed.ec!=std::errc{} || parsed.ptr!=end)
                    throw Error("E_OPTION","Expected a device, frequency and integer sideband count.");
            }
            else if (arg == "--wave") wave = true;
            else if (input.option(argc,argv,i)) continue;
            else if (arg.starts_with("--")) throw Error("E_OPTION","Unknown, repeated or incomplete " + arg);
            else input.argument(arg);
        }
        if (period.empty() == phase.empty() || !input.asks.empty() || (wave && probe.empty()))
            throw Error("E_OPTION","Specify --period or --rise. Use --probe for orbit output. See mirch pss --help.");
        input.load_modules();
        BoundCase data(input);
        if (!source.empty()) {
            p.source = data.device(source);
            p.frequency = data.quantity(frequency,mi::frequency_dim,"frequency");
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
        data.prepare_models();
        solving = true;
        auto o = shoot(data.circuit(),p);
        write_orbit(data.circuit(),p,o,wave);
        return std::cout.flush() ? 0 : 1;
    } catch (const Error& e) {
        std::cout << R"({"solve":")" << (solving ? "failed" : "not_run")
                  << R"(","error":)" << json_error(e) << "}\n";
        return solving ? 1 : 2;
    } catch (const std::exception& e) {
        std::cerr << "E_INTERNAL " << e.what() << '\n';
        return 1;
    }
}
} // namespace mirch
