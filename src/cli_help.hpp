#pragma once

#include <ostream>
#include <string>
#include <string_view>

namespace mirch::help {

inline constexpr auto overview = R"(Mirch   circuit simulation from a file or stdin

  mirch run DECK [NAME=VALUE ...] [--ask 'MEASUREMENT'] [--json] [--explain]
  mirch check DECK [NAME=VALUE ...] [--json]
  mirch outline FILE.mi [--json]
  mirch inspect DECK [ITEM] [NAME=VALUE ...] [--json]
  mirch import DECK [--json | --emit JOB] [--strip-control] [--follow-includes]

Try a circuit       mirch --help mi          checked units and components
                    mirch --help native      SPICE-style input
Ask another question
  bias              operating point and terminal currents
  sensitivity       how an edit affects a measurement
  compare           compare designs under refinement
  step              run SPICE .step parameter and temperature cases
  plot              explore saved traces and sweeps in an offline HTML file
  ports             scattering matrices, Touchstone input and export
  channel           fit a passive Touchstone subcircuit for transient use
  spef              inspect wiring, emit an RC network or stitch it into a deck
  stb               loop gain and stability margins
  pss               periodic steady state
  noise             spectra and differences between timed samples
  fault, tolerance  resistor faults and ranges
  disturb, skew     voltage excursions and launch timing
  pdk               prepare a process or a cell library

For scripts, mirch DECK runs a case as JSON. Use --stream for repeated edits.
Use --experiment NAME to select a checked fixture. Use - for stdin.
--threads N limits compact-model evaluation including the caller (MIRCH_THREADS).
Shared options can precede or follow the command, e.g. mirch --mi run -.
Use ./run for a file named run. Use ./ for names beginning with a dash.
See mirch COMMAND --help, mirch --help stream, or mirch --help methods.
Use mirch --version --json to check the executable and model support.
Use mirch --quantity 1nF 5us for checked quantities as JSON lines.
)";

inline constexpr auto methods = R"(Only one solver preference can be requested.
  --generic    use the general numerical path for transient, AC and ports
  --stage-charge  integrate grounded voltage-source charge with both SDIRK stages
  --fold       combine eligible synchronized copies before integration
  --feed       use directed inverter trajectories
  --logic      use local transistor switching trajectories
  --memory     integrate charge on MOS storage nodes
  --extract    reduce a passive network
Unsupported structures can fall back. Use --explain to see the method.
Auto can select BDF for driven CMOS circuits. There is no minimum MOS count.
Pin tran.method=bdf, tran.method=trap or tran.method=sdirk2 after a transient
deck to force that integrator. Restore dispatch with tran.method=auto.
tran.maxstep=1p caps step duration. tran.maxsteps=10000 caps accepted steps.
--profile selects the general path and reports wall time and trial counts.
--newton-log adds rejected trials and their recovery to stderr. Implies --profile.
With --logic, --race first,second refines two named crossing measurements.
)";

inline constexpr auto checked = R"(A first .mi circuit

How long does a discharged 1 nF capacitor take to reach half a volt?

mirch run --mi - <<'MI'
net in, out
drive = V(in, 0, 1V)
feed = R(in, out, 1kOhm)
store = C(out, 0, 1nF)
step = tran(stop=5us, start=discharged)
half = crossings(step.v(out), rising=500mV).first
MI

Expect about 693 ns. Add feed.value=2kOhm after the lone dash to double it.
A file ending in .mi selects checked input automatically. Add another probe
with --ask 'ready = settled(step.v(out), lower=900mV)'.
See docs/language.md for reusable components and named experiments.
)";

inline constexpr auto native = R"(A first SPICE-style circuit

mirch run - <<'CIR'
V1 in 0 1
R1 in out 1k
C1 out 0 1n ic=0
.tran to=5u init=given
.measure half v(out) rise=1 level=.5
.end
CIR

Expect about 693 ns. Add R1.r=2k after the lone dash to double it.
Line one is part of the circuit. Use --legacy for a SPICE title.
On stdin, use absolute paths in .include and .lib.
Use --seed N for repeatable statistical samples. --sampling native (default)
holds named draws. --sampling ngspice47 draws at each use of a .param
containing a distribution. An alias captures one draw in its own scope.
For ngspice syntax, start with mirch import DECK to see what translates.
Add --ask 'i(V1) at=1u' --ask 'v(out) at=1u' to sample current and voltage.
The probe text names each answer. To pick a name, use --ask 'load v(out) at=1u'.
For DC gain and port resistances use .tf v(out) V1 instead of .tran and
.measure. Replace C1 with R2 out 0 3k to get 0.75, 4 kOhm and 750 Ohm.
On a 1 kHz transient, .four 1k v(out) measures harmonics and THD in the last cycle.
For a DC sweep, omit ic=0 and replace the analysis and measurement with
.dc V1 0 1 0.1 and .measure sample v(out) on separate lines.
For an AC sweep, omit ic=0, add ac 1 to V1 and use .ac dec 20 1k 1Meg
and .measure gain v(out) mag. For a single result from that sweep try
.meas ac gain1k find vdb(out) at=1k or .meas ac pole when vdb(out)=-3 fall=1.
Use vp(out) for phase in degrees. A dec or oct sweep stops at the last grid
point at or below STOP. Use lin with at least two points to include both ends.
Override a parameter as load=2k or a device field as R1.r=2k, not R1=2k.
See docs/native.md for devices, initial conditions and measurements.
)";

inline constexpr auto stream = R"(mirch --stream [--reuse [--record-module]] [--record | --record-inputs] [--ask 'MEASUREMENT']

Use --threads N at startup to override MIRCH_THREADS for the whole stream.
Each input line gives CASE DECK [NAME=VALUE ...] [--ask "MEASUREMENT"].
A named path reads the live file. With --reuse, - keeps the last frozen
sources. Every row starts from the original parameters.

mirch --stream --reuse --experiment charge <<'CASES'
base examples/filter.mi
slow - dut.c=2nF
again -
CASES

Read one JSON reply per line. Check solve first, then each result status.
Use --seed N and --sampling native|ngspice47 before the analysis selector.
Changing either rebinds the captured sources under --reuse.
An incomplete measurement can coexist with a successful solve. After EOF
the exit code is nonzero if any request failed or was incomplete.
After the edits, append --bias [DEVICE], --ports --port POS,NEG,Z ...
or --noise --input SOURCE ... for that row. Use --sensitivity [--wrt NAME]
[--compact-geometry | --no-compact-geometry] [--delvto] for derivatives.
Other row selectors include --stb, --pss, --ac dec|oct|lin N START STOP
and --dc SOURCE START STOP STEP. Use one selector per row, after edits.
With --reuse, send CASE - --snapshot to identify the frozen sources or
CASE DECK --step-plan to expand .step. See mirch COMMAND --help for options.

Use --stream --inspect to check each edit and read the resulting circuit
without solving. See docs/stream.md for quoting, records and the Python client.
)";

inline constexpr auto run = R"(mirch run DECK [NAME=VALUE ...] [--experiment NAME] [--ask 'MEASUREMENT' ...]
               [--json | --text] [--explain] [--record | --record-inputs]

  mirch run examples/filter.mi --experiment charge dut.c=2nF
  mirch run examples/filter.mi --experiment charge --ask 'v = at(step.v(out), 1us)'
  mirch run examples/cell/chain.cir C6.c=40f --explain

Use - for stdin and --mi for checked input without a .mi suffix.
--record includes build, sources and observations. --record-inputs gives
just the source fingerprints. --trace FILE writes SPICE binary (.raw),
NumPy (.npy) or CSV (other names) to a new file. Tracing can change the
solution method. Compare with --generic on both runs.
Use --trace-window START END and repeat --trace-probe NAME to save only
the raw signals behind named measurements, on accepted samples in that interval.
For extracted RC probes, --trace-points N samples the continuous solution
on an evenly spaced grid including both endpoints. See docs/trace.md.
On a single-frequency AC deck, --ac dec|oct|lin N START STOP requests
a frequency grid. In a stream, append this option at the end of the row.
Use --generic --profile for transient timing and retries without transmission lines.
Use --version --json to check model support. See docs/models.md for
python3 tools/models.py setup, --fetch for downloads and offline alternatives.
Repeat --osdi TRUSTED_MODULE to select process modules for this run.
--threads N overrides MIRCH_THREADS. Use 1 for serial compact-model evaluation.
See mirch --help methods for experimental solver controls.
)";

inline constexpr auto check = R"(mirch check DECK [NAME=VALUE ...] [--experiment NAME] [--json] [--record | --record-inputs]

Check the selected binding without solving. A successful check is silent
unless you request --json or a record. Check each experiment separately.

  mirch check examples/filter.mi --experiment charge dut.c=2nF
)";

inline constexpr auto outline = R"(mirch outline FILE.mi [--json]

List experiments, observations, component signatures and direct imports
without opening any libraries. Use - for stdin. This parses the root only.
Use check or inspect with --experiment NAME to bind an actual circuit.

  mirch outline examples/filter.mi
  mirch outline examples/filter.mi --json
)";

inline constexpr auto inspect = R"(mirch inspect DECK [ITEM] [NAME=VALUE ...] [--experiment NAME] [--json]

Inspect a node, device, measurement or checked binding. Add --json to
select the item from the JSON description. Omit ITEM for the full JSON.
Use --record-inputs with JSON inspection for source fingerprints.
Use --experiment-only for settings, observations, imports and DC voltages.

  mirch inspect examples/cell/chain.cir C6
  mirch inspect examples/filter.mi dut.store --experiment charge dut.c=3nF --json
  mirch inspect examples/filter.mi --experiment charge --record-inputs
)";

inline constexpr auto sensitivity = R"(mirch sensitivity DECK [NAME=VALUE ...] [--experiment NAME] [--wrt NAME]
                       [--compact-geometry | --no-compact-geometry] [--delvto] [--json]

Use --wrt NAME for one checked edit or device.field.
Use --delvto for signed per-instance MOS threshold shifts in volts.
Include compact MOS geometry by default where differentiable.
Use --compact-geometry to require it or --no-compact-geometry to omit it.
Check changes near a threshold or model boundary with finite edits.
  mirch sensitivity bench/noise/divider.cir --wrt R1.r --json
See docs/sensitivity.md for supported measurements and checks.
)";

inline bool option(std::string_view arg) { return arg == "--help" || arg == "-h"; }

// Keep the command the reader used, including a checkout's relative path.
// Quote it as a single shell word. Never echo terminal controls from argv.
inline std::string shell_command(std::string_view program) {
    if (program.empty()) return "mirch";
    for (unsigned char ch : program)
        if (ch < 32 || ch == 127) return "mirch";
    if (program.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_./-")
        == program.npos) return std::string(program);
    std::string word = "'";
    for (char ch : program) {
        if (ch == '\'') word += "'\\''";
        else word += ch;
    }
    return word + "'";
}

inline void print(std::ostream& out, std::string_view page, std::string_view program) {
    const auto command = shell_command(program);
    constexpr std::string_view name = "mirch ";
    for (auto at = page.find(name); at != page.npos; at = page.find(name)) {
        out << page.substr(0,at) << command << ' ';
        page.remove_prefix(at+name.size());
    }
    out << page;
}

inline const char* topic(std::string_view name) {
    if (name == "version") return "mirch --version [--json]\nShow build and model support. Try mirch --version --json.\n";
    if (name == "quantity") return "mirch --quantity VALUE ...\nParse checked units. Try mirch --quantity 1nF 5us for one SI JSON object per value.\n";
    if (name == "mi") return checked;
    if (name == "native") return native;
    if (name == "stream" || name == "batch") return stream;
    if (name == "methods") return methods;
    if (name == "run") return run;
    if (name == "check") return check;
    if (name == "inspect") return inspect;
    if (name == "outline") return outline;
    if (name == "sensitivity") return sensitivity;
    return nullptr;
}

} // namespace mirch::help
