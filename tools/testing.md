# Focused checks

Choose the smallest check that can falsify the change. Run `make check` for
integration. Both paths build with GNU Make. Unit tests use thin archives on Linux and regular
archives on macOS. The focused runner uses Python 3.10+ with no extra packages.

```sh
python3 tools/test.py --list
python3 tools/test.py unit/feed
python3 tools/test.py smoke/alias
python3 tools/test.py feed gradients/digital
python3 tools/test.py --time tests/logic/session.py
```

An exact ID or driver path runs one check. A component such as `feed` selects
its unit and CLI checks. `smoke` runs all groups in `tests/check.py` together.
The runner deduplicates selections and asks Make for the required binaries
once, using up to four build jobs by default. Override with `-j N`.
Each selected check runs again, even after a pass.

Success is silent. On failure the runner stops launching checks, waits for
active drivers and reports the first failure in plan order with a replay
command. Each failed driver keeps its own complete log in `out/tests/`.
Use `--time` for elapsed seconds per command and `--plan` to inspect the
commands without building or running them.

## Check documentation

Run `python3 tools/guide.py check` for local links, heading targets and
reachability from README or AGENTS. It checks tracked Markdown outside
GitHub templates and includes new pages under `docs/`. It also checks
the documentation and research indexes, source subdirectories, public
Python modules and diagnostic codes. See [the guide tests](test_guide.py).

Run `python3 tools/test.py help` for command help and executable examples.
Use [case histories](../docs/history.md#case-histories) for long regression
accounts. Preserve links to moved sections and check them in context.

## Before a release

The [electrical checks](../bench/qualification/README.md) run on each
installed wheel and archive. The [historical replays](../bench/qualification/replay.md)
and [paired corpus comparison](../bench/corpus/README.md) run separately.
Compare design decisions [across CPUs](../docs/platforms.md) before
[publishing the tested bytes](../packaging/maintainers.md).

## Parallel CLI checks

```sh
python3 tools/test.py --test-jobs 2 smoke cli/python cli/study
make -j4 cli
make -j4 check CLI_JOBS=1
```

Focused checks run serially by default. `--test-jobs N` overlaps smoke and
CLI drivers after the build. Unit tests, tools and benchmarks still run
individually in the focused runner. Keep each CLI driver's writable
fixtures in a private temporary directory.

`make cli` and the CLI portion of `make check` use the numeric Make `-j`
limit, or one worker without a number. Both paths cap CLI workers at four
and the available CPUs. Other Make recipes can run alongside these workers.
Set `CLI_JOBS=1` on memory-limited machines or to isolate timing failures.
Make uses `--no-build` because it has just built the executable. Replays
with that option reuse the existing binary. For checks selected with
`--changed` or `--since`, omit `--no-build`. The runner consults Make
whenever those checks require a binary.

On a shared Linux host at `cbc5735` with this runner and a prebuilt core,
`taskset -c 12-15 make -s -o out/mirch -j4 cli` took 20.96 s (median of
three) versus 49.25 s with `-j1` (one run). These timings include process
startup and both benchmarks and exclude compilation. The plan matched all
65 original smoke and CLI commands. All 12 RC measurement groups matched
the original serial run. Starting the two drivers that test timeouts first
took 20.87 s (median of three), too close to justify reordering.
In another four-worker run the sum of process RSS sampled every 25 ms
peaked at 244 MiB. Sampling may miss short peaks and count shared pages
multiple times.

## Select from edits

```sh
python3 tools/test.py --plan --changed
python3 tools/test.py --changed
python3 tools/test.py --since HEAD^
```

A new fork or shallow checkout may have only one commit. Use `--changed`
or explicit check IDs if `HEAD^` is unavailable.

`--changed` compares the working tree with HEAD, including staged changes
and new, unignored files. `--since REV` changes the baseline. For example,
editing `tests/logic/session.py` selects `cli/logic/session`. Editing
`src/feed.cpp` selects `unit/feed`, `cli/feed`, `bench/cell` and
`gradients/digital`. These are first-pass heuristics. Inspect the plan and
add explicit IDs for other consumers. Both modes check file metadata
after building and testing and report concurrent edits as failures.

Inspect these relationships before running the checks.

```sh
python3 tools/test.py --why src/ac_sensitivity.cpp
python3 tools/test.py --covers cli/gradients/ac
python3 tools/test.py --unmapped
python3 tools/test.py --changed --partial unit/compiler
```

`--why` expands the selectors for a repository-relative path. `--covers`
lists paths associated with an exact check ID. `--unmapped` lists paths
that prevent a strict plan, including shared code and optional experiments.
The last two queries consider files present in the Git worktree, including
new, unignored files. These associations describe likely consumers. They
do not measure code coverage.

`--partial` keeps useful checks and explicit IDs when some paths require
broader verification. Use it with `--changed` or `--since REV`, optionally
with `--plan`. It reports unresolved paths and exits **2** if any remain
after a successful run or plan. A failed check still exits **1**. If
nothing can be selected, the runner refuses to proceed. With a complete
selection the usual success status is **0**.

A shared header such as `src/circuit.hpp`, a deletion, or an unmapped file
stops automatic selection with a suggested broader check. Run affected
optional suites separately, including `make check-bsim4` or `make check-osdi`
when relevant.

## Apple Silicon

For the core on macOS 15, install GNU Make 4 and GCC 15 with
`brew install make gcc@15`. Use `gmake -sj4 CXX=g++-15` from a clean
checkout. Select the same compiler on subsequent builds. The macOS
job exercises the CLI, records, compiled devices and the two input
languages, including study recovery after an interruption. It uses CommonCrypto for SHA-256 and resolves helper scripts
from the executable path supplied by dyld.

Treat this as experimental. In particular the Apple ABI can give
`long double` only 53 bits of precision. Repeat ill-conditioned solves
on Linux and check small differences independently. The optional
[BSIM4 build](../docs/models.md#apple-silicon) gets a separate offline
relocation check on pushes to main. Use Linux for OSDI and the full suite.

## Development and optimized builds

Use the smaller core build to iterate. It leaves the selected `out/mirch`
and its objects alone, including when optional models are active.

```sh
make -j4 dev out/dev/check-feed
out/dev/check-feed
python3 tests/check.py out/mirch-dev alias
make -j4 dev-unit
```

`make dev` uses `DEVFLAGS` (default `-O1 -g0`) and writes `out/mirch-dev`.
The ordinary build, focused runner and `make check` use `CXXFLAGS` (default
`-O3 -g0`). Both defaults keep function names for profiling and omit the
larger source and variable information. Both enable C++20 and the same warnings.

Use `make -j4 DEBUG=1` for source lines and variable information at the
usual optimization level, or `make -j4 dev DEBUG=1` for easier stepping
at `-O1`. Optimization can still move instructions or eliminate variables.
The flag also applies to test drivers and the optional BSIM4 C build.
Explicit `CXXFLAGS` or `DEVFLAGS` replace the corresponding C++ defaults,
so include `-g` in custom flags when needed. Keep the same setting for
subsequent builds, e.g. `DEBUG=1 python3 tools/test.py smoke/alias`.
Returning to `make -j4` rebuilds the affected objects without debug info.

Rerun `make -j4 check` with default flags before integrating, and use the optimized
binary for timing claims. Run one Make invocation per checkout at a time.
Use `V=1` to see commands or `make -nB out/mirch` to inspect the full recipe.

Make compares the compiler command, executable digest and version, flags,
build rules, source list, model selection and external model inputs.
Reverting a setting is also a change. A linker flag change only relinks.
`out/mirch --version --json` reports the C++ profile and the common compile
settings digest (`compile_sha256`). Record these alongside the executable
`sha256`, model features and exact build command. The compile digest alone
doesn't identify sources, model-specific switches or link settings.

Source files and project headers still use timestamps. For older files
restored over newer ones, changes inside system libraries or hidden compiler
wrapper settings, use `CCACHE= python3 tools/test.py --rebuild smoke/alias`
for a focused check or `make -B check CCACHE=` for the suite.
Run `python3 tools/test_runner.py BuildTest` for small offline regressions
covering altered compilers, flags, missing objects and model inputs.

### Compiler cache

Make uses `ccache` when available on `PATH` for default C++ object builds,
test driver objects and the optional BSIM4 C objects. Builds in different
worktrees under one account share the usual per-user cache. Each worktree
keeps its own `out/`. Explicit `CXX` or `CC` settings bypass automatic
wrapping for that compiler. Linking runs directly.

Use `ccache -s` to inspect hits and storage. Different flags, debug paths
and changed headers can limit reuse. Run `make -j4 CCACHE=` to bypass the
cache or `make -j4 -B CCACHE=` to recompile from scratch for a cold build.
A forced rebuild alone still permits cache hits.

On Linux x86-64 with GCC 13.3 and ccache 4.9.1, a fresh core build took
15.22 s with an empty cache and 0.168 s with all 122 objects reused.
A third build with caching disabled took 15.81 s. All three executables
were byte-identical. The combined BSIM4 and OSDI build reused 171 objects
in 0.351 s and matched its 31.81 s initial build. These single samples
measure compilation and linking only, with varying host load.

To repeat, use two clean copies of the same sources (base `78cbbdb` with
the cache change, Makefile SHA-256 prefix `708b4e8ae0d0`). Set `CCACHE_DIR`
to an empty absolute directory, time `make -sj16 all` in the first copy,
then copy the cache to a new directory and point `CCACHE_DIR` there.
Repeat in the second copy, inspect `ccache -s` and compare `sha256sum out/mirch`.
For the model run both copies had the same prepared `out/models/ng` inputs
and `models` selected in `out/models/active`.

### Profile measurements

On a shared Linux host with GCC 13.3, the smaller build cut both
compilation time and the cost of one edit. The base was `cbc5735` with
the initial profile change (Makefile SHA-256 prefix `e59013e227f0`).
These are single wall-clock samples in seconds. Each profile rebuilt every CLI object,
then simulated an edit and made another request without changes. Use
`make -j3 -B TARGET`, `make -j3 -W src/feed.cpp TARGET` and `make -j3 TARGET`
to repeat. Host load varied between builds.

| Target | Full build | One edit | No change |
| --- | ---: | ---: | ---: |
| `all` | 101.00 | 2.07 | 0.03 |
| `dev` | 42.52 | 1.10 | 0.03 |

Both profiles passed the alias smoke check and unit tests. The optimized
build also passed `make -j3 check`. These measure build time only.

## Challenge the selection

```sh
python3 tools/mutations.py frequency
python3 tools/mutations.py -j2
```

[The replay](mutations.py) works in a temporary local clone of committed
HEAD. It ignores uncommitted edits. The first command challenges the AC
derivative. The second also reports a paired observation too early, reverses
a transistor junction, skips deck invalidation and a waveform breakpoint,
changes an SI prefix, drops a terminal charge and reports an uncertain
settling time as successful.
It first requires the unmodified checks to pass. Each fault must then
produce its expected failure and diagnostic via `--changed`. The shared
waveform source requires `--partial`. A build failure or unrelated
assertion fails the replay.

At `cbc5735`, negating the frequency contribution passed all four
automatically selected checks. With a 1 V input and RC = 1 µs, the filter
slope at its corner is −π RC / √2 ≈ −2.221441469079183 µV/Hz. The fault
returned the opposite sign. The revised plan includes `cli/gradients/ac`,
which detects this error. The selector changes caught the original seven
faults with `CXXFLAGS='-O1 -g0 -std=c++20' python3 tools/mutations.py -j2`.

A new paired measurement exposed another gap. In
[edges.cir](../tests/trig_targ/edges.cir) the target falls at 3 ns and the
trigger rises at 11 ns. The simulator confirms them at 4 ns and 12 ns.
Using just the target confirmation in [derived.cpp](../src/derived.cpp)
keeps the signed width of −8 ns but reports it at 4 ns, before the trigger.
All seven checks selected for that file passed with the previous runner
(SHA-256 prefix `bb3a6ef68d82`). The revised plan includes `cli/trig_targ`,
which checks that both observations are confirmed. Replay this fault with
`python3 tools/mutations.py confirmation`. This small sample cannot
establish detection of other faults.

To test selection on your own change history, run
`python3 tools/test.py --since HEAD~5 --partial --plan`. Inspect which
checks would run and which inputs still require broader verification.

## Which measurements work?

```sh
python3 tools/scoreboard.py --mirch out/mirch
python3 tools/scoreboard.py --mirch out/mirch-models --osdi out/models/bsimcmg.osdi \
    --ngspice out/references/bin/ngspice-47 --json
```

Each cell runs one measurement on a small current-driven load. The
voltage across the series resistor checks continuity even when the
compact model's drain voltage has no independent prediction. The other
columns request load voltage, direct first-terminal current and, for
DC and transient, instantaneous `p(device)`. A capacitor shares its node
with a 10 kΩ resistor. Its current is displacement alone. `C(V)` tests
the native polynomial. It does not exercise a foundry wrapper.

AC uses magnitude at 10 MHz. Noise checks one-sided output PSD there.
For the MOS1 triode load with AC-grounded gate, the checker integrates
the local inversion charge along the channel. The new default `nlev=3`
gives 4kT × β × mean overdrive / gds². Earlier reports used the `nlev=2`
prediction 4kT × (2/3) × gm / gds². The transient samples a 1 to 2 µA
ramp at 10 ns. A separate midpoint
integration predicts capacitor voltage. The adjoint checks a DC value and
its derivative with respect to the series resistance. A `pass` needs a
successful reply in the right unit within the tolerance in
[the checker](scoreboard.py). `missing` means the request was refused,
`skipped` means an optional model was unavailable, `unverified` lacks an
independent reference and `error` includes both failed solves and wrong
answers. Any gap exits 1. JSON includes the build identity, stdin deck,
arguments, prediction and measured value or diagnostic for each cell.
Use `python3 tools/test.py scoreboard` to test the checker and its known
working examples.

The optional `--ngspice` path checks BSIM4 and CMG drain voltages with
ngspice 47. A 10 mV drain estimate starts Newton and is released before
convergence. The reference uses DC, AC, the squared output noise
amplitude density at 10 MHz and Gear ramps with 10 ps and 5 ps limits.
For DC and transient power, the imposed current enters the drain. The
external gate source supplies the remaining work because source and body
are grounded. The reference computes V(d) × I1 − 0.8 V × I(Vg), including
gate displacement at fixed gate voltage. Both drain voltage and power
samples at 10 ns must agree within 1e-7 relative between Gear grids.
The ideal current drive fixes the drain voltage derivative with respect
to the series resistor at zero. Its DC value still needs the reference.
Warnings or incomplete reference runs leave these cells unverified.
Both engines share the compact equations and CMG module. Replay the
fourteen checks with the combined build. The test also verifies that
using only V(d) × I1 fails the transient power check for both devices.

```sh
python3 tests/scoreboard/check.py out/mirch-models --osdi out/models/bsimcmg.osdi \
    --ngspice out/references/bin/ngspice-47
```

## What happens when features interact?

Replay the [seventeen interaction cases](../tests/seams/README.md) with a
BSIM4 build. The [load-pair experiment](../bench/interactions/README.md)
tests 91 pairs across eight analyses. Both are opt-in.

## Can a whole design question be answered?

`--boss` runs the selected campaigns in sequence. Give no case names to
request the nine standard workflows. Additional campaigns require an
explicit name even with `--full`. The default command without `--boss` runs the fast
probe matrix. Start with the offline RF check, then include optional
inputs explicitly. **Use a trusted process directory** as the SRAM and
multiplier checks load native OSDI code.

```sh
python3 tools/scoreboard.py --boss intermod
python3 tools/scoreboard.py --boss link buck --jobs 4
python3 tools/scoreboard.py --boss mul4 mul8 --process out/process --method bdf --json
python3 tools/scoreboard.py --boss --process out/process --jobs 4 \
    --ngspice out/references/bin/ngspice-47 --tl072 "$path_to_TL072_301" --json >out/workflows.json
```

| Case | Decision and independent evidence |
|---|---|
| `intermod` | [Two-tone LNA rejection](../docs/history/rf.md#test-both-third-order-products-in-a-loaded-lna) at two drive levels, orders 4 and 5 vs settled ngspice spectra |
| `lna` | [Receiver gain and noise figure](../bench/noise/lna.py) across bias and emitter inductance, with a noisy-load control |
| `link` | [4 Gb/s coupled link](../bench/line/backplane.py), reflection, rail extrema and sampled eyes vs ngspice |
| `buck` | [500 kHz converter](../bench/power/buck.py), two line extremes, filter balance and reference checks on the cheapest qualifying parts |
| `tia` | [TL072 photodiode amplifier](../bench/macromodel/tia.py), bandwidth and glint recovery at three temperatures vs refined ngspice |
| `ota` | [SKY130 amplifier](../bench/pdk/ota.py), four sizes and moving unity-gain adjoints across three corners vs ngspice with raw wrappers |
| `sram` | [Four-cell column](../bench/asap7/sram.py), disturbed reads, released writes and idle cells, with ngspice read checks |
| `mul4`, `mul8` | [Powered multiplier](../bench/pdk/MULTIPLIER.md), integer products plus timing, charge and voltages vs stored Gear results |

`--ngspice` supplies ngspice 47 for `tia`, `ota` and `lna`, and refreshes
the independent comparisons for `intermod`, `link` and `sram` in memory.
Without `--ngspice`, the OTA still runs with an `unverified` verdict
if all requests complete. Without `--tl072`, the TIA looks in the usual
ngspice examples directory.
For `--process DIR`, place the [SKY130 cache](../bench/pdk/SKYFAMILY.md)
at `DIR/cache/sky130`, the [multi-corner kit](../bench/asap7/README.md)
at `DIR/asap7-corners` and the [ASAP7 TT cells](../examples/asap7/README.md)
at `DIR/fins`. The CMG 111 `--osdi` option belongs to the probe matrix.
Multipliers use `trial` unless you supply `--control`, and the executable's
default integration unless you supply `--method`. The 8-bit run can take
minutes. `--jobs` sets buck workers. `--full` expands the buck and SRAM grids.

The following campaigns run only when requested by name.

| Case | Experiment |
|---|---|
| `sram384` | [Distributed 384-cell SRAM bank](../bench/asap7/bank.py). Supply `--process` as for `sram`. |
| `stb` | [Bilateral feedback and compensation](../bench/stb/check.py) |
| `pss` | [Periodic operating state](../bench/pss/check.py) |
| `hetero` | [Heterogeneous compact models](../bench/hetero/check.py). Requires a trusted local OpenVAF toolchain and model inputs. |

A row passes only when every request was solved, the runner verified the
measurements, it exited successfully and the solver identity stayed fixed.
Correctly predicting a failed part can earn a pass. A refusal or numerical
discrepancy gives `error`, missing comparison evidence gives `unverified`,
and unavailable prerequisites give `skipped`. Any such row exits 1 after
the remaining campaigns run. Each runner defines the counted work. For
example, the LNA counts individual frequency points while the link counts
a whole ports sweep as one request. Compare times within a row at the
same controls. Mirch seconds come from the runner's candidate timer.
Wall seconds include script launch, solving, any live reference runs,
reading results and checking the binary. `--json` keeps the command,
diagnostics, numerical errors and original report for each campaign.

To guard both accuracy and end-to-end cost, set a local budget with
`--boss link --max-wall link=5`. Repeat `--max-wall CASE=SECONDS` for
other selected campaigns. Use repeated runs on the same host with the
same reference options to choose a limit. The timer includes reference
work. Each run finishes and retains its measurements. A verified answer
over budget gets `slow` and a nonzero exit. A failed numerical check
retains its own diagnostic regardless of timing.

## Cost of an edit

Measured on Linux with default compiler flags, revision `a1a55b3` plus
`d738ede` and `c49dfc1`. Wall time includes command startup and result
consumption. Focused rows are medians of three warm runs. The full run
is one warm sample. These cover different checks.

| Command | Wall time |
| --- | ---: |
| `python3 tools/test.py -j6 smoke/alias` | 0.12 s |
| `python3 tools/test.py -j6 feed` | 0.12 s |
| `python3 tools/test.py -j6 feed bench/cell gradients/digital` | 1.08 s |
| `make -s -j6 check` | 9.65 s |

To isolate build cost, warm `make -s -j6 unit` and time
`make -s -j6 -W src/feed.cpp unit`. This simulates one edit without
touching the source. For the same 20 unit checks, separating driver
compilation from linking and extracting only referenced objects reduced
one run from 8.05 to 1.83 seconds wall and 34.89 to 3.26 seconds CPU.
Unit binaries shrank from 1,018 to 141 MiB, plus 32 MiB of driver objects
and a 124 KiB index. A clean build still compiles all solver objects.

## Add a check

Put a driver in `tests/NAME/check.cpp` or `tests/NAME/check.py`. Python
drivers receive `out/mirch` as their first argument. Both the runner and
Make discover these paths and the extra Python drivers in
`CLI_EXTRA` in the [Makefile](../Makefile). Check the plan with
`python3 tools/test.py --plan NAME`. Add special commands or relationships
in [the runner](test.py) only when needed. Use `COMPONENTS` for source
stems and `INPUTS` for fixtures consumed by particular checks. Reserve
`SHARED` for source stems needing broader review. CI checks that every
tracked C++ source and header under `src/` has a recommendation, including
partial ones. Run `python3 tools/test.py tool/runner` to verify discovery,
relationships, partial exit status, replay, failure capture and stale-run
detection.
