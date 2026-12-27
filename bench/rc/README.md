# RC accuracy and latency

Run from the repository root on Linux with Python 3.10+ after building Mirch.
The [experiment](../../docs/experiments.md) defines the ideal step and absolute
budgets. The default checks Mirch with automatic method selection and with
`--generic`, including [the split-capacitor test](../../docs/metamorphic.md).

```sh
python3 bench/rc/run.py --waveforms
python3 bench/rc/run.py --engines mirch generic ngspice xyce --steps 10n 50n --rtols 1e-4 1e-5 --repeat 5 --show --waveforms
```

The second command needs [both reference engines](../../docs/references.md).
If you installed only ngspice, omit `xyce` from the engine list. For each
requested tool, the runner checks `out/references/bin` first and then
`../mirch-references/bin`. The version check runs before timing. A broken
installation or unexpected version at the first matching path stops the
run. Use `--refs DIR` to select your own directory containing `ngspice-47`
or `Xyce-7.10.0`. Explicit overrides warn about unexpected versions.

Use `--mirch FILE` to select a different Mirch build. Each run replaces `out/rc.jsonl` unless you choose a different
`--output`. Preserve this log and pass build flags and cache conditions via
`--notes` for comparisons. It includes command lines, SHA-256 digests of
executables and decks, each case's values and errors in SI units, per-process
completion times relative to the start of generation, and Mirch solver counters.
For an executable wrapper the digest covers the wrapper only.

## Reading the results

The primary time starts before launching a fresh Python interpreter for each
script. It includes imports, deck generation, each simulator's startup,
analysis, output consumption, result serialization and shutdown. The separate
`script_body_ms` column times deck generation through consumption, excluding
the interpreter's startup and final report. The outer driver randomizes the
order within each repeat, hashes inputs and scores results outside the timed
interval. `child_KiB` is the largest Linux child high-water RSS reported to a
worker, including inherited pages. It is neither an aggregate nor a direct
measure of matrix storage. The scripts set an empty temporary home, a 15 s
timeout per simulator process and one thread for OpenMP and OpenBLAS.

The maximum of absolute error divided by each limit must be ≤ 1 across all
cases and repeats for a given setting. Every branch gets a 1 ns limit on the
first rising 0.5 V crossing and a 1 mV limit on voltage at 1 µs. Signed
`i(V1)` at 1 µs must be negative and within N µA of the analytic answer.
A missing or invalid measurement fails the run. The checker challenges itself
with missing and nonfinite crossings, a 2 mV error and a reversed current.
`--waveforms` separately interpolates recorded samples at maximum steps of
10 ns and 5 ns on all distinct small cases. It checks absolute accuracy,
refinement change and interpolation of the exact solution on each grid.
Both latter errors must be within a tenth of each budget. Mirch uses the
generic method for these traces because the closed-form method has no grid.

| Path | Mirch | ngspice 47 with KLU | Xyce 7.10.0 |
| --- | --- | --- | --- |
| `cold` | One new process | One new process | One new process |
| `parameter` | One process with overrides | One process with `alter` | One `.step` list |
| `topology` and `split` | One process with distinct decks | One process with `source` and `remcirc` | Fresh processes |
| `parameter-fresh` and `topology-fresh` | One process per case | One process per case | One process per case |

Mirch reparses each batch deck. Xyce's two topology paths use the same
implementation because `.step` keeps the device count fixed. Add
`--paths wide` for a single cold deck with 1,024 branches and 2,049 requested
results. Compare `--engines ngspice ng-control` on that deck to see the cost
of replacing native `.measure` directives with individual `meas` commands.

## First comparison

In the 1,024-branch case Mirch took **23.61 ms** end to end to return 2,049
measurements. The RC path directly solves independent first-order equations and
sums the currents of equal poles. Its fastest passing median was 2.19× faster
than ngspice and 7.18× faster than Xyce on this case. Coupling between branches
or nonlinear devices would change which methods apply.

The table gives milliseconds per complete script. Each entry is the lowest
five-run median among four passing combinations of maximum step and relative
tolerance. Automatic selection chose `exact-rc` for all 420 of its cases.
That method takes no steps, so differences between its settings indicate noise.
The short scripts spend about 15 ms in Python startup and reporting. Their
small differences between Mirch methods are inconclusive.

| Script | Cases | Mirch automatic | Mirch SDIRK2 | ngspice 47 KLU | Xyce 7.10.0 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cold | 1 | 16.00 | 16.90 | 18.82 | 55.58 |
| Parameter | 4 | 17.26 | 17.14 | 20.26 | 59.09 |
| Parameter fresh | 4 | 20.56 | 19.94 | 28.95 | 171.82 |
| Topology | 4 | 17.02 | 17.28 | 20.07 | 174.58 |
| Topology fresh | 4 | 19.43 | 20.51 | 28.93 | 171.55 |
| Split and perturb | 3 | 16.51 | 17.13 | 20.40 | 131.90 |
| 1,024 branches | 1 | 23.61 | 30.42 | 51.83 | 169.61 |

All 560 timed scripts passed (1,680 cases and 170,000 measurements), as did
the separate waveform checks. The range and throughput below use the selected
setting for 1,024 branches. The last two columns cover **all** paths and settings.

| Engine | Step limit, relative tolerance | Range (ms) | Cases/s | Worst budget fraction | Peak child KiB |
| --- | --- | ---: | ---: | ---: | ---: |
| Mirch automatic | 50 ns, 1e−3 | 23.04–23.86 | 42.35 | 2.12e−13 | 12,544 |
| Mirch SDIRK2 | 100 ns, 1e−3 | 30.00–31.87 | 32.87 | 0.353 | 12,544 |
| ngspice 47 KLU | 100 ns, 1e−4 | 49.74–53.84 | 19.29 | 0.695 | 17,920 |
| Xyce 7.10.0 | 100 ns, 1e−3 | 169.56–175.94 | 5.90 | 0.663 | 67,072 |

The measured build used Mirch `39ec15d` with GCC 13.3, default Makefile flags,
ngspice 47 built with GCC 13.3 `-m64 -O2`, and serial Xyce 7.10.0 including its
loader wrapper. The host ran Linux x86-64 on a shared Ryzen 9 7950X with Python
3.12.3 and warm filesystem caches. Replay with

```sh
python3 bench/rc/run.py --engines mirch generic ngspice xyce \
  --paths cold parameter parameter-fresh topology topology-fresh split wide \
  --steps 50n 100n --rtols 1e-3 1e-4 --repeat 5 --show --waveforms
```

A separate five-repeat comparison at 100 ns and 1e−3 on the wide deck
measured 50.85 ms with native ngspice `.measure` and 269.67 ms with interactive
`meas` commands. Only the native version enters the wide-deck table.

## A tighter tolerance can lose a timing comparison

Against ngspice 47, take 500 Ω and 1 nF with maximum step 100 ns. For the
same time grid, replace every computed voltage by the exact RC voltage.
Interpolate the rising crossing again. The sampling error is this second
answer minus the exact 346.573590 ns. The remaining shift is the change due
to the solver's voltage samples.

| Relative tolerance | Crossing bracket (ns) | Sampling error (ns) | Remaining shift (ns) | Total error (ns) |
| --- | --- | --- | --- | --- |
| 1e−4 | 332.008 to 432.008 | +1.273 | −0.880 | +0.393 |
| 1e−5 | 305.077 to 384.735 | +1.581 | −0.395 | +1.186 |
| 1e−6 | 330.340 to 369.166 | +0.367 | −0.093 | +0.274 |

Tightening the tolerance first moved the brackets around the crossing and
reduced error cancellation. The resulting **1.186 ns error fails** the 1 ns
budget even though both step width and solver-induced shift fell. Sweep step
limits and tolerances separately. Replay the decomposition with

```sh
python3 bench/rc/waveform.py out/references/bin/ngspice-47
```
