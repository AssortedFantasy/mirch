# Guarded sparse replay

Capture and replay the generic two-stage transient solver. Instrument a
private copy in `out/replay`. This benchmark leaves normal binaries alone.
KLU is optional and external. The core build needs none of these packages.

## Build and check

On Ubuntu, install `libsuitesparse-dev` and `pkg-config` alongside the
normal Mirch toolchain. The builder checks pkg-config for KLU first,
then the usual SuiteSparse include paths. You can also give it
`--include DIR --lib DIR` for the directories containing `klu.h` and
`libklu.so`, or `--store DIR` for an Xyce Nix store containing SuiteSparse.
Tested with KLU 2.3.2 from Ubuntu 24.04 and KLU 1.3.9 from SuiteSparse
5.13. The small offline check `python3 bench/linear/check.py --anchors`
detects drift in the instrumented source without KLU.

```sh
python3 bench/linear/build.py
python3 bench/linear/check.py
```

The builder uses `out/mirch-core` for the native comparison, even when
optional models are active in `out/mirch`. Use `-j N` to change the default
of four parallel Make jobs.

The check exercises five replay modes, a pivot failure, a mesh and a
wire whose conductance hides a return path twenty orders of magnitude
weaker. Both full CLIs must recover 1 V on the far side of the wire
after a singularity forces a change of coordinates. The replay sees
both the singular attempt and the transformed systems.

## Freeze a comparison

```sh
python3 bench/linear/generate.py chain 32 > out/chain.cir
python3 bench/linear/generate.py mesh 16 > out/mesh.cir
out/replay/replay out/chain.cir 5 out/chain.bin > out/chain.jsonl
out/replay/replay out/mesh.cir 5 out/mesh.bin > out/mesh.jsonl
out/replay/replay pivot 5 > out/pivot.jsonl
ENGINE=mirch out/replay/replay out/mesh.bin 5
```

Use circuits with more than 16 unknowns to reach the sparse path.
Each native binary file stores unscaled coefficients, coordinates on
pattern changes, right sides, solutions or failure codes, attempt start
and end times, acceptance, stage and Newton index. Capture starts after
DC initialization. It records the guarded linear solve in the coordinates
the backend receives, before any checks in restored node coordinates.

The JSON `trace` field identifies the input. Current `MIRCLU02` files
carry the assembled matrix, including compiled stamps, repeated solves
and any changes of coordinates. The reader also accepts historical
`MIRCLU01` traces containing individual stamps. Replaying each frame
assembles entries without the production hints about fixed columns.
Use the **same frozen trace** for both solvers. Comparing times across
formats would confound assembly cost with changes to the solver.

The pivot fixture changes the leading diagonal from 2 to 0, then 1
(singular), then back to 2, retaining explicit zero entries.

All engines use the same assembly and guarded refinement on each call,
including exact numeric reuse on unchanged matrices. For changed matrices
`fresh` analyzes and pivots KLU anew, `pivot` reuses symbolic analysis,
`klu` reuses symbolic analysis and calls numeric refactor when possible,
and `unscaled` does the same with row scaling disabled. `mirch` uses the
native sparse backend. Failed numeric refactors and failed checks incur
a fresh factorization, counted in builds. The first two KLU modes decline
all refactors, which are also counted as misses.

Each JSON line gives summed wall time in ns from entry to return of the
guarded solve, including failures. Repetition –1 adds phase timers and a
separate long-double audit on each successful coalesced system. It reports
maximum absolute deviation from the recorded solution. KLU analysis is
separate, native ordering included in factor time. Fill counts L+U with
one diagonal including off-block entries. Later repetitions shuffle engine
order deterministically and omit phase timers. Use separate processes with
`ENGINE` set for peak RSS comparisons since RSS includes trace storage and
all earlier runs. This isolates linear work and cannot establish simulator
speed or transient accuracy.

## End-to-end comparison

The builder also links a second CLI with the same production objects
(including transient integration) and the guarded KLU backend. Run

```sh
python3 bench/linear/script.py chain 32 > out/chain-scripts.jsonl
python3 bench/linear/script.py mesh 16 > out/mesh-scripts.jsonl
python3 bench/linear/script.py mesh 24 > out/mesh24-scripts.jsonl
```

Each sample includes deck generation, fresh process launch, input, output
and result parsing. The sweep shares the parsed deck across nominal and
±15% input nMOS widths. The edit adds an RC stub at the midpoint. A
separate KLU run tightens relative and absolute integration tolerances
40× and caps steps 5× smaller. This estimates integration sensitivity.
The model and integrator are shared so it cannot validate either.
At the original settings the script exits nonzero if the backends
disagree by more than 100 nV or 0.1 aC.

### First comparison

Five repetitions per script on a shared Ryzen 9 7950X, one pinned logical
CPU, GCC -O3, SuiteSparse 5.13 KLU 1.3.9. These are
[historical results](../../docs/history.md). Native revision `6523c33`
included the generic CLI at `c8eec72`. The previous solver column used
that CLI with `src/linear.cpp` from `2441f64`. To compare another compatible
binary you have built, pass `--old PATH` to the script. Medians in
milliseconds are ordered cold / sweep / topology edit.

| Workload | Previous solver | Native | KLU refactor |
|---|---:|---:|---:|
| 32 inverters | 20.9 / 58.6 / 20.9 | 20.9 / 58.1 / 20.9 | 21.5 / 59.8 / 21.7 |
| 16² RC mesh | 91.6 / 267.8 / 91.5 | 16.5 / 45.7 / 16.5 | 20.2 / 55.1 / 20.3 |
| 24² RC mesh | 523.7 / 1731.6 / 461.9 | 40.7 / 153.4 / 37.3 | 58.1 / 208.1 / 48.1 |

All runs succeeded. The three backends agreed in accepted step counts
and differed by at most 1.1e-13 V and 6.1e-23 C. Tightening integration
settings moved the outputs by up to 0.293 mV and 0.108 fC. Treat close
timings on the inverter chain as unresolved on this shared host.

For the linear-only experiment we froze the traces before changing
the ordering, then ran five shuffled repetitions with the new solver.
Medians in ms include guards. A / B in the last columns indicates
native / KLU with symbolic and numeric reuse.

| Workload | Frames (rejected attempts) | Fresh | Pivot | KLU | Unscaled | Native | LU entries | Updated columns | Peak KiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Chain | 4661 (136/864) | 16.2 | 11.4 | 9.10 | 8.64 | 8.74 | 134 / 134 | 87481 / 167472 | 20380 / 20380 |
| Mesh 16 | 401 (11/81) | 41.9 | 31.4 | 17.2 | 16.7 | 13.1 | 4817 / 3989 | 14452 / 100100 | 15872 / 15872 |
| Mesh 24 | 369 (10/77) | 89.0 | 58.7 | 30.8 | 29.9 | 23.4 | 13579 / 11007 | 28514 / 204740 | 29184 / 28928 |

Peak RSS includes resident input traces, measured in separate single-engine
processes. Neither reuse backend needed a pivot retry on the circuit
traces. On the synthetic fixture both took two failed refactors plus
four full builds over four inputs and reported one exact singularity.
The mesh gain survives despite higher fill. Delaying the small driven
interface lets repeated stage Jacobians update it alone. Step changes
that alter the interior capacitance matrix still force its recomputation.

### Challenging the ordering

```sh
python3 bench/linear/generate.py bus 32 > out/bus.cir
out/replay/replay out/bus.cir 5 out/bus.bin > out/bus.jsonl
python3 bench/linear/script.py bus 32 > out/bus-scripts.jsonl
python3 bench/linear/script.py mesh 48 > out/mesh48-scripts.jsonl
```

Eight CMOS drivers see staggered and opposite transitions on adjacent
RC ladders with independently perturbed parasitics. Two quiet wires
remain driven low. The extra victim measurement checks the maximum glitch
on the first quiet far end. This generated network initially lost badly
to KLU. Adding a single RC stub almost halved solve time by widening a
breadth-first layer from eight nodes to nine. The resulting switch from
banded to recursive ordering cut fill from 8099 to 4628 entries despite
the new unknown. Reserving direct layer order for widths up to four cuts
the unedited case to 4725 entries. Replay of 714 calls (16 rejections in
144 attempts) took 11.6 ms, close to KLU's 12.4 ms with default scaling
and 11.6 ms unscaled. Worst backward error reached 2.22e-13 for native
versus 1.14e-15 for KLU. Maximum solution difference was below 4e-16.

With this change and row-wise residual checks, medians of five complete
scripts on the same host and generic CLI at `e25d8b3` were as follows.

| Workload | Native cold / sweep / edit (ms) | KLU cold / sweep / edit (ms) |
|---|---:|---:|
| Bus 8 × 32 | 22.6 / 67.9 / 22.8 | 25.1 / 70.4 / 23.4 |
| Mesh 48² | 144.8 / 431.8 / 158.3 | 244.1 / 741.3 / 255.8 |

The bus is a near tie. All scripts succeeded, with equal accepted step
counts across backends, under 3e-16 V and 6e-29 C between them. Relative
to finer KLU runs, the largest shifts were 0.183 mV and 1.10 fC on the
bus and 0.021 mV and 0.023 fC on the larger mesh. The row view costs two
integers per coalesced entry plus one offset per row. It keeps both
long-double sums local and preserves the original column traversal order.

### Replay pivot guard

The next experiment keeps each saved pivot's cancellation history by
indexing its contributing entry in each earlier L column. Rechecking the
other rows' histories can wait until fresh pivoting is needed. Inspect
the entire candidate tail for weak pivots on every update. For short
columns, direct accumulation is faster. The switch uses four off-diagonal
factor entries per unknown averaged over the system.

Against `c2ce7da`, three shuffled pairs of three-repetition replays gave
a median 15% reduction in guarded time on the 48² mesh and 12% on the
bus. The 32- and 64-inverter results moved by less than 1%. These are
linear-only measurements. The script tables above predate this change.

## Compiled derivative assembly and compact devices

The normal transient path now binds ordered stamp slots once and solves
directly from df and dq. A shared layout certifies which values are fixed.
Static destinations need no subsequent writes. Those comprising only fixed
values and charge need updating on a change of integration coefficient.
Any dynamic contribution refreshes its entire destination, preserving
stamp order and compensated accumulation. Repeated right sides retain
the actual matrix and still pass the componentwise residual check.
The linear-only binary format expands the effective matrix at each call.
Measure compiled assembly and factor reuse with the complete CLI script.

```sh
python3 bench/linear/script.py miller 32 > out/miller.jsonl
python3 bench/linear/build.py --ngbuild "$NGBUILD"
out/mirch-bsim4 --generic tests/transient/bsim.cir
out/replay/bsim4/mirch-klu --generic tests/transient/bsim.cir
out/replay/bsim4/replay tests/transient/bsim.cir 5 out/bsim.bin > out/bsim.jsonl
```

The first command requires the normal replay build. Set `NGBUILD`
using the [BSIM4 build instructions](../../models/bsim4/README.md#build-and-run)
before the optional BSIM4 comparison. Supply the same input deck to both
CLIs. Linked ngspice code stays outside the repository. Capture in memory
only on short intervals. A large BSIM4 trace can consume several GiB.

At `7118d54` with the bounded ordering of `f90dc20`, a 32-stage inverter
chain with 1 fF gate–drain capacitance on each nMOS measured 19.0 / 55.9 /
19.7 ms cold / sweep / edit, against 20.0 / 58.0 / 20.5 for guarded KLU.
The maximum shift on tighter settings was 0.314 mV, at the first-stage
overshoot. The backends agreed within 2e-19 V and 2e-28 C.

A separate BSIM4 comparison used generated connected SKY130 fixtures.
Read a deck from disk and pipe it into a fresh generic CLI, including
JSON output consumption. Use a 100 ps step cap and rtol / atol of
.002 / .00002 on the small two cases, .02 / .001 on the larger two.
The following medians of three interleaved runs on a pinned logical
CPU compare only the linear backends at equal integration settings.

| Case | Unknowns | Native s | KLU s | Steps native / KLU |
|---|---:|---:|---:|---:|
| Five-level clock | 432 | 0.426 | 0.436 | 1070 / 1068 |
| Four latches | 207 | 0.385 | 0.402 | 1559 / 1563 |
| Eight-level clock | 3459 | 1.180 | 1.170 | 301 / 301 |
| 16 × 12 array | 4483 | 1.669 | 1.629 | 205 / 205 |

No status differences across 1405 measurements. Maximum discrepancies
were 4.90 fs, 0.157 µV and 0.083 aC. These are close timings on a shared
host. A separate instrumented run attributed 1.16 s of 1.48 s on the
array to device evaluation. Do not infer physical accuracy from agreement
between these builds. Both use the same integrator and compact models.

The array also exposed a sharp ordering failure. Abandoning minimum
degree at width 24 after 4386 cheap eliminations discarded the entire
permutation. On one initial matrix the fallback took 59.7 million
triangular scatter updates. Allowing a bounded dense tail cut that to
156 thousand. A direct band order still takes priority on thin strips,
where scalar minimum degree can leave one chain of paired AC variables
dense.

### Are the moving columns next to a source?

Try `python3 bench/linear/script.py clamps 32`. A voltage source through
100 Ω drives a 32² RC grid with four internal diode clamps. The sweep
varies the drive resistance by ±15%. The edit adds an RC stub. The
tighter reference uses 10 ps instead of 40 ps and 20× smaller tolerances.

The compiled stamper certifies the small set of columns that can change
at a fixed step size. Keeping these columns last leaves the entire passive
prefix untouched during Newton updates. With five repetitions, complete
cold / sweep / edit medians were 52.6 / 148.8 / 52.2 ms, versus 64.4 /
183.1 / 65.3 ms before this ordering change and 59.4 / 161.3 / 57.1 ms
with guarded KLU. All three backends matched accepted step counts and
charge. Voltage discrepancies were below 2.2e-18 V. The tighter run moved
the outputs by at most 1.24 µV and 0.114 fC.

A thin 4096-section ladder with four shunts was a counterexample to using
column count alone. The ordering halved refactored columns but left a
slightly slower solve. Retain the thin-network path there. For broad
sets of moving columns retain the existing source-neighborhood heuristic.

## Will the remote supply dip through 965 mV?

One plane carries horizontal segments of 80 mΩ. The other carries
vertical segments of 110 mΩ. A 40 mΩ via joins most crossings. A 1 V
supply feeds one corner through 100 mΩ. At the opposite corner an
80 mA load ramps up over 100 ps, holds for 800 ps and ramps down over
100 ps. Try the same circuit with a 250 mΩ strap and a 3 pF capacitor
on the strap. The original planes carry 40 pF in total.

These commands need the [base build](../../README.md) only.

```sh
python3 bench/linear/generate.py planes 32 | out/mirch --generic -
python3 bench/linear/generate.py planes 32 --strap | out/mirch --generic -
python3 tools/test.py linear
```

For this ideal RC model a bound on the **finite pulse** settles the
decision independently of either circuit solver.

* **With strap.** A 350 mΩ path including the driver bounds the effective
  DC resistance from above. The voltage at the load must stay at or
  above 972 mV. The extra capacitance is incidental to this guarantee.
* **Without strap.** At 1 ns the voltage must be at or below 963.621 mV
  on the 32 × 32 grid. There is no need to assume DC settling.
* **Observed.** At 1 ns Mirch returned 979.143 mV with the strap and
  955.999 mV without it. The reported minima were within 0.4 µV of
  these samples. The pulse removes 72 pC. The source integrals were
  −71.9990 and −71.9987 pC with the source-current sign convention.

### Derive the bounds

Subtract the initial 1 V state and use positive droop as the unknown.
Let G be the conductance matrix grounded through the driver and C the
diagonal matrix of node capacitances. At the **same node** as the load,
the impulse response is a sum of decaying exponentials with nonnegative
weights. Diagonalize C⁻¹ᐟ² G C⁻¹ᐟ² and note that each weight is a squared
projection. Thus an 80 mA constant load applied forever bounds the droop
from above. This justifies the strap test. Keeping only the 800 ps plateau
gives a lower bound at its end.

To bound the DC resistance from below, separate the corners by every
diagonal cut between consecutive values of row + column. The horizontal
and vertical edges crossing each cut must together carry one ampere
for unit injection. If k edges of each kind cross, their dissipated
power is at least 1 / (k / 0.08 + k / 0.11) watts by Cauchy–Schwarz.
Each edge is counted once and vias never cross. On an n × n grid
k visits 1 through n−1 twice. Add the driver resistance to this sum
of power at unit current to get the resistance bound R.

Every node has a path to ground of resistance at most
P = Rdriver + 0.19(n−1) + 0.16 Ω. Follow the top row, change planes
and descend the target column. A missing via at the destination needs
at most one extra horizontal step via the next column. The generator
keeps the top row and last column fully connected. The 0.16 Ω covers
two vias and one extra step.

By Cauchy–Schwarz along each path, every squared node voltage is at
most P times the total dissipation vᵀGv. Therefore vᵀCv ≤ (40 pF) P vᵀGv.
Even the slowest exponential has time constant no greater than (40 pF) P.
At the end of the plateau, the voltage in volts is at most

```text
1 − 0.08 R (1 − exp(−800 ps / (40 pF × P)))
```

[The script](script.py) checks these inequalities including driver edits
and allows 100 nV numerical slack. The [offline check](../../tests/linear/check.py)
uses a 24 × 24 variant. These bounds establish one rail decision for the
stated parasitics. They do not bound error on the full waveform. Inductive
wires, active loads, an initially charged strap or observing a different
node would need a fresh argument.

## Does a narrower cut save a whole simulation?

The first [separator order](../../tests/linear/README.md) starts from a
breadth-first graph distance d. A diagonal level can expose both planes
of the supply grid. Try another direction. Pick a node on the median
level, walk from it, and use a farthest node **on that same level** as a
second origin. Call its graph distance e. Both floor((d + e) / 2) and
floor((d − e) / 2) change by at most one along every edge. At a candidate
height it is sufficient to delay just those nodes touching a higher
neighbor. All remaining low nodes are disconnected from the high ones.

The [implementation](../../src/linear.cpp) tries these projections after
the narrow band and local order tests, when the original layer has at
least 12 nodes and is wider than the square root of the subproblem size.
Each side must retain at least a third of the nodes, rounded down. The
width multiplied by 1 + twice the fractional size imbalance must beat
80% of the original width. These are heuristics. The two sides still
enter a full pivoted LU. Extra walks can cost more than they save and
smaller separators need not reduce later fill. In early experiments,
using just the median projected level without trimming increased work
on ordinary square grids. Unrestricted exact minimum degree also lost
there. A random long bridge can change the preferred direction.

Compare both the new order and [four-column replay](../../tests/linear/README.md#four-columns-one-scatter)
to the previous solver. Build the KLU comparison above. Set `old` to a
compatible base executable built from the public opening tree (`5691704`).
The SHA-256 prefixes of `src/linear.cpp` were `efb0a8599b6c` and
`488324fbd1fc`. With three shuffled rounds on one logical CPU of a
shared Linux x86-64 host, GCC 13.3 and KLU 1.3.9, these are whole-script
medians in ms, cold / sweep / topology edit.

| Family and size | Previous | New | Guarded KLU |
|---|---:|---:|---:|
| planes 32 | 362 / 911 / 250 | 168 / 644 / 158 | 185 / 458 / 143 |
| planes 48 | 1007 / 2969 / 1114 | 504 / 1478 / 635 | 585 / 1709 / 504 |
| mesh 80 | 368 / 1063 / 372 | 305 / 879 / 307 | 556 / 1620 / 553 |
| clamps 48 | 153 / 439 / 155 | 131 / 374 / 135 | 167 / 486 / 174 |
| bus 80 | 34.6 / 99.4 / 35.1 | 34.1 / 97.0 / 34.6 | 37.1 / 106 / 37.1 |
| miller 32 | 19.1 / 55.0 / 19.3 | 19.0 / 54.7 / 19.3 | 19.4 / 55.8 / 19.7 |

All three backends finished every script with equal accepted step counts.
The largest difference between new and KLU at common controls was
8.9 × 10⁻¹⁶ V or less than 2.7 × 10⁻²⁴ C. For the planes the tighter KLU
check uses 10 ps, 0.00025 relative and 0.0000025 absolute tolerances. It
moved the voltages by up to 0.40 µV on those grids, versus 0.319 mV
on the Miller chain with its own tighter settings. The independent rail
bounds above test a decision that backend agreement alone cannot prove.

KLU still won the smaller plane sweep. Timing spread matters. On the
48 grid the new cold range was 498–508 ms but the edit ranged from
500 to 656 ms, overlapping KLU's 504–636 ms. The bus and Miller deltas
from the previous solver are small. In separate cold runs with file input,
peak simulator RSS in KiB was 21,660 / 21,144 / 16,516 on planes 48 and
34,440 / 34,440 / 29,112 on mesh 80 in table order.

```sh
python3 bench/linear/script.py planes 48 --repeats 3 --old "$old"
python3 bench/linear/generate.py planes 48 > out/planes.cir
/usr/bin/time -f '%M KiB' out/mirch-core --generic out/planes.cir
```

Substitute any family and size from the table. The planes sweep changes
the driver to 115 and 85 mΩ. Its topology edit adds the strap. Compare
the smaller grid, reverse the layer directions or move the missing vias
before projecting these results to an extracted layout.

## How much of the first solve is graph traversal?

Hold the same remote load at 80 mA and remove all capacitors. This
emphasizes fresh factorization over repeated solves.

```sh
python3 bench/linear/generate.py planes 128 --dc | out/mirch --generic -
python3 bench/linear/generate.py planes 128 --dc --strap | out/mirch --generic -
```

In a left-looking LU, column k visits the pivot of an earlier column p.
Every remaining free row of p therefore enters k, even if its numeric
contribution vanishes. Suppose the new pivot of k is also a row in p,
with only free rows after it. Any subsequent graph search through p
will reach those trailing rows via k. Stop the search after the shared
pivot. This skips only redundant visits, preserving depth-first order.
The numeric solve still reads every entry. Long columns repay the search
for such a suffix more often. The current threshold is 12 rows.

On the same setup, the 128 × 128 grid took 233 ms before and 204 ms
after pruning. Adding the strap gave 296 and 256 ms. Three shuffled runs
per case included generating the deck with `planes(128, strap, dc=True)`,
sending it to a fresh process and consuming both JSON measurements.
The results agreed exactly and the source current was −80 mA within 1 nA.
The 32 × 32 differences were under 0.3 ms. Separate file-input runs
peaked at 78,652 and 78,656 KiB for the larger grid without the strap.
The linear source prefixes were `488324fbd1fc` and `8197c67cc5ae`.

The previous transient table predates this last change. Rerunning
`planes 32`, `mesh 48` and `miller 32` produced identical measurements
with and without pruning. The time differences went both ways. On
`planes 32` the edit median increased from 159 to 173 ms. Reusing a
factor leaves little opportunity to save work in its initial search.

## Can one rounded slot hide a return path?

`NodalLinear` uses difference coordinates on weakly grounded contact
groups. A 1 S wire can hide a 10⁻²⁰ S return in a rounded diagonal.
Summing columns **after** CSC assembly cannot recover that return. The
direct compiler now retains individual derivative contributions when
contact screening or recovery needs them. A late singularity can still
require a scalar stamp on the first unprepared matrix.

The transformed layout feeds the ordinary compensated CSC gather. It
preserves the group column even when that column is zero at one bias.
The original row check stores its own long-double sums and refreshes
dynamic entries and scaled charge before each new matrix. Reusing a
factor also rechecks the original equations. The
[unit test](../../tests/nodal_linear/check.cpp) changes bias, temperature,
stamp order and integration coefficient, overwrites a stage buffer, and
forces the restored solution to fail its own row test.

Build an older binary at `47fcc29` and set `old` to its path. Run

```sh
python3 tools/test.py -j2 unit/nodal_linear
python3 bench/linear/contacts.py --old "$old" --repeats 5 > out/contacts.jsonl
```

Five paired script medians in ms on a shared x86-64 host, GCC -O3.
The timer includes deck generation, launch and JSON consumption. A sweep
uses one batch of nominal, 80% and 120% contact or return resistances.
The edit splits a contact into 24 sections or extends the wire from 17
to 65 sections.

| Circuit | Baseline cold / sweep / edit | Cached cold / sweep / edit |
|---|---:|---:|
| Two thermal junctions, SDIRK2 | 50.6 / 182.2 / 125.3 | 26.8 / 72.5 / 81.1 |
| Weak RC return, BDF | 4.35 / 10.88 / 12.10 | 4.57 / 9.96 / 9.54 |

All solves succeeded. Shared load and startup dominate the shorter
scripts. One file-input run per edited case peaked at 8192 / 8960 KiB
for the junctions and 8448 / 8704 KiB for the RC return, baseline / cached.

* Equal contacts split the cold 650 mA ramp exactly. Each branch reached
  325 mA and crossed 200 mA at 615.384615 ns. The largest change in bus
  voltage was 1.12e-16 V. Accumulation order and some factor counts changed.
* The nominal return has 10²⁰ Ω in parallel with 10⁻²⁹ F. For a current
  ramp reaching 10⁻²⁰ A in 1 ns, the endpoint equals exp(−1) V.
  Both versions gave 0.3678794412330715 V on the longer wire.
* The [TL072 receiver](../macromodel/tia.py) has controlled sources
  and JFETs that exclude the contact transform. The 27 °C feedback pair
  at 4.2 µs and 5 ns maximum step produced identical measurements and
  solve counts before and after, 836065 with BDF and 124585 with SDIRK2.
  The BDF integrator already used individual derivative stamps. Contact
  caching cannot explain the difference between these methods.
