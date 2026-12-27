# What changes when SKY130 cells share wires and feedback?

Start with the [public SKY130 inputs](README.md). The [network generator](networks.py)
uses the same pinned level 54, version 4.5, 150 nm devices as the cell study.
The interconnect, supply networks, amplifier and memory layouts are synthetic
test circuits. Their sizes and parasitics are engineering choices for this
study. They have no extracted-layout or fabrication claims.

See the [recent replay](#recent-connected-replay) for elapsed time, CPU cost
and what changes with four available CPUs.

A [shared configuration bit](SELECT.md) reverses a routing switch sizing
decision when all sixteen lanes switch at once.

## Try a circuit

Use Python 3.10+, a [BSIM4-enabled Mirch](../../models/bsim4/README.md) and
ngspice 47 with KLU. Set `NGSPICE` to the executable. Only the explicit
fetch needs network access. Keep the generated decks and cache outside Git.

```sh
cache=$(mktemp -d)
python3 bench/pdk/sky130.py fetch "$cache"
python3 bench/pdk/connected.py "$cache" --mirch out/mirch-bsim4 --ngspice "$NGSPICE" \
    --cases clock register --show --emit "$cache/profile" --report "$cache/pair.json"
out/mirch-bsim4 "$cache/profile/clock-mirch.cir" Cout0.c=12f
```

The last command edits only one leaf capacitor. Check `fall_out0`,
`rise_out0`, the other arrivals, `min_rail` and `qdd`. For the original
clock the refined reference gives 49.291 ps falling skew, 85.786 ps rising
skew and 14.488 mV supply droop. Delays use the drive's half-supply time.
All digital thresholds use half the *nominal* supply, including during droop.

## Across the designs

```sh
python3 bench/pdk/connected.py "$cache" --mirch out/mirch-bsim4 --ngspice "$NGSPICE" \
    --cases clock register routes feedback array4x2 array8x4 ring array16x12 \
    --repeat 3 --report "$cache/all.json" --show
```

| Design | MOS | Question and reference observation |
|---|---:|---|
| clock | 62 | A five-level buffer tree has 16 uneven leaves. The slowest rising arrival takes 624.259 ps. |
| register | 40 | Two coupled active-low write buses drive four cross-coupled NAND pairs. The last buffered output sets after 341.908 ps. |
| routes | 14 | Seven 96-section wires share coupling capacitance and supply impedance. The quiet center line reaches +183.779 and −284.208 mV. |
| feedback | 6 | A mirror-loaded differential pair drives 190 fF with resistive feedback. Its output crosses 1.05 V at 3.249076 ns. |
| array4x2 | 48 | After isolating the unselected rows of a six-transistor memory, the selected pair changes state in 55.623 ps. |
| array8x4 | 192 | Quadrupling cell count changes that delay to 55.988 ps. |
| ring | 12 | A gated oscillator with five stages, distributed RC and a 230 pH supply lead completes a 1.434939 ns cycle between the second and third falling edges of Y0. |
| array16x12 | 1,152 | One write amid 191 quiet cells completes after 56.750 ps. Worst supply droop is 6.235 mV. |

The storage arrays start from DC with all access transistors enabled and
differential bit lines driven. All but the first row deselect. Reversing one
bit-line pair writes the first cell, then that row deselects too. Check **both**
nodes of every cell. Write delay ends at the later of the two transitions
and starts at the bit-line drive midpoint. The tests cover a particular
write sequence, not read stability or SRAM design rules.

The profiles exposed to the implementation teams were the clock and
register. Initial ordering and device candidates were frozen before sharing
the arrays. Additions included the coupled bus, amplifier and an oscillator
chosen after the first candidate revisions. Later integrated results include
changes made with feedback from these experiments. Keep adding unfamiliar
circuits for future blind evaluations.

## What the checker measures

[connected.py](connected.py) launches a fresh script and simulator for
each timed solve. The wall clock includes Python startup, verification
and lowering of cached PDK files, netlist generation, process startup,
elaboration, solve, measurement, JSON output and result consumption. Each
repetition alternates engine order. The process-only clock excludes Python
startup, lowering and deck writing. The report retains engine hashes,
deck hashes, peak RSS in KiB on Linux, raw probes, separate maxima for
time, voltage and charge, and derived `quantities` in SI units. The
reported energy uses signed charge into the ideal Vdd source times −VDD.
It excludes the independent stimulus and bias sources.

- Reference generation and separate waveform audits are outside the timer.
  ngspice trap uses `trtol=1` with a 3 ps cap at reltol 10⁻⁶, then 1 ps
  at 10⁻⁷ and, if necessary, 0.25 ps at 2 × 10⁻⁸. Require the last
  refinement shift to consume at most a tenth of each budget.
- On the 16×12 array, tighter DC tolerance stalled ngspice 47 during
  operating-point initialization. A 300 s trial timed out. For this case
  retain the working reltol 10⁻⁵ and refine the step cap. The 3 to 1 ps
  shifts were 0.03942 ps, 17.89 µV and 0.00069 fC at worst.
- Each engine runs again outside the timer to verify its meter output on
  accepted points. Count every expected midpoint event, including zero
  for quiet storage and six per oscillator node. Check initial and final
  logic. ngspice uses its control-vector integral for signed charge.
  The [integral counterexample](README.md#characterization-and-controls)
  explains the choice. Shared equations and sampled traces can miss a
  common model defect or an unsampled narrow event.
- Require 1 ps per crossing, 0.2 mV per voltage and 0.01 fC plus 1%
  per integrated current. The `--show` fractions for s, V and C compare
  each worst probe to its own limit. Any failure sets nonzero status.
  The measurement budgets apply separately, with no aggregate ranking.

Use `--reuse "$cache/all.json"` with a **new** report path for a faster
rerun. It checks reference and ngspice hashes. Use `--skip-ng` or
`--skip-mirch` to time only one candidate. `--no-audit` omits the
separate waveform run and therefore gives weaker evidence.

## Recent connected replay

The 1,152-transistor write took **864 ms in Mirch and 855 ms in ngspice**
in the first set. Their ranges overlapped at 804–879 and 843–856 ms.
In the second set Mirch took 954 ms against 878 ms and used 4.2 times
as much simulator CPU time. Mirch solved all 4,483 unknowns. Selected-cell
delay, supply droop and all cell states passed the checks above.

Each wall column shows medians in ms for **first / second** sets, each
with three alternating pairs of full scripts. CPU columns show medians
for the second set, summed across simulator threads and excluding Python.
Both programs had a one-thread OpenMP limit. Mirch can separately use
eight [BSIM4 lanes](../../models/bsim4/workers.md) for the largest array.

| Design | Mirch wall ms | ngspice wall ms | Mirch CPU ms | ngspice CPU ms |
|---|---:|---:|---:|---:|
| clock | 136.9 / 158.5 | 144.7 / 156.7 | 350.3 | 89.9 |
| register | 118.4 / 116.3 | 122.4 / 127.4 | 200.5 | 61.9 |
| routes | 201.7 / 212.3 | 158.7 / 170.0 | 143.8 | 99.6 |
| feedback | 70.3 / 79.3 | 68.3 / 79.9 | 9.4 | 7.4 |
| array4x2 | 100.6 / 122.0 | 91.5 / 96.9 | 209.8 | 32.7 |
| array8x4 | 201.2 / 272.7 | 191.9 / 210.6 | 709.7 | 137.0 |
| ring | 104.7 / 107.2 | 133.6 / 142.5 | 43.8 | 77.4 |
| array16x12 | 864.1 / 954.3 | 854.6 / 877.6 | 3360.8 | 804.2 |

The settings were 25 ps, rtol 0.01 and atol 0.0005 in Mirch and 50 ps
with reltol 1e-5 in ngspice. Mirch was faster on the ring and slower on
the coupled bus in both sets. Every case passed the checks. For each
simulator, deck hashes and measurements matched across sets. The closest
approach to a limit was the final ring voltage at Y4, 169 µV out of
200 µV in Mirch. The [CSV](connected-vds.csv) gives ranges, memory,
errors and full SHA-256 hashes of both executables. The first set predates
CPU reporting. The second reused only the untimed reference traces.

**With four logical CPUs on distinct cores**, the medians were 1,416 ms
for Mirch and 837 ms for ngspice on the largest array. Measurements were
identical. Mirch spent 2.64 CPU seconds against 0.76 for ngspice.
Linux one-minute load sampled during the two unrestricted sets ranged
from 5.32 to 7.42 across 32 logical CPUs. The four-CPU replay began
at 9.13 and ended at 8.49 system-wide. Contention and affinity changed
together.

The combined solver used public revision `e0351bc` plus the
[intrinsic Vds fix](../../models/bsim4/README.md#at-a-sourcedrain-reversal).
The shared x86-64 Linux host used GCC 13.3, default Makefile flags,
Python 3.12.3 and ngspice 47 with KLU. Set `NGBUILD` as in the
[model build](../../models/bsim4/README.md#build-and-run). Use a fresh
report directory and the populated cache from [above](#try-a-circuit).
Adjust the CPU list to four available cores.

```sh
make -j4 models NGBUILD="$NGBUILD" NGSOURCE="$NGBUILD/src"
work=$(mktemp -d)
connected_replay() {
    python3 bench/pdk/connected.py "$cache" --mirch out/mirch-models --ngspice "$NGSPICE" \
        --cases clock register routes feedback array4x2 array8x4 ring array16x12 \
        --repeat 3 --show "$@"
}
connected_replay --report "$work/all.json"
connected_replay --reuse "$work/all.json" --report "$work/replay.json"
taskset -c 0-3 python3 bench/pdk/connected.py "$cache" --mirch out/mirch-models \
    --ngspice "$NGSPICE" --cases array16x12 --repeat 3 --show \
    --reuse "$work/all.json" --report "$work/four.json"
python3 bench/pdk/front.py "$work/all.json" "$work/replay.json" "$work/four.json"
```

For a different use of the same CPU budget, see
[four edits on four CPUs](concurrency.md). The configuration that
finished the whole sweep first took longer to deliver its first answer.

## Measurements on the shared Linux host

The earlier baseline was `a1a55b3`, the integrated build was `759dfbb` and the
external reference was ngspice 47 with KLU. Both Mirch builds read **identical
deck bytes** for each row. These were fresh worker processes on an already
running host with warm filesystem caches. Each group had affinity to four
physical cores. The sets were disjoint between baseline and integrated runs,
but other work on the host could use those cores too. Each simulator inherited
`OMP_THREAD_LIMIT=1` and `OPENBLAS_NUM_THREADS=1`. Mirch may also dispatch
its own workers. Treat small differences or overlapping ranges as unresolved.

### Before and after the solver changes

These runs used the original PDK reader in both engines and the same
25 ps cap, rtol 0.01 and atol 0.0005 in Mirch. The timing columns show
**median [minimum, maximum] in milliseconds for three scripts**. Both
versions passed all checks. Peak simulator RSS across these runs was
under 32 MiB. The detailed reports also contain worker RSS, separate
process times, rejected steps, linear solves and Newton iterations.

| Design | Baseline ms | Integrated ms | Accepted steps, before → after |
|---|---:|---:|---:|
| clock | 1,057 [1,047, 1,074] | 253 [245, 255] | 1,237 → 351 |
| register | 816 [762, 850] | 227 [225, 234] | 1,851 → 501 |
| routes | 421 [413, 488] | 303 [301, 303] | 556 → 556 |
| feedback | 181 [174, 241] | 166 [162, 169] | 397 → 363 |
| array4x2 | 454 [434, 533] | 215 [211, 215] | 611 → 334 |
| array8x4 | 2,061 [1,810, 2,414] | 390 [390, 517] | 637 → 333 |
| ring | 375 [372, 412] | 209 [202, 210] | 2,054 → 561 |
| array16x12 | 76,132 [69,746, 78,695] | 2,872 [2,549, 3,462] | 912 → 355 |

The largest array went from 4,113 to 1,761 Newton iterations and from
18,053,253 to 3,063,484 total factor columns. Fewer time steps alone
cannot explain the speedup. On the coupled routes the step count did
not change and Newton iterations actually increased from 2,935 to 3,019.
The integrated version touched 332,328 factor columns versus 432,293
before. These are work counters, not attribution to any one optimization.

### Separate the PDK reader

A Python profile showed repeated regular expression searches across
all parameter bodies. Replacing them with a literal split at model
directives reduced the median time of nine in-process PDK loads from
100 to 15 ms. All eight designs emitted identical simulator inputs at
unchanged controls. The table below uses this faster reader for both
engines. The reference values still come from separately refined traces.
Times are again three-run medians in milliseconds. The last two columns
report maximum absolute differences among named probes in each design.
Read each triple as **timing in ps, voltage in µV, charge in fC**.

| Design | Integrated ms | ngspice ms | Mirch errors | ngspice errors |
|---|---:|---:|---|---|
| clock | 154 | 149 | 0.175, 4.53, 0.0514 | 0.047, 9.34, 0.0780 |
| register | 135 | 126 | 0.089, 1.52, 0.0302 | 0.055, 5.21, 0.0171 |
| routes | 200 | 164 | 0.053, 52.25, 0.0117 | 0.247, 35.19, 0.0296 |
| feedback | 70 | 70 | 0.024, 0.06, 0.0002 | 0.064, 2.44, 0.0001 |
| array4x2 | 121 | 96 | 0.004, 39.01, 0.0090 | 0.033, 76.90, 0.0040 |
| array8x4 | 301 | 200 | 0.005, 24.40, 0.0051 | 0.034, 58.40, 0.0026 |
| ring | 111 | 139 | 0.367, 178.92, 0.0192 | 0.084, 70.82, 0.0024 |
| array16x12 | 2,435 | 853 | 0.002, 3.46, 0.0110 | 0.039, 22.78, 0.0032 |

The large array had a substantial gap on this build. The
[recent replay](#recent-connected-replay) found a smaller elapsed-time gap
and a large difference in CPU cost. Half-selected cells move electrically,
so omitting them needs a bound on their motion and the supply error.

### Explore the error versus time tradeoff

Run from the same input cache with the full report above. The first
command deliberately tests a setting that failed on the integrated build.

```sh
python3 bench/pdk/connected.py "$cache" --mirch out/mirch-bsim4 --ngspice "$NGSPICE" \
    --cases clock routes ring array16x12 --step 50 --rtol .02 --atol .001 \
    --ng-step 100 --repeat 3 --reuse "$cache/all.json" --report "$cache/loose.json"
python3 bench/pdk/connected.py "$cache" --mirch out/mirch-bsim4 --ngspice "$NGSPICE" \
    --cases clock routes ring array16x12 --step 10 --rtol .005 --atol .0002 \
    --ng-step 10 --repeat 3 --reuse "$cache/all.json" --report "$cache/tight.json"
python3 bench/pdk/front.py "$cache/loose.json" "$cache/all.json" "$cache/tight.json" \
    > "$cache/front.csv"
```

[front.py](front.py) retains failed and unavailable results and rejects
different reference deck hashes for the same design. The timing comparison
below predates the faster reader. The loose Mirch result is one trial, the
other times are three-trial medians. ngspice uses reltol 10⁻⁵ at each cap.

| Case and quantity | Looser | Default | Tighter |
|---|---:|---:|---:|
| Mirch ring, ms / max voltage error in µV | 192 / **319 failed** | 209 / 179 | 264 / 88 |
| Mirch clock, ms / max edge error in ps | 248 / 0.400 | 253 / 0.175 | 588 / 0.060 |
| Mirch routes, ms / max voltage error in µV | 262 / 59.78 | 303 / 52.25 | 403 / 1.42 |
| ngspice clock, ms / max edge error in ps | 250 / 0.067 | 238 / 0.047 | 270 / 0.070 |
| ngspice routes, ms / max voltage error in µV | 265 / 51.81 | 262 / 35.19 | 394 / 4.77 |

Do not assume every measurement improves monotonically. The accepted
times can move around a crossing or extremum. For example, the ring
met the 1 ps crossing budget in the loose run but missed the 0.2 mV end
voltage budget at Y4. A timing-only comparison would have accepted it.

## Paired settings on the connected study

The [80 engine and setting results](4803ff2.csv) preserve medians, ranges,
memory peaks, executable hashes, worst absolute errors and diagnostics for
`4803ff2`. The script ran each setting three times on a shared Linux host
with CPU affinity limited to eight logical CPUs. Identical diagnostic text
within a row appears once. **22 of 80 settings failed** the comparison.
Keep those rows when comparing methods.

For the 1,152-transistor write, Mirch took 2,009 ms versus ngspice 838 ms
with the default controls. Among the passing settings tried for each
engine, the shortest medians were 342.82 ms at a 200 ps cap and 378.24 ms
at a 250 ps cap respectively. Selecting minima after observing the data
can exaggerate a gain. These figures describe one write and two sets of
solver controls. They do not predict another memory's response or speed.
The [comparator](HELDOUT.md) shows how even a converged answer can reverse
a decision on a different circuit.

Use the command under [Across the designs](#across-the-designs) for
`connected-eight`. For the numbered rows, set `--step` and `--ng-step`
to the suffix in ps. Keep clock, register and array16x12. Include ring
for 50, 100, 125 and 200, or array8x4 for the other four settings.

| Suffix | Mirch rtol | Mirch atol | ngspice reltol |
|---|---:|---:|---:|
| eight (25 ps / 50 ps) | .01 | .0005 | 1e-5 |
| 50 | .02 | .001 | 2e-5 |
| 100 | .05 | .002 | 5e-5 |
| 125 | .1 | .005 | 1e-4 |
| 150 | .055 | .0015 | 2e-4 |
| 175 | .08 | .003 | 3.5e-4 |
| 200 | .15 | .01 | 5e-4 |
| 250 | .20 | .012 | 4e-4 |
| 300 | .25 | .02 | 1e-3 |
