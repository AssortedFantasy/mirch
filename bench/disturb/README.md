# Which quiet cell switched first?

A 9% keeper width reduction turned a clean 32-cell bank into a 1.316 ps
glitch. Every output had recovered by the final sample. The detector had to
identify the node among 64 watches, measure the pulse and distinguish it
from a near miss. The [acceptance criteria](contract.md) and the generated
deck digest were frozen before testing the first detector.

## Try it

```sh
make -j4
out/mirch --disturb .9 --watch examples/disturb/sharing.watch examples/disturb/sharing.cir
out/mirch --disturb .9 --watch examples/disturb/sharing.watch examples/disturb/sharing.cir Mp0.w=.95u
python3 bench/disturb/bank.py width out/quiet
out/mirch --disturb .9 --watch out/quiet.watch out/quiet.cir
python3 bench/disturb/check.py out/mirch
```

The small [development circuit](../../examples/disturb/sharing.cir) crosses
on `a` at 116.105 ps and recovers at 133.676 ps. Increasing the width
clears it. The generated width case should find `zc89ecdfe` at 125.512 ps.
For a clear result, the reported peak is the worst directed excursion
among all watches. A solver error or unresolved event is never an all-clear.

## Independent challenge

Each cell has a keeper and a receiving inverter. Watch both nodes from the
operating point through 700 ps. Sources are piecewise linear. Synthetic
1.8 V Level 1 cards, independently varied widths, tens of picoseconds of
input slew, local rail impedance and explicit femtofarad loads exercise
the numerical problem. These values describe no fabrication process.
[The generator](bank.py) shuffles the group placement and watch order,
uses opaque names and emits a fresh deck for each edit. The simulator
receives no suspect list or previous solution.

| Case | Result from the independent charge solver |
|---|---|
| nominal, width, restore | 888.102 mV worst excursion, then 908.987 mV on a different node, then the original result |
| retie | Moving one capacitor endpoint advances the first crossing to 119.188 ps |
| skew | Shifting the second launch by 2 ps causes a 1.721 ps pulse |
| regenerate | Every coupled keeper stays on its original side of 0.9 V. A skewed receiver still produces a 1.228 V peak |
| mesh, opposite, spread, dense | Coupling links, receiver feedback and local supply impedance. The earliest crossing can precede a larger glitch elsewhere |
| graze, near_miss | 80.303 µV above threshold for a 12.14 fs pulse versus 76.800 µV below with no crossing |

The implementer saw only the development example and interface before
`7fa5cdb` passed these twelve cases at 5 ps maximum step and relative
tolerance 1e−4. The first implementation lost a mixed-script screening
race to ngspice. The detector subsequently gained an explicit integrator
for circuits with a fixed capacitance matrix. The timings below are for
that later implementation. Two **separate** eight-cell probes,
`smooth_hit` and `smooth_clear`, test a receiver peak between stimulus
corners. A 94.55 fs pulse and a 24.14 µV near miss both passed.

[The reference](reference.py) rereads each deck and verifies the model
subset. [Independent RK4](reference.cpp) advances every dynamic voltage
using a factored capacitance matrix and source derivatives, starting from
verified zero-current rails. Source corners are exact step boundaries.
Peaks use actual grid values and crossings use linear interpolation.
The grids have 50 and 25 fs maximum steps, tightened to 5 fs on the two
near-threshold cases. A separate ngspice 47 KLU solve checks all 768
watch trajectories at a maximum step of 100 fs and relative tolerance
1e−7. Its largest peak disagreement with refined RK4 was 36.2 µV. The
shortest pulse straddles a forced corner. For the smooth pair, the two
RK4 ceilings are 10 and 5 fs and ngspice uses 10 fs and 1e−8.

The [checker](check.py) requires identical pulse counts and winning nodes,
stable peaks and crossing order, and a threshold margin greater than four
times the observed change in peak. This is empirical refinement, with
[expected results](expected.json) available offline. It cannot rule out
every interior excursion. The spatial bound in the next example covers
omitted coupling alone. Numerical integration still has a separate error.

## A single extra capacitor

Generate `line` and `feedback` with `--cells 256`. Both have 512 connected
watches. The latter adds just 1 aF from a receiver to a neighboring keeper.
The independent peak changes by 1.381 µV and the measured peak by 1.470 µV.
At `f1d5166` this tiny feedback path broke the assumptions of the spatial
cut. Per-case medians below include deck generation, a fresh process and
result consumption inside the same three-case script.

| 256-cell case | Proven fixed | Bounded | Solved watches | Median ms |
|---|---:|---:|---:|---:|
| width | 504 | 0 | 8 | 7.26 |
| line | 0 | 432 | 80 | 12.71 |
| feedback | 0 | 0 | 512 | 43.82 |

For `line` the algorithm used a 19-hop radius and reported 84.35 pV
maximum omitted displacement. Revision `87f4a0e` weights the receiver
voltage when bounding coupling in both directions. On `feedback` the
new solver bounded 428 watches, retained 84, and reported a 25.86 pV
limit at 20 hops. The peak changed by the same 1.470 µV as before.
The case median fell from 43.82 to 14.14 ms. A further edit to 5 aF
(`stronger --cells 256`) still required solving all 512 watches. This
extra limit test is outside the three-case timing.

## Whole scripts

The [original runs](evidence.json) use revision `f1d5166` built from a clean
archive with GCC 13.3 and the default Makefile on Linux x86-64. Each race
interleaved three repetitions per setting on one CPU with one OpenMP thread
and warm filesystem caches on a shared host. The columns give median ms
[range] at the fastest setting passing **every** case and repetition.
The 32-cell script runs all twelve edits. The 256-cell script runs width,
line and feedback. Every deck uses a fresh simulator process. The timed
interval includes Python startup, input generation, output reduction and
shutdown. Compilation, reference generation and scoring are separate.

| Path | 32 cells × 12 | 256 cells × 3 |
|---|---:|---:|
| Mirch `--disturb` | 113.87 [112.37–114.03] | 94.77 [94.08–96.05] |
| Mirch `--disturb` with `--generic` | 2681.09 [2677.06–3928.19] | unmeasured |
| ngspice 47 KLU with [streamed raw reduction](raw.cpp) | 277.23 [254.70–296.99] | 209.27 [203.85–213.51] |
| ngspice 47 KLU native measurements | 292.27 [284.68–305.59] | 277.52 [270.74–287.46] |
| Xyce 7.10 serial native measurements | 953.39 [908.76–998.50] | 695.67 [695.15–716.85] |

The two detector wins over the quickest tested alternative were **2.43×**
and **2.21×** on these scripts. The largest fractions of a measurement
budget used were 0.00171 and 0.000101 respectively. The detector caps
the starting relative tolerance at 1e−4 and took two or three passes.
Child peak RSS at the selected settings was 19–20 MiB for Mirch, 19–21 MiB
for ngspice and 59–71 MiB for Xyce. Linux high-water marks can include the
launcher footprint. The worker reported up to 63 MiB. Do not sum these.

Repeating the 256-cell script at `87f4a0e` with the same decks, reference
answers, settings and core gave **67.02 ms [65.55–101.47]** for Mirch,
214.89 [210.67–304.79] for ngspice raw, 288.84 [283.58–414.25] for
ngspice measurements and 740.39 [698.65–887.43] for Xyce. The ratio of
the best passing medians rose to **3.21×**. Shared-host variation was
substantial. Mirch used at most 0.000101 of the error budget and 20 MiB
in the child process. Worker memory reached 68 MiB. The
[`weighted_256` record](evidence.json) retains all repeats.

Both 32-cell timed Gear settings missed the regenerated peak and the near
miss, disqualifying those settings. Conversely the independent 256-cell
trapezoidal reference at 100 fs and 1e−7 timed out after 300 s on `width`
near 631.701 ps. Gear at the same limits agreed with refined RK4 within
11.0 µV across the three wide cases. The timed competition still includes
trapezoidal runs. The ideal channel comparison uses IS of 1e−45 A and
GMIN of 1e−20 S to suppress external junction leakage.

## Replay

Use Python 3.10 or later. Set `NG` and `XY` to the reference executables,
and `MIRCH` and `REV` to the binary and its source revision. The original
races were pinned to CPUs 14 and 12 respectively. Use available cores.
The grid pairs give maximum step in ps and relative tolerance. Each new
report retains per-case failures, values, normalized errors, deck hashes,
memory, commands and raw timings.

```sh
python3 bench/disturb/check.py "$MIRCH" --ngspice "$NG"
python3 bench/disturb/race.py "$MIRCH" --revision "$REV" --ngspice "$NG" --xyce "$XY" \
  --engines disturb generic raw measure xyce --report out/quiet32.json --reps 3 \
  --mirch-grid 5,1e-4 10,3e-3 --ng-grid 80,7e-8 20,1e-8 50,5e-8,gear 100,1e-7,gear \
  --xyce-grid 20,1e-5 50,3e-5
python3 bench/disturb/race.py "$MIRCH" --revision "$REV" --ngspice "$NG" --xyce "$XY" \
  --engines disturb raw measure xyce --report out/quiet256.json --reps 3 \
  --cells 256 --cases width line feedback --reference-method gear \
  --mirch-grid 5,1e-4 10,3e-3 --ng-grid 50,1e-5 20,1e-6 50,3e-6,gear \
  --xyce-grid 50,1e-4 20,1e-5
python3 bench/disturb/race.py "$MIRCH" --revision "$REV" --ngspice "$NG" \
  --engines disturb --report out/quiet5aF.json --reps 1 --cells 256 \
  --cases stronger --reference-method gear --mirch-grid 10,3e-3
```
