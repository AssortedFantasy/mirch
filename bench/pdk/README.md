# SKY130 HD cells and a current mirror

Run actual level 54 version 4.5 cards through the [BSIM4 build](../../models/bsim4/README.md).
The input reader covers only the two pinned cells and their transistor families.
It runs outside the simulator. It does not load arbitrary foundry libraries.

For larger circuits, see the [connected transient study](CONNECTED.md).
It exercises clock skew, coupled interconnect, feedback, analog response
and a 1,152-transistor memory array on the general solver.
For BSIM-CMG, try the [connected ASAP7 multiplier](MULTIPLIER.md).
It checks every 4×4 input pair and compares timing and supply charge on
a shared transition.

## Does the ground reference change the answer?

The [translation check](translated.py) takes fresh
[all-corners projects](../../docs/pdk.md#run-one-design-at-several-corners).
Use trusted OSDI modules for ASAP7 and SG13G2. The defaults for the
two module paths are `ASAP7_OSDI` and `SG13G2_OSDI`.

```sh
out/mirch pdk init sky130 out/sky --all-corners --fetch
python3 bench/pdk/translated.py out/sky --jobs 4 >out/sky.jsonl
# Optional. Put all 14 unedited projects in one directory.
python3 bench/pdk/translated.py --all-offsets --jobs 4 out/kits/* >out/translated.jsonl
```

Each circuit connects to global ground through exactly one ideal voltage
source. Its current must vanish by KCL. Translating that reference should
preserve every terminal difference and the supply charge. Compare a
NAND with all four channels off initially, two transmission gates, a
cross-coupled level shifter and a resistor-fed mirror. The checks include
DC output and supply current, three output samples and integrated currents
over a 1 ns transient. A 500 ps sample checks the direction of motion.
A weak gate may still be far from its destination.

At `0d0c0a0` 98 of 2,520 DC solves failed across 30 kit corners,
−40/27/125 °C and references at 0, 1.8, 5, ±12 and ±48 V. A free node
initially at system ground could put the entire bus voltage across a
low-voltage device. Even the grounded SG13G2 stack could stall with
[very small corrections](../../docs/history/dc.md#psp-with-external-stack-taps).
After both fixes all 2,520 DC and 2,520 transient trials passed.
The largest output difference from a grounded run was 11.1 pV at DC
and 0.822 µV at the sampled transient times. For the 2,422 previously
successful DC trials, Newton iterations fell from 566,016 to fewer
than 80,000. These are solver work counts, excluding startup and
library parsing. Translation invariance can hold for a wrong model and
does not imply that a latch has only one equilibrium.

### Floating gate drivers

Exercise the same circuits at 0, −400, +400 and +800 V. The process
supply and terminal stresses stay unchanged. Use only isolated circuits
in this experiment. The models give no evidence about breakdown to the
substrate of a real level-shifting process.

```sh
python3 bench/pdk/translated.py --tran-only --jobs 4 --offset=-400 --offset=400 --offset=800 out/kits/* >out/bus.jsonl
```

At `a5df725`, a 400 V reference pushed the PTM-32LP four-input
NAND at 27 °C to 447,612 Newton iterations. In a 56-case screen at
400 V and 27 °C, five other processes hit the 15 s subprocess timeout
on the NAND. With [local voltage coordinates](../../tests/power/README.md#how-much-energy-crosses-a-2-pf-isolation-capacitor)
the PTM-32LP case took 2,720 iterations. Across 1,440 default transient
runs the sampled output differences were identical to the grounded
runs at binary64 precision. Repeating with `--method trap` also passed.
This includes a fast-corner ASAP7 mux where the reference-current probe
had previously exhausted the time grid even at zero offset. With no
external current path the residual on that reference is now zero by
construction. The coupled capacitor case provides an independent check
with nonzero reference currents.

## Reproduce

Use Python 3.10+, ngspice 47 with KLU, and Mirch built with BSIM4v5.
Run from the repository root. Point `NGSPICE` at the executable.

```sh
cache=$(mktemp -d)
python3 bench/pdk/sky130.py fetch "$cache"
python3 bench/pdk/sky130.py inspect "$cache"
python3 bench/pdk/check.py "$cache" --ngspice "$NGSPICE" --mirch out/mirch-bsim4 \
    --suite anchor --show --emit "$cache/decks" --report "$cache/anchor.jsonl"
```

For a short editable example, put the active cards in companion includes.
The example filenames name the **output** edge. Subtract `launch` from `t50`
to get delay. Use `--trace` with a new path to inspect every accepted point.

```sh
python3 bench/pdk/cases.py "$cache" "$cache/examples"
out/mirch-bsim4 "$cache/examples/inv-fall.cir"
out/mirch-bsim4 "$cache/examples/nand2-b-rise.cir" Cload.c=12f
out/mirch-bsim4 --trace "$cache/rise.csv" "$cache/examples/inv-rise.cir"
```

The devices refer to families `n` and `p`. Each include contains just the
selected `n.98` and `p.89` cards. The endpoint widths are accepted. For
example, adding `M0_0.w=650.5n` to the inverter command gives `E_BIN` because
the adjacent bin is absent. This guards against inadvertently reusing the
original model while sizing. The named examples are intended for load edits.
Avoid changing widths on the standalone fully resolved benchmark decks,
which deliberately specify their model directly.

Only `fetch` accesses the network. The 21 entries in [files.sha256](files.sha256)
come from the [SkyWater primitives](https://github.com/google/skywater-pdk-libs-sky130_fd_pr/tree/f62031a1be9aefe902d6d54cddd6f59b57627436)
and [HD standard cells](https://github.com/google/skywater-pdk-libs-sky130_fd_sc_hd/tree/ac7fb61f06e6470b94e8afdf7c25268f62fbd7b1)
pinned in the [PDK study](../../docs/research/pdk.md). A local checkout works
with these directories at `$cache/pr` and `$cache/hd` respectively.
Keep generated decks, logs and third-party inputs outside Git.

```sh
for suite in smoke chain liberty nand
do
    python3 bench/pdk/check.py "$cache" --ngspice "$NGSPICE" --mirch out/mirch-bsim4 \
        --suite "$suite" --jobs 4 --report "$cache/$suite.jsonl"
done
```

| Suite | Cases | Coverage |
|---|---:|---|
| anchor | 6 | Inverter, NAND A and NAND B, both directions, third input slew and fourth load |
| mirror | 12 | TT, SS, FF at 25 °C. Drain offset 0, −10, +10, 0 mV |
| smoke | 26 | Anchors and mirrors plus SS 85 °C 1.70 V and FF 0 °C 1.80 V NAND edges |
| chain | 10 | Six inverters with 10 → 40 → 10 fF on the output, eight then six at 10 fF, both edges |
| liberty | 294 | All 49 slew and load pairs of each TT 25 °C, 1.8 V arc |
| nand | 5,292 | [Full NAND matrix](../../docs/research/sweeps.md) including three supplies, temperatures and corners |

Use `--start N --limit 1` to replay zero-based case N. Reports are new files.
Each JSON line holds metadata, one full-precision result in SI units, or the
final count. Use `tail -1 "$cache/nand.jsonl"` to see the number of Mirch
comparisons, extra refinements, absolute errors, worst fractions of each
budget and case IDs for replay. Check failures before interpreting maxima.
Each case records errors, model/deck hashes via the manifest and
resolved netlists, and the chosen reference. Reuse an earlier set of ngspice
results via `--reuse FILE`. This verifies the manifest, binary and emitted
ngspice deck hashes. Absolute include paths matter. Use `--emit DIR --emit-only`
for local deck generation without the executables. Every simulation starts
in a fresh process. Elapsed times include trace I/O and validation. They do
not measure production speed or test in-process reuse.

## What the checks establish

* The raw ngspice path retains the upstream cell and transistor wrappers,
  process corner and mismatch includes. Only the two relevant families
  from the chosen section of `sky130.lib.spice` are loaded. The 1 µm scale
  comes from `all.spice`. Both drawn lengths are 150 nm. The NMOS width
  is 650 nm and high-threshold PMOS width is 1 µm. Preserve the cell's
  source/drain order and tie VNB to ground and VPB to the supply.
* [sky130.py](sky130.py) verifies the card hashes, resolves zero statistical
  slopes and emits every coefficient of the two active bins. The widths
  are shared boundaries. ngspice 47's `inpgmod.c` accepts either endpoint
  within 1 nm and searches models in reverse declaration order. Verify the
  resulting .98 NMOS and .89 PMOS bin ranges, BSIM4v5 dispatch and body
  networks via `showmod` in each raw run. The global scale is applied once.
  The flattened inputs spell out the wrapper's zero areas, perimeters,
  source and drain squares and layout distances, and a single finger.
* [cases.py](cases.py) derives the full linear ramp from the table's 20–80%
  input slew. Start from equilibrium, launch at 1 ns and stop at 10 ns.
  Hold the other NAND input high. Observe supply current into Vdd and load
  current through a 0 V sensor into the capacitor. Negative supply energy
  means net energy returned to the source over that edge.
* [measure.py](measure.py) scans accepted points for one crossing in the
  expected direction on every stage, checks initial and final rails within
  1 mV, interpolates delay and slew, and integrates signed supply energy.
  Check integrated load current against C ΔV within 0.01 fC plus 1%.
  Verify Mirch's reported measurements against its trace. With BDF,
  the meter integrates conduction and adds endpoint charge. The trace
  uses trapezoids on interpolated current. On the six anchor cells these
  can differ by more than 10⁻²⁰ C at the default step. Compare **both**
  against the same independent reference and require their difference
  to consume at most 10% of a physical budget, the fraction used for
  reference refinement. Require meter load charge to equal C ΔV within
  10⁻²⁰ C. Repeat the anchors at 2 ps, rtol 10⁻⁶ and atol 10⁻⁸ or
  tighter, explicitly pinning the same integrator. This second run must
  meet the original 10⁻²⁰ C trace check on both branches. The report
  preserves the signed differences on both grids in `meter_trace_C`.

  The mirror uses a
  10 µA source, a controlled copy of the gate voltage and a series DC offset.
  Check 1 µV gate and 10 pA branch-current errors and equal-bias symmetry.
* [check.py](check.py) compares raw and flattened ngspice at 5 ps maximum
  step and relative tolerance 10⁻⁵. Refine the latter to 2 ps and 10⁻⁶.
  If that shift exceeds 10% of any budget, refine again to 0.5 ps and 10⁻⁷.
  Retain all levels. Require both lowering and final refinement to agree
  within 10% of each budget. Mirch defaults here to 10 ps, rtol 10⁻⁴ and
  atol 10⁻⁶. Apply 1 ps plus 0.5% for timing and 0.01 fJ plus 1% for energy.
  Treat published Liberty timing as a characterization cross-check.
* With `--xyce PATH` the anchor or smoke suite also saves a compatibility
  probe. Xyce 7.10.0 reported that BSIM 4.5 was older than its oldest
  supported revision and substituted 4.6.1. It cannot be a same-equations
  reference here. Mirch and ngspice share BSIM4v5 device equations. Their
  agreement checks circuit integration, solver and measurements, and
  cannot independently validate the equations or characterize silicon.

## Characterization and controls

The two inverter simulations drive the measured 9.52062 fF. The NANDs
see 9.12787 fF. The input slew is 53.1329 ps in all six cases. Delays below
are in picoseconds. Each engine uses version 4.5 transistor equations.

| Cell and switching input | Y | Mirch | Refined ngspice 47 | Published Liberty |
|---|---|---:|---:|---:|
| INV A | fall | 51.8875 | 51.8878 | 61.5784 |
| INV A | rise | 97.4911 | 97.4844 | 90.3158 |
| NAND A | fall | 68.1867 | 68.1844 | 79.7753 |
| NAND A | rise | 97.2823 | 97.2758 | 97.0882 |
| NAND B | fall | 70.2054 | 70.2093 | 83.3453 |
| NAND B | rise | 104.4577 | 104.4505 | 104.1672 |

All 147 falling-output schematic delays were shorter than Liberty. On
rising outputs 40 of 147 were shorter. At the inverter anchor a single
positive constant delay correction would worsen the rising discrepancy.
The inputs omit extracted parasitics. This experiment does not identify
the original characterization deck. At the TT mirror's 0.809244544 V
gate bias the output draws 9.93346956, 10 and 10.06651371 µA at −10, 0
and +10 mV drain offset, respectively.

```sh
python3 bench/pdk/controls.py "$cache" "$NGSPICE" > "$cache/controls.json"
```

[Two controls](controls.py) isolate potential errors.

1. A strict half-open interval would pick .89 NMOS and .80 PMOS. Keep
   the same geometry and run just those adjacent bins in ngspice. The
   maximum absolute change in the six anchor delays was 4 × 10⁻¹⁹ s.
   Bin choice cannot explain this picosecond discrepancy.
2. Drive NAND A at TT, 0 °C and 1.7 V with a 10 ps full ramp into 1 fF.
   Set the maximum step to the whole window, use trap, trtol 1, reltol
   10⁻⁵. Read two integrals of the same current from one solve. The final
   capacitor charge change was −1.70001 fC. The `.measure ... integ`
   transcript gave −8.9464 fC, over 268 charge budgets away. The control
   vector `integ(i(vload))` gave −1.71097 fC. This loose setting still
   requires separate timing and energy checks.

## Sweep evidence

Across the full matrix, the [traced checker](check.py) produced 5,292 distinct
NAND deck hashes. Every case passed. An extra reference refinement was needed
on 631. The largest normalized shift in the last two reference runs was 0.09972
budgets. With the 294 Liberty cases, 36 needed that extra refinement. All 26
smoke and ten chain cases passed as well.

| Traced suite | Max delay error (ps) | Max slew error (ps) | Max supply energy error (fJ) | Max fraction of any budget |
|---|---:|---:|---:|---:|
| liberty | 0.01466 | 0.03915 | 0.002802 | 0.1253 |
| nand | 0.02218 | 0.04663 | 0.002854 | 0.1193 |

Three NAND midpoint delays were negative. Replay case 1218 with
`--suite nand --start 1218 --limit 1 --show`. At FF, 0 °C, 1.8 V and 1 fF,
A takes 640 ps to rise. The output crosses 0.9 V about 5.47 ps before A
crosses 0.9 V. Both crossings follow the start of the input ramp.
At the other extreme, case 4458 takes 985.85 ps at SS, 0 °C, 1.7 V and 64 fF.

### Regression replays

Keep the chain edits even when every standalone cell passes. An earlier
feedback detector treated intrinsic charge coupling as a static gate path.
Four inverters passed, five failed, and all ten six- and eight-stage cases
reported Newton stalls. Checking the compact model's DC gate paths restored
those solves without changing tolerances.

A separate stress case tightens the absolute tolerance at the limiting
8 fF NAND point. Here a diffusion node beginning within nanovolts of zero
reverses immediately after the 1 ns input launch. Earlier builds lost
precision in a junction charge difference and stalled at that launch.
A successful run gives about 151.898 ps delay.

```sh
python3 bench/pdk/check.py "$cache" --ngspice "$NGSPICE" --mirch out/mirch-bsim4 \
    --suite nand --start 4434 --limit 1 --step 5 --rtol 1e-6 --atol 1e-8 \
    --report "$cache/tight.jsonl" --show
```

## Ordered load edits

Use [batch.py](batch.py) after the traced check. It consumes a complete
successful reference report from the same suite. Run both engines in
separate trials, each with a fresh Python worker and one simulator process.

```sh
for suite in liberty nand
do
    python3 bench/pdk/batch.py "$cache" mirch out/mirch-bsim4 \
        --suite "$suite" --reference "$cache/$suite.jsonl" --show \
        --step 10000 --rtol .004 --atol 3e-5 --report "$cache/mirch-$suite.json"
    python3 bench/pdk/batch.py "$cache" ngspice "$NGSPICE" \
        --suite "$suite" --reference "$cache/$suite.jsonl" --show \
        --step 50 --rtol 1e-6 --report "$cache/ng-$suite.json"
done
```

Each engine parses a new deck for each seven-load group. The full NAND
matrix has 756 such groups and 4,536 load edits. Mirch applies `Cload.c`
overrides and ngspice uses `alter`. Use `--reload` for a fresh deck per case.
Both check the original request order, delay, slew, signed supply energy,
initial and final levels, load charge and conservation. To catch extra edges
Mirch requests a crossing in the opposite direction. The expected response
is an `incomplete` record with exactly this probe reporting
`no_crossing_in_window`. The driver verifies the remaining probes and solve
status independently. ngspice counts midpoint transitions of the Boolean
output vector. Its crossing-time transcript rounds to six significant digits.
Its charge probes use the control-vector integral. With `--integ`, switching
only to `.measure ... integ` broke eight out of 294 Liberty cases at the
shown settings. At 50 ps, ngspice with reltol 2 × 10⁻⁶ still failed one
Liberty case even with the control-vector integral.

The timer includes Python startup, hash verification and lowering of cached
inputs, deck and script generation, simulator work and reading results.
It excludes network fetch, reference generation, scoring and writing the
final report. The report retains both processes' peak RSS in KiB on Linux.
The controls differ by engine. The measured errors determine admissibility.

## Which load fits a 200 ps delay target?

Take an 80 ps full input ramp, both pins, both polarities and every tested
combination of process, supply and temperature. That makes 108 conditions
per load. In this sweep **8 fF** is the largest tested load meeting the
target. Its worst reference delay was 151.885 ps. The 16, 32 and 64 fF
loads reached 245.149, 430.728 and 801.145 ps, respectively. No assumption
of monotonicity or interpolation between tested loads is needed.

The limiting input was B falling at SS, 0 °C, 1.70 V with A high. Run
these two single-corner experiments with the editable example.

```sh
out/mirch-bsim4 "$cache/examples/nand-limit.cir"
out/mirch-bsim4 "$cache/examples/nand-limit.cir" Cload.c=16f
```

The generated [comparison plan](load.json) asks whether one load is
faster by at least 1 ps and costs at least 1 fJ less. The input midpoint is
identical, so absolute crossing time and delay have the same difference.
Energy is −1.7 V times the supply charge in this experiment.

```sh
python3 tools/decision.py "$cache/examples/load.json" --mirch out/mirch-bsim4 --explain
```

The six solves gave about 93.264 ps and 23.174 fJ in favor of 8 fF. The
three refinement levels are explicit. Failure of any one of them makes the
comparison unavailable. This plan compares two loads at one condition.
It cannot determine the limiting condition across the full matrix.

To repeat the decision across all 108 conditions, use the complete
`nand.jsonl` from the traced checker with the
[comparison helper](../../tools/decision.py). Give every measured delay
twice the larger of its last reference drift and the Mirch deviation.
Reserve another 1 ps at the timing limit. These are empirical numerical
allowances. They do not bound missing parasitics, model error or untested
corners. A missing condition blocks a pass.

```sh
python3 - "$cache/nand.jsonl" <<'PY'
import itertools, json, sys
from tools.decision import worst_limit

expected = list(itertools.product('AB', (True, False), ('tt', 'ss', 'ff'),
                                  (1.70, 1.75, 1.80), (0, 25, 85)))
loads = {2**i: {} for i in range(7)}
with open(sys.argv[1]) as report:
    for row in map(json.loads, report):
        c = row.get('case', {})
        if c.get('cell') != 'nand2' or c['ramp_ps'] != 80:
            continue
        samples = loads[c['load_ff']]
        key = c['pin'], c['rising'], c['corner'], c['vdd'], c['temp_c']
        if key in samples:
            raise ValueError(f'duplicate condition {key}')
        if row['errors'] or 'mirch' not in row:
            samples[key] = None
            continue
        ref = row['reference']
        prior = 'fine' if ref == 'ultra' else 'flat'
        d, p, m = [row['runs'][k]['result']['delay'] for k in (ref, prior, 'mirch')]
        samples[key] = d, 2*max(abs(d-p), abs(d-m))
for load, samples in loads.items():
    answer = worst_limit(samples, expected, at_most=200e-12, reserve=1e-12)
    print(load, 'fF', answer['status'], answer['witness'], answer['headroom'], 's')
PY
```
