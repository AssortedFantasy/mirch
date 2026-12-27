# What did the solver actually save?

This table is a historical baseline. See the [common solver follow-up](core-results.md)
for sizing, the transistor bank, adders and connected process models.
The [experiment index](evidence.md) groups studies by engineering question.

These medians in milliseconds come from **one Mirch build, `2bd13ab`**.
Every timed path includes a fresh Python worker, netlist generation, simulator
startup, collection of all requested values and shutdown. The scripts used
warm filesystem caches on shared Linux x86-64 hardware, GCC 13.3 with the
Makefile defaults, Python 3.12, ngspice 47 with KLU and serial Xyce 7.10.0.
The specialized times include recognition, setup and any fallback. Compare
within a row. The linked experiments retain their earlier measurements
with their own build IDs, methods, error budgets and replay instructions.

| Workload | Mirch selected path | Mirch general | ngspice | Xyce |
|---|---:|---:|---:|---:|
| [1,024 RC branches, 2,049 results](../bench/rc/README.md) | 23.42 automatic | 32.09 | 51.59 | 166.91 |
| [100,000-section AC ladder](../tests/ac/README.md) | 186.34 automatic | 257.94 | 1,440.70 | 3,511.65 |
| [One active chain of 1,024](../tests/quotient/README.md) | 33.91 with `--fold` | 521.52 | 151.10 | 260.33 |
| [266 mirror and sizing cases](../bench/cell/README.md) | 56.91 with `--feed` | 245.52 | 232.23 | unmeasured |

**The general method lost on both transistor scripts.** The fast bank run
finds equivalent components behind ideal rails. One coupling capacitor can
break that equivalence. The directed inverter method requires grounded
loads, unidirectional signal flow and an explicit simplified MOS model.
General performance on extracted cells and process cards is an open question.

## Accuracy and spread

Each reported setting passed every required measurement and repetition.
The score is the largest absolute error divided by that measurement's
budget. A score greater than one fails. Memory below is the maximum Linux
simulator child high-water mark in KiB, including inherited pages.
Order within each list follows the table columns.

- **RC.** Five rounds, 50 and 100 ns maximum steps crossed with 1e−3
  and 1e−4 relative tolerances. All 560 scripts across seven paths passed,
  including 170,000 measurements. The fastest medians for the wide deck
  all used 100 ns and 1e−3. Closed-form answers ignore the step setting.
  Ranges in ms were 23.21–25.16, 31.44–32.24, 49.67–52.71 and
  166.34–169.16. Scores were 1.06e−13, 0.296, 0.696 and 0.097.
  Peak KiB were 12,544, 12,544, 17,664 and 67,072.
- **AC.** Three rounds and one frequency. All 24 runs at 10,000 and
  100,000 sections passed. At 100,000 sections the complex errors were
  below 4 nV and 38 pA, against 100 nV and 100 pA limits. Ranges were
  183.65–189.73, 257.42–259.59, 1,428.29–1,454.25 and 3,470–3,518 ms.
  Peak KiB were 104,720, 170,740, 1,785,020 and 896,024.
- **Transistor bank.** Rechecked the earlier sweep's winning controls
  three times each. Use 100 ps and 0.01 for both Mirch methods, 1 ns and
  0.0003 for ngspice, 1 ns and 0.001 for Xyce. Ranges were 33.61–34.22,
  519.35–522.31, 151.04–151.53 and 259.17–261.10 ms. Scores were 0.036,
  0.036, 0.648 and 0.769. Peak KiB were 19,712, 19,712, 25,256 and
  92,160. The faster 135.80 ms ngspice setting at 0.001 missed the error
  budget with a score of 1.585. Those misses remain in the trial log.
- **Sizing.** Five alternating runs per engine, first with `--feed` and
  then with general Mirch. All 5,320 timed cases passed, with a separate
  fresh-case audit. Fast Mirch took 55.99–57.56 ms at score 0.023.
  ngspice took 231.99–233.91 ms at 0.805. General Mirch took
  244.75–249.47 ms at 0.388 against ngspice's 232.69 ms median in that
  pairing. Peak child memory was at most 19,968 KiB.

## Why fewer equations can be enough

- A constant-input RC node can be solved [from its poles](../tests/exact/README.md).
  [Coupled meshes and uniform ladders](../tests/modal/README.md) also
  admit continuous-time answers. One million explicit ladder sections
  took 2.38 s in a single probe at `3ecb7b1`, from deck generation through
  JSON consumption, with 921,332 KiB peak child RSS. An independent inverse
  Laplace calculation checked the half-rise and far voltage within 10 nV.
- [A periodic drive](../tests/pulse/README.md) permits ranking a billion
  crossings without stepping a billion periods. [Explicit synchronization](../tests/parser/README.md)
  removes even the cost of parsing replicas. One active chain among a
  billion declared copies took 38.01 ms median. All switching together
  took 44.01 ms with absolute tolerance 1e−6. The default of 1e−8 reached
  the step limit in the dense case. This is a statement about identical
  trajectories under prescribed rails, with no independent cell variation.
- The [operating-point proof](../tests/dc/README.md) can skip Newton on a
  rail-valued CMOS network. For thousands of full solves, [the ordering
  experiment](../tests/linear/README.md) shows why eliminating a mesh's
  perimeter first can exhaust memory.

## What the numbers leave open

A small error on each design does not guarantee the correct ranking between
designs. A sampled waveform does not certify the absence of a narrow pulse.
The [one-amp current error](numerics.md) illustrates why a passing linear
residual cannot establish physical accuracy. See the [adversarial circuits](../tests/cases/README.md)
and [model coverage](../models/bsim4/README.md) before applying these results.

Three separate experiments use their own inputs and solvers. They establish
no timing claim for the netlist executable. They address [every bit history
on a clamped line](../lab/channel/README.md), [billion-cycle converter
extrema](../lab/periodic/README.md) and [sparse edits in a trillion-section
ladder](../lab/cascade/README.md).

## Replay

For the first two rows use the wide RC comparison and AC ladder commands in
the linked reports. For sizing use both commands with 64 widths, five
repetitions and the fresh-case audit. For the bank set `REFS` to the directory
containing the two executables and run

```sh
python3 tests/quotient/race.py --engines fold generic --count 1024 --settings 100,1e-2 --report out/bank.json
python3 tests/quotient/race.py --refs "$REFS" --engines ngspice xyce --count 1024 --settings 1000,3e-4 1000,1e-3 --report out/refs.json
```

The earlier bank study shows the full tuning grid. Every case uses an
independent two-state integration as its reference. Timings in different
process batches can drift. Rerun the complete comparison after changes to
the controller, device equations or output contract.
