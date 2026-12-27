# How much did the general solver gain?

The [early comparison](results.md) found two transistor scripts where
specialized methods were fast and the general solver lost. The follow-up
uses the combined build at `759dfbb`. All results are specific to the
stated models, script and error limits. Shared Linux x86-64 host, warm
file caches, GCC 13.3, Python 3.12, ngspice 47 with KLU and serial
Xyce 7.10.0. Timed scripts include process startup, deck generation,
solving and consumption of the requested results.

**Settings matter.** A score of 1 means that the worst measurement
exhausted its error budget. Each reported setting had to pass every
measurement and repetition. Equal measured requirements can admit
different time steps or local tolerances in each engine. A setting
that worked on one circuit may fail its neighbor. The recommended
starting point for a new design remains a refinement check.

See the later [connected process replay](../bench/pdk/CONNECTED.md#recent-connected-replay),
[width edits and topology changes](../bench/session/sizing.md) and
[combined checks](integration.md) for subsequent measurements.

## Same workloads as before

| Script | Mirch general, previous settings | Mirch general, tuned | Mirch specialized | ngspice | Xyce |
|---|---:|---:|---:|---:|---:|
| 266 sizing cases | 193.20 | 141.01 | 55.25 | 242.43 | — |
| 1,024 explicit chains | 421.37 | 134.62 | 36.48 | 168.44 | 351.10 |

Times are medians in milliseconds. The general path uses `--generic`.
The old settings for those rows took 245.52 and 521.52 ms on the earlier
revision. The distinction matters most on the bank, where much of the
gain came from discovering how much local error the problem could tolerate.

- [Sizing](../bench/cell/README.md) had five paired runs per control.
  General Mirch moved from 10 ns, 0.01, 1 mV to 10 ns, 0.04, 4 mV.
  The worst budget fractions were 0.387 and 0.595. Automatic replay
  with `--reuse` scored 0.00485 or less. The ngspice medians in those
  three respective pairings were 241.83, 242.43 and 244.21 ms. The
  [raw settings and times](../bench/cell/759dfbb.csv) include failed
  controls and peak memory.
- The [bank](../tests/quotient/README.md) had three runs per setting.
  The 100 ps, 0.01, 10 nV control took 420.64–433.91 ms, score 0.0353.
  General Mirch at 1 ns, 0.1, 100 µV took 132.55–135.54 ms, score 0.369.
  `--fold` at 500 ps, 0.05, 100 µV took 35.58–37.38 ms, score 0.235.
  ngspice took 167.48–173.71 ms, score 0.648, and Xyce took
  344.62–416.64 ms, score 0.769. Both used 1 ns with relative controls
  of 0.0003 and 0.001 respectively. ngspice at 0.001 missed both charge
  and rising time. Peak simulator RSS was 19,968 KiB for both Mirch
  paths, 25,396 for ngspice and 92,928 for Xyce. Engines ran in separate
  batches for this experiment, making it more vulnerable to host load.

## What if all the gates interact?

Each [16-bit adder](../bench/logic/README.md) has stacked transistors,
explicit charge storage and four launch windows. Check arithmetic,
crossing counts, delay, slew, rail error, glitches and supply energy.
The table shows the fastest passing setting tested for each engine and
case. The second column uses the same general settings throughout.
All values are milliseconds.

| Launch pattern | General | Local logic | ngspice | Xyce | General worst score |
|---|---:|---:|---:|---:|---:|
| Carry | 144.85 | 41.06 | 176.12 | 275.96 | 0.557 |
| Quiet | 57.06 | 34.63 | 78.71 | 157.80 | 0.798 |
| Dense | 76.89 | 36.99 | 129.60 | 294.33 | 0.858 |
| Skewed inputs | 88.63 | 46.80 | 99.25 | 222.57 | 0.499 |
| Skewed with coupling | 87.96 | 52.49 | 101.25 | 222.47 | 0.663 |

[All 40 settings](../bench/logic/759dfbb.csv) ran five times in shuffled
order. Each had a separate audit. Seven failed, including a dense-input
glitch error above twelve budgets. Xyce at 0.002 missed the quiet
energy limit. The fastest controls in this table were selected on the
same problems used to measure performance. The small differences on
skewed inputs are particularly sensitive to contention. General Mirch's
slowest skewed trial took 119.99 ms.

## What changes with process models?

These synthetic Level 1 circuits leave out leakage, intrinsic charge
and distributed supplies. [Eight connected SKY130 designs](../bench/pdk/CONNECTED.md)
exercise those costs with bulk BSIM4. At unchanged controls and with
the original input generator, a 1,152-device write fell from 76.13 to
2.87 s. With a faster common reader the same build took 2.44 s against
ngspice's 0.85 s.

A [later replay](../bench/pdk/CONNECTED.md#recent-connected-replay) with
every cell present took 864 and 954 ms in two sets against 855 and 878 ms
for ngspice. Restricting both to four CPUs on the shared host widened
the gap to 1,416 versus 837 ms. Skipping quiet devices
would need evidence covering both their own stored states and the
supply disturbance. See also the [parallel evaluator](../models/bsim4/workers.md)
for the trade between elapsed and CPU time.

## Replay

Use the [combined build](models.md), the executable directory containing
`ngspice-47` and `Xyce-7.10.0` as `refs`, and a fresh output directory.
Set `revision` to the source revision of the executable. The bank reference
and adder commands deliberately include known failures. Inspect the saved
reports and the exit status. Reference generation is outside the timer.

```sh
mkdir -p out
solver=out/mirch-models
revision=$(git rev-parse --short HEAD)
work=$(mktemp -d)
python3 tests/quotient/race.py --mirch "$solver" --revision "$revision" \
  --engines fold generic --count 1024 --settings 100,1e-2 100,1e-3 \
  --report "$work/initial.json"
python3 tests/quotient/race.py --mirch "$solver" --revision "$revision" \
  --engines fold generic --count 1024 --atol 1e-4 \
  --settings 100,1e-2 300,2e-2 500,5e-2 1000,1e-1 --report "$work/tuned.json"
python3 tests/quotient/race.py --refs "$refs" --engines ngspice xyce \
  --count 1024 --settings 1000,3e-4 1000,1e-3 --report "$work/reference.json"
python3 bench/logic/check.py --mirch "$solver" --revision "$revision" --refs "$refs" \
  --cases 16-carry 16-quiet 16-dense 16-skew 16-skew-coupled --repeat 5 \
  --settings logic,1000,.01,.0001 generic,1000,.05,.002 ngspice,1000,.00017 \
  ngspice,1000,.00015 ngspice,1000,.00001 xyce,1000,.002 xyce,1000,.001 \
  xyce,1000,.0002 --show --report "$work/adder.json"
```
