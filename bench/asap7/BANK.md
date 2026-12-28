# Which cell loses its bit when the word line opens?

A 16 × 224 checkerboard has 3,584 cells, 21,504 BSIM-CMG 107 transistors
and **100,356 unknowns**. One cell changes state. The
[driver](bank.py) checks both sides of every latch, including the other
3,360 cells whose word lines stay low. A [shared-supply test](bank_guard.py)
shows why a good sense voltage can still hide a destructive read.

## Replay

Use the [all-corners ASAP7 kit and OSDI build](SRAM.md#reproduce).
The first check below needs only Python. Every large run is opt-in.
The default is one unreduced 16 × 24 bank with 10,756 unknowns. Use
`--mirch FILE` or `--process DIR` to change the solver or kit path.

```sh
python3 -m unittest bench.asap7.test_bank
python3 bench/asap7/bank.py --columns 3 --mode both
python3 bench/asap7/bank.py --ngspice out/references/bin/ngspice-47 --json
python3 bench/asap7/bank.py --columns 224 --mode both --json
python3 bench/asap7/bank_guard.py --case feed --ngspice out/references/bin/ngspice-47
python3 bench/asap7/bank_guard.py --case supplies
```

Without `--ngspice`, the checks use stored values from ngspice 47 KLU.
The module hash must match the pinned build. The runner reports the deck
and library digests. A missing result, failed solve, or failed comparison
returns a nonzero exit status.

## Predict the read

Start with the [four-cell sizing trial](SRAM.md) at FF, 27 °C and 770 mV.
Each 21 nm RVT latch has one fin per inverter transistor. The left node
starts high on even row-plus-column parity. Every bit line has 16 taps of
0.75 fF and 15 equal segments totalling 80 Ω. These are assumed distributed
loads. This experiment has no layout extraction or silicon data.

Prebias both storage nodes and both bit-line taps at every cell, release
clamp currents over 5 ps, then select the far row from 15 to 105 ps with
5 ps ramps. Read the signed near-end bit-line difference at 105 ps. Positive
means the expected high side is higher. Inspect retention again at 165 ps.
A wider access transistor can lift the low node enough to turn on the
opposite pull-down. The threshold edits on that inverter favor a flip.

| Column (zero-based) | Access fins | Both threshold edits on selected cell | Sense, mV | Initially low node at 165 ps |
| --- | ---: | ---: | ---: | --- |
| Even, except last | 1 | −45 mV | +225.99 | Low |
| Odd, except last | 3 | none | +301.24 | Low |
| Last | 3 | −45 mV | −62.69 | High |

The [ngspice deck](bank_ref.py) numbers cells from the opposite end,
maps the two polarities to signed model fields and obtains clamp currents
from its own DC solve. It shares the compiled transistor equations. Gear
step ceilings of 0.1 and 0.05 ps moved any checked voltage by at most
27.3 µV and delivered rail charge by 0.025 aC per column. Mirch must
match the refined peak, sense and selected final pair within 0.5 mV,
and total rail charge within 0.5 aC times column count. Each final storage
node must be within 10 mV of the predicted rail. Each idle differential
minimum and each selected pre-read differential must exceed 90% of VDD.

## What can be skipped?

An ideal supply and ideal word line impose voltages regardless of current.
Cut there and the column equations are independent. Equal columns with
equal initial conditions have the same trajectory up to left-right
exchange. Keep all 16 cells per column, including off-state capacitance
and leakage. Solve three columns separately and sum delivered charge
with multiplicities `n//2`, `(n-1)//2` and one. The representative mode
visits only these three columns. It applies only to this generator.
`--mode both` also checks the reconstructed extrema, initial margins,
final pairs and sense voltages against **every** column of the full solve.

One run per size with solver revision `47fcc29`, six logical CPUs, BDF,
1 ps ceiling and rtol 0.001. Times in seconds include deck generation,
launch, solve and result checks within each mode. JSON `seconds` also
includes setup and the cross-check, excluding optional ngspice replays.
Peak child RSS covers both modes on Linux. To reproduce, run
`taskset -c 0-5 python3 bench/asap7/bank.py --mode both --columns N --json`.

| N | Unknowns | Full s | Three columns s | Peak KiB | Max reconstructed difference, µV | Rail charge difference, aC |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 1,348 | 0.352 | 0.340 | 22,272 | 7.62 | 0.021 |
| 24 | 10,756 | 2.718 | 0.362 | 33,364 | 2.74 | 0.127 |
| 224 | 100,356 | 30.405 | 0.360 | 234,092 | 2.79 | 1.032 |

The largest full solve returned 13.4234 fC and only column 223 flipped.
Maximum selected voltage error against Gear was 27.3 µV. From 24 to 224
columns, accepted steps rose only from 766 to 770 while factored columns
rose from 5,195,103 to 48,924,395. These are shared-host samples with
filesystem caching. They establish neither a general solver speedup nor
accuracy outside this experiment.

For a breakdown, append `--profile` to the full run. On a build with
BDF profiling, the 224-column case spent 10.65 s in device evaluation
and stamps, 8.63 s in linear work, 0.18 s in startup and 7.71 s elsewhere.
The 24-column counterpart spent 1.15 s in devices and 0.54 s in linear
work. The linear cost grew 16-fold for a 9.3-fold increase in width.
Even a free compact-device evaluator would leave more than half the
larger run. The profile counts 14,201,391 OSDI predictions and 1,850
linear calls. Profiled times are separate from the base revision above.

## One resistor breaks the shortcut

Give the supply a 500 Ω feed and change both selected-cell threshold
edits in the shifted columns to −35.48 mV. Keep all 16 rows. The last
column alone senses **+256.14 mV** and retains the low at 0.489 µV. Connect
the other two columns behind the same feed and it still senses **+241.55 mV**
but the low ends at **769.992 mV**. The changing shared rail couples the
three latch systems. Both decisions survive a 0.5 ps ceiling with rtol
0.0001 and a separate 0.05 ps Gear replay. This deliberately near-boundary
case rules out inferring retention from the sign of the sense voltage.

The supplies guard instead splits the same *ideal* source or inserts three
zero-volt ammeters. KCL requires the summed charge to agree. On the base
revision, the split case failed the backward-error check at row 198 during
startup. Retrying the sparse ordering recovered all three variants with
delivered charge within 0.0002 aC of one another.
