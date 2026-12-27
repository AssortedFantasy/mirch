# When is a product safe to capture?

The multiplier changes from 255 × 255 to 255 × 191. Bit 14 should go
low. Suppose we need its voltage to stay below 0.36 V for 20 ps before
the sample and 20 ps after it. Can we sample 400 ps after the changing
input crosses 0.9 V?

At that instant p14 is around **1.33 V**. It briefly exceeds half supply
without reaching the 1.44 V high threshold. Delaying the sample by 50 ps
would give the right bit. Would it give the right word?

```sh
python3 bench/logic/check.py --cases mul8-shuffle --report out/product.json --waves out/logic-waves
awk -F, '$1 == 52790 { print $17 }' out/logic-waves/mul8-shuffle.csv
python3 bench/logic/capture.py out/product.json mul8-shuffle 16 p14
python3 bench/logic/capture.py out/product.json mul8-shuffle 16
```

The independent reference gives four estimated intervals for p14.
They are 207.30–210.32, 325.15–353.88, 445.31–534.70 and
652.62–3170 ps after the input midpoint. Only the last interval is
valid for **all 16 product bits**. It opens when p14 has remained low
for the requested setup time. The closing limit is the end of the
analyzed window minus the hold time.

The example uses zero-based launch indices and a precomputed reference
waveform. Adjust `--setup` and `--hold` in ps. The script takes each
pin's intervals of validity, moves their endpoints inward by the
required setup and hold times and intersects across pins. It reports
one limiting pin at each boundary. Treat the endpoints as numerical
estimates for these thresholds. A real receiver, process variation or
unresolved crossings can change them.

## Adder conditions and budgets

These requirements were fixed before comparing solvers. Inputs are 100 ps ramps
from 0 to 1.8 V, starting after 500 ps at rest. Windows run from each launch
to the next launch, inclusive, with length 1200 + 100n ps for n bits.
The synthetic level 1 devices use explicit 10 fF output and 5 fF stack loads.
The coupled variant adds 0.2 fF between each sum and corresponding carry.
All capacitor voltages, including isolated stack nodes, are specified at t=0.

- Every sum bit and every stage carry must reach its arithmetic rail within
  1 mV by the end of each window.
- Match every 0.9 V crossing direction and count. Report last expected
  direction delay relative to the input midpoint, and 20–80% slew. Allow
  1 ps plus 0.5% of each delay or slew relative to an independently
  refined transient. A stable bit gets no delay.
- Check worst excursions on stable bits against the reference to 5 mV
  including subthreshold glitches. A wrong count still fails.
- Check energy drawn from VDD per window by integrating signed current
  and multiplying by −1.8 V. Allow 0.01 fJ plus 1% per window.
- Require every result. Refine the reference until changes fall below 0.1
  of each budget. If refinement changes a crossing count, report that
  comparison as unresolved.

## Wallace width sweep

Use the same conditions and limits for the unsigned Wallace tree. Allow
1800 + 180n ps per window to accommodate carry propagation across 2n bits.
Observe every product bit, including the highest bit, and require its exact
arithmetic value at every window end. With A high and one B edge per launch
each product bit should transition both ways over four windows. Verify the
entire four-bit truth table before electrical tests. Save the ordinal of
each requested arrival in advance of timed runs and independently validate
that it picks the last arrival at each threshold.

## Run the decks

```sh
out/mirch --logic examples/logic/adder2.cir
python3 bench/logic/adder.py 4 skew --coupled > out/skew.cir
out/mirch --logic out/skew.cir
python3 bench/logic/adder.py 8 carry --multiply > out/product.cir
out/mirch --logic out/product.cir
python3 bench/logic/check.py --cases 2-carry 4-skew-coupled mul4-dense \
  --report out/electrical.json --waves out/electrical
```

The generator builds NAND gates with parallel p channels and stacked n
channels. Each stage beyond the first in the adder needs nine NANDs. The
multiplier forms all pairwise ANDs, compresses triples of equal weight
through parallel layers and ripples the last two rows. The two circuits
use the same 1.8 V devices, including signed drain reversal and channel
length modulation. Initial charge on each midpoint is explicit, even when
both n devices are off. These are synthetic level 1 circuits with fixed
loads. They omit leakage, intrinsic gate and junction charge, body effect,
distributed wires and a finite supply network.

Write `[mul]BITS-PATTERN[-coupled][-xREPEATS]` with widths 2, 4, 8 or 16.
Coupling is available on adders. Let H be the top bit and M the all-ones
word. With A held at M (`carry`) or zero (`quiet`), B goes through
0, 1, 1+H, H, 0. Exchange operands with `swap` or `swapquiet`. The
`dense` case toggles both words from zero to M and back twice. The
`skew` case delays the B ramps 60 ps. In `shuffle` each input bit
flips once per pass through two permutations from seed 19027.
The report saves realized operand pairs, integer answers, units and
windows, active node counts (all internal and output nodes swinging by
at least 180 mV), per-pin events, measurements and errors. Reference CSVs
sample from the first launch every picosecond up to the last window end,
exclusive. Use the report for endpoint values.

### How the checker works

A standalone C++ implementation in `reference.cpp` starts from operand
pairs. It builds a second network in integer indices and integrates all
explicit charges and supply current by classical RK4 at 0.2 then 0.1 ps.
Coupled pairs use a direct two-by-two capacitance inverse. Check the
resulting events and rail voltages against integer arithmetic. The coarse
and fine integrations must agree on counts and requested ranks. Reference
refinement measures observed stability, with no rigorous error bound.

The timed job requests rails, excursions, crossing times and integrated
supply current. On a reconvergent multiplier individual ranks can vary
by pin, window and threshold. The comparison gives every engine the
same last-arrival ordinal determined in advance by the refined reference.
It never supplies times or electrical results. Generating a standalone
dense, skewed or shuffled multiplier also invokes that offline reference.
This race measures the cost of answering **known ordinal queries**.
Finding the last arrival in an unknown pulse train is an additional problem.

A separate audit requests each rising and falling crossing through one
beyond the highest expected count. Missing ordinals must be explicitly
reported. In ngspice and Xyce the audit counts sign changes by reading
the accepted output samples instead. A wrong count fails even when the
final word matches. The audited and timed measurements must agree exactly.
These checks can miss an excursion hidden between accepted samples.
For example, in `mul8-shuffle` the transition (255,255) → (255,191)
makes p14 cross 0.9 V seven times. Its first and last falling arrivals
are about 445 ps apart. The second positive pulse crosses 0.9 V twice
without ever reaching 1.44 V. Each threshold needs its own ordinal.

## 16-bit adder comparison

Mirch `c8eec72`, compiled with the default Makefile, ngspice 47 with
KLU and Xyce 7.10.0 ran on a shared Linux x86-64 host. Each case has
560 transistors and 280 explicit capacitors. The reference simulators
use UIC, IS=1e−30 A and GMIN=1e−20 S to suppress junction currents.
They retain their native integration methods and absolute tolerances.
Xyce FIND/AT uses MINVAL=1e−21 s to avoid accepting a sample up to
1 ps early. Tightening this tolerance left every result unchanged on
four small multiplier decks.

```sh
python3 bench/logic/check.py --mirch out/mirch --revision "$(git rev-parse HEAD)" \
  --cases 16-carry 16-quiet 16-dense 16-skew --repeat 5 \
  --settings logic,1000,.01,.0001 logic,1000,.001,.0001 \
    generic,1000,.01,.0001 generic,1000,.001,.0001 \
    ngspice,1000,.00017 ngspice,1000,.00015 ngspice,1000,.0001 ngspice,1000,.00001 \
    xyce,1000,.002 xyce,1000,.001 xyce,1000,.0002 xyce,1000,.0001 \
  --show --report out/adder-race.json
```

Settings are engine, maximum step in ps, relative tolerance and optional
Mirch absolute tolerance. Install [ngspice and Xyce](../../docs/references.md)
or pass `--refs DIR` to point at an existing pair.
The sweep deliberately includes settings outside budget and exits
nonzero on any failed setting. With the controls above 40 of 48 passed.
The eight failures were excessive errors in S15 or S0 slew, supply energy
or S0 glitch amplitude. For example, ngspice at 0.0001 on `dense` missed
the peak by 35.46 mV. At 0.00001 the error fell to 4.26 mV.

| Stimulus | Mirch logic | Mirch generic | ngspice | Xyce |
|---|---:|---:|---:|---:|
| Carry | 41.3 / .01 | 449.3 / .01 | 182.2 / .00017 | 281.7 / .002 |
| Quiet | 33.9 / .001 | 132.6 / .01 | 80.2 / .00015 | 160.0 / .001 |
| Dense | 37.4 / .001 | 185.4 / .01 | 132.0 / .00001 | 300.7 / .0002 |
| Skew | 47.3 / .01 | 222.7 / .01 | 101.0 / .00017 | 228.4 / .002 |

Entries give median milliseconds and relative tolerance of the fastest
passing setting tested per row. Largest fractions of budget at those
settings were 0.0045, 0.100, 0.932 and 0.878 respectively, rounded up.
Five interleaved fresh processes per setting include Python launch, deck
generation, process startup, solving, parsing and JSON consumption.
The filesystem cache was warm. Reference generation, event audits and
scoring are outside the clock. Each simulator has a 180 s timeout.
OMP and OpenBLAS used one thread. Peak child RSS from getrusage was
18.75 MiB for Mirch and ngspice and 61.5 MiB for Xyce. This includes
a high-water floor inherited from the worker across fork, so equal
values cannot distinguish their actual footprints. The Python workers
reached 57.1 MiB. On the shared host Mirch logic ranged from 38.8 to
52.9 ms for carry and 45.6 to 203.5 ms for skew. Overlapping ranges
preclude a reliable speed claim for the latter.

The first trial on `3cd87ea` exposed an E_BACKWARD failure on
`2-skew` at `generic,5,.0001,.00001` and `16-carry` at
`generic,100,.001,.0001`. Both pass after the tiny-residual guards
and rescaling in `659dad5` and `41593d4`. These are useful regression
cases even though the fast path was unaffected.

## A 16 × 16 multiplier

The Wallace tree contains 10,432 transistors and 5,216 explicit loads.
Ask for all 32 output bits over four windows. On the first `carry`
launch, 236 loaded nodes swing by at least 180 mV. Driving both operands
together raises that count to 3,715.

```sh
python3 bench/logic/check.py --cases mul16-carry mul16-dense --repeat 3 \
  --settings logic,1000,.01,.0001 logic,1000,.001,.0001 \
    ngspice,1000,.0001 ngspice,1000,.00001 xyce,1000,.001 xyce,1000,.0001 \
  --show --report out/product-race.json
```

These are fresh script medians, with the same versions and protocol as
the adder comparison. The three runs at the fastest passing setting
per engine produced the following measurements.

| Stimulus | Mirch logic | ngspice | Xyce |
|---|---:|---:|---:|
| Carry | 69.2 ms | 10.62 s | 42.74 s |
| Dense | 162.0 ms | 31.42 s | 46.55 s |
| Peak child RSS across passing settings | 56.7 MiB | 49.5 MiB | 152.5 MiB |

Mirch used relative tolerance .01 on both, ngspice .0001 and .00001
respectively, Xyce .0001 on both. The worst normalized errors for those
settings were 0.0097, 0.682 and 0.234 respectively, rounded up. Xyce
at .001 missed the p30 slew budget on carry and the p2 excursion budget
on dense. The same excursion failed for ngspice at .0001. All passing
settings also matched the signed crossing counts. The original Xyce
runs predate the MINVAL adjustment. A separate replay of both passing
cases with that adjustment reproduced every measurement.

Timing varied considerably. On carry, Mirch ranged from 67.4 to 70.4 ms
and ngspice from 9.65 to 11.10 s at the settings above. A second
three-run trial at looser ngspice tolerances .00017 on carry and
.000015 on dense also passed, with medians 15.57 and 34.89 s. An
isolated .00017 carry pilot finished in 5.42 s. These shared-host runs
support a large advantage on this specific feed-forward network with
known arrival ordinals. More precise speed ratios would require a
quieter host and finer control sweeps.
