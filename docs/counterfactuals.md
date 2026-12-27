# Counterfactuals for circuit simulation

**Suppose every equation could be solved exactly, for free. What could still
make someone build the wrong thing?**

Take a result you trust. Construct two situations that agree on everything
you checked and call for opposite decisions. Which extra observation would
separate them? If you think no such pair exists, try to prove why. These
examples need only the [base build](../README.md) and a little arithmetic.

## Would you accept a shipment with perfect pairwise test data?

A board uses a pack of three resistors in series across 1 V. At least 70%
of boards must draw 331–333 µA without trimming. Each resistor is either
990 Ω (L) or 1010 Ω (H). The supplier gives you the complete distribution
for **every pair** of positions. LL, LH, HL and HH each occur 25% of the
time. Would it help to simulate a million packs?

Try one pack in the [divider](../bench/fault/divider.mi). `Feed` and
`feed` name different resistors. Current into the source is negative.

```sh
out/mirch run bench/fault/divider.mi --experiment operating \
  dut.Feed.value=990Ohm dut.feed.value=1010Ohm dut.load.value=1010Ohm \
  --ask 'draw = bias.i(supply.p)'
```

Only packs with exactly two H parts pass. Check by dividing 1 V by
2970, 2990, 3010 and 3030 Ω. Now hide any one column of letters in
each shipment below. Each listed pack is equally frequent.

| Shipment | Packs | Fraction passing |
|---|---|---|
| A | LLL, LHH, HLH, HHL | 75% |
| B | HHH, HLL, LHL, LLH | 0% |

Both shipments fit the data. Sampling all three positions independently
predicts 37.5%. The exact range permitted by the data is **0–75%**.
Packs average 1.5 H parts. Each passing pack consumes two.
Mixing A and B achieves every fraction in between.

A [paired timing experiment](../lab/paired/README.md) takes this a step
further. Even every **triple** histogram and both pass rates can hide a
loss of one in six working boards. Try choosing one extra factory reading
before seeing its value. A [million-link string](../lab/paired/bank.md)
needs only seven count classes in one exact yield calculation.

Could a host script bound yield for a mesh given incomplete manufacturing
data, without enumerating every batch? Try returning two populations that
attain the extremes and a short argument that no population can do better.
Which extra production test would settle acceptance? Compare with
[worst-case resistance limits](../bench/tolerance/README.md),
which make no claim about frequency of failure.

## Would the board work if you took the probe off?

A technician sends an entire noise-free output trace of a discharged
[filter](../examples/filter.mi) driven by a 1 V step. The scope probe adds
only 9 pF in parallel. Will the unprobed output reach 500 mV within 250 ns?

| Possible board | Time constant with probe | Half-rise without probe |
|---|---|---|
| 100 kΩ, 1 pF | 100 kΩ × 10 pF = 1 µs | 69.3 ns |
| 50 kΩ, 11 pF | 50 kΩ × 20 pF = 1 µs | 381.2 ns |

The two loaded output voltages agree at **every instant**. Changing the
drive cannot separate them either. Both obey `RC × dVout/dt = Vin − Vout`
with the same product of resistance and total capacitance. For the step,
half-rise takes `RC × ln(2)`. Try all four cases by editing `dut.r` and
`dut.c`. Include the probe in `dut.c` only for the loaded runs.

```sh
out/mirch run examples/filter.mi --experiment charge dut.r=100kOhm dut.c=10pF \
  --ask 'half = crossings(step.v(out), rising=500mV).first'
```

Which of the other results Mirch prints give the boards away?
Could a second voltage trace with a 3 ± 1 pF probe distinguish them?
Now allow an unknown input slew. Find the smallest intervention that works
or [build a pair that defeats it](../lab/observability/README.md).

## Change one more assumption

These are open experiments. Pick one, or replace the assumption nobody
else thought to mention.

- **The caller cannot see the future.** A controller must shut down a
  converter at the first trip. The [sampled meter](../tests/meter/README.md)
  can use later samples to confirm a crossing. Give it two drives identical
  through the decision time, then reverse one. What can a controller commit
  to by that time? Separate honest uncertainty from a prediction that
  borrowed the very future the controller will change.
- **The wire becomes a short.** Join two 1 nF capacitors initially at 1 V
  and 0 V through a positive resistance. Shrink it toward zero. At any
  fixed time after connection the current tends to zero, yet the resistor
  always dissipates 250 pJ in total. Check the stored energy before and
  after. Can a solver skip the pulse, account for the loss and
  still warn that a peak-current limit failed?
- **The slowest case decides the design.** A design must pass at 100
  operating conditions. Stop a [study](../tools/study.md) at 99
  replies. Make the missing case the only failure, then make it another
  pass. Can a second engineer tell from the saved output which conclusions
  are still open? Try a timeout, a missing event and a process restart
  separately.
- **The reader never saw the deck.** Hand someone just the terminal output
  for a capacitor written `1F` in [two dialects](language.md#moving-a-deck).
  Can they tell whether a farad or a femtofarad entered the equations?
  Repeat with plain text read aloud, then with a script consuming JSON.
  Where should a mistaken assumption first become obvious?
- **All the benchmarks pass because the hard work happened outside them.**
  Start a clock when a designer receives a public netlist from another
  tool. Keep the edits needed to reach the first run. Could a second
  person reproduce the answer from the original input? Check one
  [conversion](../tools/import_spice/README.md) that parses successfully
  for a change in physical meaning.
- **The technician gets one more reading.** Which trace needs repair?
  Hide a single open in a tiny [resistor network](../bench/fault/README.md).
  Give the technician one voltage reading, then let them choose just one
  more. Can they distinguish every pair of possible opens? What if they
  can only reach connectors at the edge of the board?

Bring back the smallest pair, the decision it changes and a way to
[replay the test](experiments.md). If an extra observation resolves it,
say who can realistically make that observation and at what cost.
