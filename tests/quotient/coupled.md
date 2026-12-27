# Which receiver sees the strike?

A single input drives 4,096 receivers through a shared 1 Ω resistor.
Each receiver has a 1 kΩ feed and 1 pF to ground. The first receiver couples
to every other receiver through 2 fF. Among the others, adjacent receivers
share an irregular chain of 7–17 fF capacitors. Ramp the input to 1 V in
100 ps. In the same interval, ramp an injected current at the first
receiver to 500 µA. Hold both until 2 ns.

At 2 ns the struck receiver reads 413.69 mV and the last reads 318.11 mV.
A detector set to 400 mV distinguishes them. The grounded capacitances and
the 4,095 couplings to the struck node all matter. The irregular couplings
among the other receivers carry zero current throughout this particular
experiment. Can we establish that before taking a single time step?

## What the solver checks

The first pass of [`--fold`](../../src/quotient.cpp) looks for an **external
equitable partition**. Every node in a class must have the same electrical
response to each other class when voltages are equal within each class.

- Give every retained terminal its own class. These include voltage sources,
  inductor terminals, control inputs of G elements, gate/source/body terminals
  of level 1 MOS devices and all terminals of other transistor models. Keep
  branch currents and private states distinct. Pin both ends of a nonzero
  capacitor initial condition.
- For each remaining node require a resistive path to a retained terminal or
  ground. Count incident laws by orientation, parameters and destination
  class. Compare injected current waveforms independently at each end. A
  current source can break symmetry even inside a class.
- [Refine](../../src/quotient_refine.hpp) until the counts agree. Each edge
  adds its weight at the neighbor and subtracts it on the diagonal. Thus
  internal edges of a class cancel when they see equal voltages. Once a
  class has been processed and then splits, processing the smaller half
  suffices because the two sums must equal the previous sum.
- Sum capacitances exactly in units of 2⁻¹⁰⁷⁴ F. For resistances written as
  `m × 2^e` with normalized binary significand `m`, sum weights `2^-e` exactly
  within each significand. This avoids comparing rounded reciprocals.
  The exact arithmetic applies to testing equality of parsed coefficients.
  The projected circuit still uses ordinary floating-point stamps.

At equal voltages, KCL agrees separately at every member of a class. Summing
those rows in the reduced circuit retains the aggregate current at every
port. The voltage on a shared supply is still solved.

**Why can we discard a difference mode?** Hold the retained voltages fixed
as functions of time. For two interior solutions with difference `z`, the
difference energy `zᵀ C z / 2` has derivative at most `−zᵀ G z`. The
resistive path test makes `G` positive definite. Diodes are monotone. At
fixed gate, source and body the level 1 drain slope is nonnegative even
under reversal. Prescribed currents and controlled drives cancel. DC
initialization is unique under those boundary conditions. Explicit initial
capacitor voltages also give zero initial difference energy. Thus there
is no independent interior trajectory to lose. The surrounding circuit
can still have multiple operating points.

## Independent check

In the fixture let `N` count all receivers, `R` be 1 kΩ, `Rs` the shared
resistance, `C` be 1 pF and `Cc` be 2 fF. Sum all receiver KCL rows, then
subtract a remote row from the struck row. With `x` the mean voltage,
`d` the struck-minus-remote voltage, `T = R + N Rs`, and `I` the injection,

```text
T C x' + x          = Vin + T I / N
R (C + N Cc) d' + d = R I
i(V1)                = N (x − Vin) / T
```

All remote rows satisfy these equations with voltage `x − d/N`, including
the irregular end nodes. The struck voltage is `x + (N−1)d/N`. Integrate
the first equation to obtain signed supply charge. The
[script](coupled.py) uses the closed forms and requires 50 µV for each
of the three voltage observations and 100 ppm for both current and charge.

## Measurements and replay

Five interleaved repeats on a shared Linux x86-64 host, GCC 13.3 default
build and Python 3.12, warm filesystem caches. Each script starts a fresh
Python worker, constructs the deck, runs one simulator process and checks
every result. Sweep and edit scripts use `--stream --reuse`. All use
`rtol=1e-4 maxstep=50p`. Medians are milliseconds. The previous build
had the same source tree as the initial public release.

| Script | Previous `--fold` | `--generic` | New `--fold` [range] | Reduced unknowns |
|---|---:|---:|---:|---:|
| Cold | 341.03 | 324.70 | 48.71 [46.99, 53.32] | 5 |
| Rs at 1, 0.5, 4, 1 Ω | 1167.54 | 1181.27 | 53.18 [51.16, 72.95] | 5 |
| Add one receiver and undo | 858.91 | 863.41 | 66.10 [63.67, 78.50] | 5 |
| Replace one 2 fF coupling by two 1 fF | 318.82 | 315.01 | 45.98 [44.05, 49.85] | 5 |
| Replace one 1 kΩ feed by 1.5 kΩ and 3 kΩ in parallel | 310.14 | 310.30 | 316.84 [312.78, 320.04] | 4099 |

All checks passed. The largest error consumed 0.121 of a budget or less.
Peak child RSS across the first four scripts was 21,240 KiB for the new
path, 165,132 KiB for generic and 165,020 KiB previously, including
inherited pages. In the last script the two resistor significands differ
from that of 1 kΩ. The resulting distinction propagates along the coupling
chain. All 4,099 unknowns remain and the new path used 116,040 KiB.
An earlier attempt counting capacitor values separately also missed the
split capacitor. Adding even 10⁻⁴⁰ F to just one coupling correctly
removes the equality proof in the regression test.

```sh
make -s -j4 out/mirch out/check-quotient
out/check-quotient
python3 tests/quotient/check.py out/mirch
python3 tests/quotient/coupled.py --count 4096 --repeat 5 --report out/coupled.json
```

Add `--before PATH` to include an older binary, built here from the tree
of `5691704` against the first implementation with exact capacitance sums. The report preserves
individual measurements, timings, step counts, failures and binary hashes.

For the [combined build](../../docs/models.md) with the 111 module, run
`python3 tests/quotient/compact.py out/models/bin/solver out/models/bsimcmg.osdi`.
Four coupled loads on a [mixed buffer](../../models/mixed/buffer.cir)
reduce 22 unknowns to 19. One resistor edit restores all 22. The check
compares four threshold times, two supply charges and a receiver voltage
against the full equations. The ten private
contact nodes stay distinct. This exercises projection and undo, with
the same transistor equations in both runs.
