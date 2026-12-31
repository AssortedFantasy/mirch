# When does one receiver overtake the other?

Two 100 MHz clocks drive separate RC receivers. The second command
starts 1.1 ns later with a different slew and twice the time constant.
A sense circuit with negligible loading sees the **difference** of the
outputs. When does its input exceed 350 mV for the billionth time?

```sh
make -s -j4 out/mirch
out/mirch tests/regions/skew.cir
python3 tests/regions/check.py out/mirch
```

On the [example](skew.cir), Mirch finds the rising crossing at
9.999999991154658 s and the falling crossing at 9.99999999287232 s.
The first maximum is 571.330281 mV, reached while the second command
is still rising. The [checks](check.py) derive this peak from a
quadratic and the late crossings by summing previous ramps as a
geometric series. At 350 mV, exactly one billion rises occur. At
0 V, the signals start equal and depart. The first positive swing
doesn't count as a rising arrival, leaving 999,999,999 rises.

## Two unrelated grids, one continuous signal

The [regional solver](../../src/regions.cpp) keeps every electrical
region, including the ones no probe reads. Direct point and integral
measurements can use separate grids with a [retry](../differential/README.md)
when subtraction could lose accuracy. Subtracting two peak heights or
two arrival times would answer a different question.

Even two DC-driven `exact-rc` regions can lose precision. The Zepto
Z4-02 [case](check.py) starts two capacitors on 1 TV rails separated
by 2⁻¹⁰ V as parsed. The expected area over 5 ns is −4.8828125 pV·s.
At `d643c49`, subtracting two rounded areas near 5,000 V·s gave
−4.5474735 pV·s. When either leg exceeds the difference in magnitude,
`joint(exact-rc)` forms the differential signal before sampling or
integration. The check also applies a 1 pA load to one of two matched
1 kΩ filters, resolving the resulting 1 nV drop on equal rails.
On unequal rails a 976.5615 nA load cancels all but 1 nV of the
mismatch. The joint solver keeps the load response separate from
the rail until the differential sum, preserving that residual.

For an independent pair of terminals the [observer](../../src/regions_trace.cpp)
first checks the components touching each terminal. An ideal grounded
voltage source fixes the voltage regardless of other loads. A tap with
resistors to ground or fixed drives, grounded capacitors and independent
current sources can also qualify. Each tap can have one varying PWL or
PULSE drive plus DC sources. Kirchhoff's law then gives

```text
tau x' + x = a + b u(t)
```

Here tau is total capacitance divided by total conductance. Zero tau
means an instantaneous divider. Use the actual starting charge under
`init=given`. The rest of each region still has to solve successfully.

On the union of the drive knots the difference is a ramp plus up to two
decaying exponentials. The second derivative can have at most one
isolated zero. Split the first derivative there, isolate its zeros,
then search the resulting monotone arcs in time order. Clip extrema
to the window. Count arrivals on the full arcs and intersect each event
with the closed window. A shared knot contributes at most once.
The method appears as `difference-ramp`.

For point and integral retries on finite ramps, the same responses
let Mirch remove a shared DC component **before** applying the varying
drive. The [test](check.py) deliberately combines a 1 nA current
triangle, 1 Ω resistance and 1 F capacitance with an independent
10¹² V offset. This arithmetic stress case has a 0.51012 nV peak.
In an early trial both joint integration and separate extended-precision
responses returned zero. The translated calculation recovers the peak,
a crossing, a point and both full and narrow integrals. This requires
the small drive to survive input representation in the first place.

When two simple RC taps have identical components, polarity and drive
parameters, their forced responses cancel. The difference is a single
free decay of the starting voltage mismatch. `difference-decay` uses
this identity, including when a late value rounds to zero. A positive
initial mismatch never crosses zero at a finite time.

## Which cycles matter?

For long pulse trains with an exact common period, write the voltage
difference after both commands start as

```text
periodic(t) + A exp(-t/tau_a) - B exp(-t/tau_b)
```

Time here starts at the later launch. Propagating each tap from zero
through one common period gives the offset of its affine return map.
The fixed point determines the periodic part. The two free decays correct
it for the actual initial state.

- **Peaks.** At any fixed phase, only the decays vary from cycle to
  cycle. Their sum has at most one isolated stationary time. Check
  the boundary cycles and the cycles neighboring that time, including
  both ends of any clipped window. For example, drive 1 ms and 2 ms
  receivers with the same 100 MHz pulse. During the first 100 µs the
  difference stays below 23.2 mV. After 1 s it stays under 1 µV.
  Between those windows it reaches **125.00056 mV**. The test checks
  this against a mean-drive calculation with a 3.75 µV ripple bound.
- **Crossings.** Over a block of cycles, bound each free decay's
  change from the first cycle and divide by its time constant to
  bound the change in slope. Skip a block only when these bounds
  preserve the event count and direction on every arc. Otherwise
  split the block. Once the rank falls in a known cycle, solve there.

This is `difference-periodic`. Periods must match as parsed, possibly
after small integer multiples up to 32. The launches must be less than
one common period apart. The solver uses nominal phase durations in
extended precision like the [pulse solver](../pulse/README.md). Individual
breakpoints in a generic solve can round differently. Amplitude and
slope margins account for timing resolution when skipping cycles.
Do a separate check for very narrow windows, near contacts and tiny
differences on a large common voltage. These tests do not certify a
global error bound.

Unrelated schedules can use up to 4,096 finite ramps per source.
Unsupported taps, ambiguous filtered arrivals and exhausted search
budgets leave the original probe for a joint solve. Even a 1 aF
coupling capacitor joins the two example regions. The joint solver
hits the example's deliberate 30-step limit. Before advancing any
finite ramps, the [coupled solver](../../src/extracted.cpp) now
counts the union of actual breakpoints up to its 4,096-piece limit.
On Linux AArch64, adding `Cc a b 1e-18` to this example changed
from 12.9 s at `0d0c0a0` to 7 ms for the same step-limit diagnostic
in a single-process replay. The previous path spent most of that time
advancing modal histories it had to discard. This improves the cost
of declining a long, skewed coupled train. Use `--generic` with
a shorter experiment and a suitable step budget to compare trajectories.
The tests also check a joint inductor jump and a failed unprobed
circuit.

## Script comparison

Supply a base executable and a candidate. This Linux script launches
a fresh Python worker each time. It includes deck generation, simulation,
JSON consumption and shutdown. The sweep changes the first resistor
four times, then undoes the edits. The topology case adds 10 fF between
the receivers and then undoes it, so the middle case needs a joint solve.

```sh
python3 tests/regions/scale.py /path/to/base/mirch out/mirch
```

Seven alternating trials per script on a shared Linux x86-64 machine,
default GCC build, Python 3.12. Both versions ran **ten** fast periods
at default tolerances. A separate joint `--generic` replay at relative
tolerance 1e-7 supplied comparison values. Each time had a 1 ps budget
and each voltage a 50 µV budget. All trials passed. The reference shares
physical inputs and code with the candidates. Use the independent
calculation above for the billion-cycle case.

| Script | Base 5691704, median ms (range) | Composed response, median ms (range) | Worst budget fraction, base / new | Peak child KiB, base / new |
|---|---:|---:|---:|---:|
| One case | 43.13 (40.51–46.34) | 27.69 (26.10–30.65) | .01556 / .00023 | 14,336 / 14,592 |
| Six cases | 123.52 (115.11–137.87) | 30.85 (29.80–35.78) | .02365 / .00033 | 14,336 / 14,080 |
| Coupling edit | 73.79 (70.98–78.91) | 41.62 (39.20–44.42) | .01556 / .00023 | 14,080 / 14,336 |

On the full ten-second example the base run reaches the step limit.
The candidate evaluates the two pulse regions and the continuous
difference with zero transient integration steps.
