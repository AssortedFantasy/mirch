# Which resistor keeps the current monitor quiet?

The [shunt](shunt.cir) sees 100 mA through 1 mΩ on a 400 V bus. Choose
the faster 60 µV trip subject to a 24 µV limit during the first 20 ns of
the surge. The response increases throughout that interval. Only **1 kΩ**
passes. Reversing the question also favors 1 kΩ. It gives less early
feedthrough while still tripping by 208 ns.

```sh
out/mirch compare tests/differential/shunt.cir --vary Rf.r 500 1k \
  --at-most early 24uV --minimize trip 1ns
out/mirch compare tests/differential/shunt.cir --vary Rf.r 500 1k \
  --at-most trip 208ns --minimize early 1uV
out/mirch tests/differential/shunt.cir Vbus.dc=0
python3 tests/differential/check.py out/mirch
```

Both comparisons at `a2e28a3` selected **500 Ω**. The first accepted a
failing design. The second rejected the better filter. Grounding the
bus reversed both decisions, although the voltage across the capacitor
must be identical. Add `--json` to inspect the individual refinement levels.

| Filter | Quantity | Exact | Third solve at `a2e28a3` | Third solve at `2a1fcd6` |
|---|---|---:|---:|---:|
| 500 Ω | Early (µV) | 25.79460 | 21.02216 | 25.79406 |
| 500 Ω | Trip (ns) | 150.89793 | 153.05424 | 150.89869 |
| 1 kΩ | Early (µV) | 13.89332 | 12.35428 | 13.89290 |
| 1 kΩ | Trip (ns) | 196.67083 | 234.98830 | 196.67112 |

## Three different step counts, one interpolation

At 400 V, the default relative allowance on a node is 4 mV, forty
times the entire signal. The first three solves took 5, 6 and 7 steps.
All three had the same samples at 110, 160 and 410 ns. The finer steps
came **after** the decision. At 500 Ω the comparison assigned only
0.05421 aV of empirical numerical uncertainty to a 4.77 µV error.
A low-side run or a trace with an explicit 1 ns cap challenges the
agreement of those three solves.

For an independent check, remove the filter to obtain the open-circuit
drive. It ramps from zero to U = 100 µV in h = 10 ns, ending at 110 ns.
The resistance seen by the capacitor is Rf + 1 mΩ. Let τ be that
resistance times 100 pF. At time t after the ramp,

```text
A = (τ/h) (1 − exp(−h/τ))
V(t) = U (1 − A exp(−t/τ))
early = V(10 ns)
trip = 110 ns + τ ln(A / 0.4)
```

The [check](check.py) also reverses the capacitor while observing only
a floating amplifier output. Another variant grounds the capacitor and
adds a 1 A DC load. The ideal bus clamps its potential, so this changes
initial stored energy and supply current while preserving the filtered
voltage relative to the bus. Checking only capacitor voltage misses this
variant. A separate inductor test exposes an algebraic jump hidden by the
offset. Mirch now withholds the ambiguous reading and crossing.

## Would identical replays catch this?

Run `python3 tests/differential/replay.py out/mirch`. The [script](replay.py)
sends 512 requests with reuse and 512 without it. These are eight distinct
cases repeated 64 times, crossing the two resistances with 0, 12, 48 and
400 V. It compares every reply except statistics, then checks the early
limit and trip deadline separately against the formula above.

Both streams agreed at `a2e28a3`. Six of the eight designs still had one
wrong classification each. Over 512 replies, 192 passed the early limit
incorrectly and 192 failed the deadline incorrectly. At `2a1fcd6` the
streams still agreed and all 1,024 classifications per stream were correct.
The repetitions exercise reuse. They add no new physical coverage.

## Request the difference directly

SDIRK2 now checks voltage differences across resistors, capacitors,
declared gate capacitors and requested differential probes. The scale
uses the actual drop. Adding a new differential probe can refine the
time grid even when the method stays the same. Keep both designs'
observations identical when comparing edits.

Try `out/mirch tests/differential/reference.cir`. The
[reference](reference.cir) is in a separate electrical region. A point
sample or integral can be computed separately on each side. If an SDIRK2
leg has greater magnitude than the resulting difference, Mirch retries
the affected probes at their own scale. In this case both terminals have
[scalar responses](../regions/README.md) and the retry uses
`difference-ramp`. The 400 V reference is removed before adding the
excitation. Other networks may need a joint solve, shown as
`joint(sdirk2)`. The statistics include the first solves and any joint
retry. Separate single-ended requests keep their original grids. Subtracting
them in a script can lose precisely the signal the differential probe saved.

There is a cost. At the default settings the 1 kΩ shunt takes 99 steps
instead of 5. On the [weakly connected RC branch](../charge/weak.cir)
`--generic` takes 1,133 instead of 421 steps while the requested minimum
changes by only 8.3 pV. A future controller could use the sensitivity of
the decision to each drop to recover some of that cost. Local error
checks still cannot exclude [pulses between samples](../../bench/analog/observe/README.md),
or establish comparator accuracy, noise or common-mode rejection in hardware.
