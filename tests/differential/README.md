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
offset. The [coupled corner solve](../corner/README.md#a-load-step-inside-a-feedback-loop)
recovers both the initial 1 mV and the crossing at launch.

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

## Can a small DC residual hide the whole signal?

```sh
out/mirch --generic tests/differential/followers.cir
python3 tests/differential/check.py out/mirch
```

The two [Level 1 followers](followers.cir) start
with zero gate voltages. The first Newton step establishes the gate
drives. The drain currents are then 50 and 18 aA, both below the 1 fA
absolute KCL allowance. Applying the next correction matters.

With a 1 MΩ load and KP = 1 µA/V², the source voltage satisfies
`v = (u − v)² / 2` in volts, where `u` is gate voltage minus threshold.
For 10 and 6 µV of overdrive the difference should be **31.999608 pV**.
At `cbc5735`, changing only the node update floor from 10 to 100 pV
reported **0 V**. Both the original solver and the revised one gave
31.999608 pV. This tests the stated equations at small signal levels.
It says nothing about noise or the accuracy of Level 1 near threshold.

The [check](check.py) also creates five drains where two transconductors cancel
nearly all the conductance of a 0.999999 Ω resistor. Each remaining
conductance is 1/999999 S. The 30 through 34 nA drives leave all five
transistors in saturation, drawing 100 pA each. Thus a drain should
read `(drive − 100 pA) × 999999 Ω`. A 50 aA rounding error in the sum of
ampere-scale currents can move the next correction by about 50 pV.
Different drains can exceed their update limits on successive steps.

The original solver reported `E_CONVERGENCE`. The revision gave all five
voltages within 45 pV of the calculation. Changing the resistors to
exactly 1 Ω removes the return and still gives `E_SINGULAR`.

After three consecutive residual checks pass while Newton updates remain
too large, Mirch holds each voltage already within its update limit for
one trial step. If that step fails the residual test, the rest of that
Newton solve keeps [coupled corrections together](../../docs/history/dc.md#an-off-transmission-gate-driving-an-inverter).
Branch currents and compensated weak-return steps keep their full
corrections before damping. Acceptance still requires a fresh
full Newton correction and all [DC checks](../dc/README.md) together,
including a final solve without temporary shunts. This can help when
several weakly coupled nodes take turns stalling. It cannot guarantee
convergence or bound forward error in an ill-conditioned circuit.

### What if even one drain stalls?

The [one-drain case](cancellation.cir) removes the possibility of
different nodes taking turns. With a 0.9999998 Ω resistor the net return
is 4,999,999 Ω. At 26 nA drive the solution should be **129.4999741 mV**.
Holding settled voltages alone left the first command at `E_CONVERGENCE`.
Replacing only the three branches by their exact equivalent recovered
the prediction. Both now agree within 9 pV.

```sh
out/mirch --generic tests/differential/cancellation.cir
sed '/^Gon/d; /^Goff/d; s/\.9999998$/4999999/' tests/differential/cancellation.cir | out/mirch --generic -
```

For the listed order with individually rounded binary64 branch currents,
`Gon`, `Goff` and `R1` near this root all contribute multiples of 2⁻⁵⁵ A.
That is the spacing at the smallest magnitude, about 0.1295 A. The
nearest multiple to 25.9 nA misses by 5.796 aA. The remaining currents
at 26 nA and 100 pA have much finer spacing. Even this best mismatch
requires about **29.0 pV** of unshunted Newton correction against a
**22.95 pV** limit.

On [supported DC networks](../../docs/history/dc.md#when-the-drop-is-right-and-both-terminals-are-wrong)
containing an active voltage-controlled current source, Mirch now carries
the low parts of resistor and controlled currents into the compensated
node and weak-return sums. It evaluates the voltage difference and the
product or division in extended precision. The Jacobian stays binary64.
Even linear circuits on this path must pass the full update check before
acceptance. This costs extra arithmetic and at least one extra linear
solve. The 128 V [regression](check.py) previously missed by 363 nV
when the small current came first. Compensation alone still missed by
110 pV. With the correction check, both orders agree with the calculation
from the rounded inputs within 1 pV.

### How often did the wrong voltage look converged?

```sh
python3 tests/differential/cancellation.py out/mirch --show
python3 tests/differential/cancellation.py out/mirch --seed 271828 --show
```

The [sweep](cancellation.py) varies transconductance, drive, return and
card order. It uses rational arithmetic on the binary64 inputs to check
a 1 nV absolute error budget. With seed 913226, holding settled nodes
alone gave 405 wrong voltages in 1,200 linear runs. With a saturated
transistor present, 718 of 1,200 failed explicitly and 240 gave a wrong
voltage. These cases informed the fix. The revised solve passed all
2,400 with at most 30 pV absolute error. Seed 271828 passed another
2,400 with at most 27 pV error. This covers a family of single-node
balances. A nearly singular Jacobian or cancellation inside a compact
model can still defeat the check.

## Can a 100 aA drive disappear between two 1 A sources?

```sh
out/mirch --generic tests/differential/sensor.cir
python3 tests/differential/check.py out/mirch
```

The two large sources in the [sensor](sensor.cir) cancel at all times.
The remaining current ramps up in 1 ms and then holds. Its final value
of 100 aA through 1 PΩ gives 100 mV. The 1 fF capacitor sets a one-second
time constant. After the ramp the exact voltage in volts is
`0.1 × (1 − exp(−t) × expm1(0.001) / 0.001)` with t in seconds.
Expect a 50 mV rise near 0.69364722 s and 99.99546 mV at 10 s.

Before compensation reached the transient stages, adding the small
current to 1 A rounded it away. The simulator missed the crossing.
The revised run found it at 0.69364715 s and reported 99.995458 mV.
The [check](check.py) also varies both large currents together and
adds a dark diode, BJT or self-heating resistor to change the evaluator.

A companion test needs **no motion at all**. A 100 aA source drives
0.999999999999999 Ω in parallel with a negative 1 S transconductance.
The entered binary64 resistance implies 100.079991719 mV. Previously
the bias passed, the transient ended at 87.579991709 mV and a 95 mV
fall was reported. Now the start and end both agree within 30 pV
and the crossing is absent.

The two SDIRK stages preserve low parts of branch currents and source
changes. Mixed devices can share these sums even when the DC weak-return
transformation is unavailable. Individual compact models still evaluate
their own currents at their usual precision. Active voltage-controlled
current sources also trigger repeated stage corrections, even in a
linear circuit. Both linear stages start from the accepted state so
identical algebraic equations receive identical treatment. This costs
extra solves and storage. The dynamic test chooses capacitance equal
in SI units to the small net conductance. Rounding the conductance
before cancellation would change the one-second time constant.
