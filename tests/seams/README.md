# Seventeen circuit interactions

Neon supplied four Pass 4 decks against `f659a73`. Carbon combined them
with ten additional tests. Cases 15–17 are Neon's Pass 5 decks against
`3af5f2e`. Run the unchanged circuits with a
[BSIM4 build](../../docs/models.md) and check the answers.

```sh
python3 tests/seams/replay.py out/mirch-models --show
python3 tests/seams/reference.py
# Optional independent half-bridge solve with SciPy
python3 tests/seams/reference.py --bridge LSODA
python3 tests/seams/reference.py --bridge Radau
```

[Replay](replay.py) checks voltage samples through the transition, gradients,
loop response and periodic state. The timeout guards against hangs. These
checks are separate from the [pairwise sweep](../../bench/interactions/README.md).

| Cases | Independent check |
|---|---|
| 01–02 | The derivative of the cosine gives opposite peaks of ±0.2π V. The clipped ramp reaches 1 V at 2 µs. |
| 03–04 | [RK4](reference.py) on the two RC nodes and integral state predicts 70.370 mV at 55 µs. Integrating the winding's flux law predicts 0.556220 V at 2 µs. |
| 05 | Require an impulse diagnostic and verify the charge of a continuous control circuit. |
| 06 | Flyback commutation occurs within one representable time increment. Check both sides and the [discharge law](../magnetics/README.md). |
| 07 | Eliminate the switched node, invert the coupled winding matrix and restart the seven-state ODE at each gate threshold. |
| 08–11 | Compare the bandgap startup, Wilson mirror and two delayed signals with refined Gear solutions. |
| 12–13 | The differential return ratio is 1 mS times the sum of the two load impedances. Equal inputs produce zero common-mode gain even with unequal loads. Its phase is undefined. |
| 14 | Integrate the rectifier voltage and its derivative with respect to load resistance. Check the periodic solution after another five periods. |
| 15 | Differentiate the reduced controller equations with respect to R1. Check both the ordinary solve and the adjoint at 35 µs. |
| 16 | Check the three-phase filter voltage and winding current through startup and commutation. |
| 17 | Check arrival time, internal reflections and both output transitions in a branched transmission line. |

## Pass 5

* **PID.** A voltage copy rounded away part of the error increment
  before differentiation. The adjoint now follows the same increments
  as the ordinary solve and retains the copy equation in reverse.
  [RK4](reference.py) integrates the control loop and its tangent,
  splitting at the command ramps and refining the limiter transitions.
  It predicts 0.95557609 V and 6.053625 µV/Ω at 35 µs.
* **Six-pulse rectifier.** Automatic selection now uses BDF for this
  [filter](../bdf/README.md). Gear at 100 ns and 25 ns maximum steps
  gave 30.747766 and 30.747769 V at 2.9 ms. The replay checks current
  too, since the output capacitor can hide a commutation error.
* **Stub.** The first change at the stub cannot precede 2.2 ns.
  At 10 ns the output is close to zero while the receiver input and
  stub sit at 1.380585 V and 0.768052 V. The replay probes all three.
  [Line tests](../line/README.md) separately exercise a genuine
  transition that would collapse to one arrival time.

For the last two references, retain the devices and sources in the
decks and use ngspice 47 at 27 °C with Gear order 2 and `itl4=200`.
For 16 use `reltol=1e-6 abstol=1e-12 vntol=1e-8 chgtol=1e-18`.
For 17 use `reltol=1e-4 abstol=1e-10 vntol=1e-6 chgtol=1e-15` and
0.75 ps and 0.5 ps maximum steps. The tighter tolerances used for
16 stalled on the line. Interpolate only complete traces. The BSIM4
comparison shares model equations and checks integration and timing.

## Why case 05 must stop

In [the original](cases/05_b_if_idt_parallel_cap.cir) the integrator runs
even while the conditional selects the other output. At 1 µs the integral
of the ramp minus 1 V is −0.5 V·µs. Switching that result onto a 1 nF
capacitor forces a −0.5 V jump and would require an impulse of −0.5 nC.
Mirch returns `E_SWITCH` with no voltage measurement. The control puts
the condition **inside** `idt()`. It gives 125 mV at 1.5 µs and −0.5 nC
from the source over the run. These are different circuits.

## Reference limits

The flyback gives about 3.3656 V at 10 µs with all three methods.
The 16 V, k = 0.988 and 35 V, k = 0.995 variants now also solve with
explicit trap. Their [winding tests](../magnetics/README.md) check both
fluxes and the internal voltage during commutation. The solver still
reports crossings it cannot time within one clock tick.

The mirror replay also shortens both input ramps from 500 ps to 10 ps.
The first inverter's gate draws charge through two 5 fF source overlaps
and two 2 fF drain overlaps. The input source therefore supplies
14 fF × ΔVin − 5 fF × ΔVout − 4 fF × ΔVm1 on the rising ramp. BDF
and trap must recover that charge and the final rail within 30,000
steps. On `24e5d0e` BDF took 111,028 steps here. The
[linear displacement check](../bipolar/README.md#a-fast-edge-at-a-biased-mirror)
reduced this to 1,973.

At 78 µs the half-bridge output was 9.73804 V. The reference was about
9.73805 V. Secondary current is much more sensitive to phase. Agreement
on output voltage does not establish peak current accuracy. The full
half-bridge can exceed the audit's three-second cutoff on one CPU.

### Tight coupling

Replay 19 voltage and secondary-current samples over 80 µs against
the independently reduced ODE. The solver uses its default step budget.

```sh
python3 tests/seams/reference.py --bridge LSODA --rtol 1e-10 --k .999 --load 5 --compare out/mirch
```

The [corrected winding steps](../../docs/history/bdf.md#inductors-and-trapezoidal-integration)
reduced accepted steps versus `24e5d0e` in these local runs. The old
k = 0.999 comparison needed a higher limit to finish. The errors are
sample RMS values, with identical observations in both runs.

| Coupling | Load (Ω) | Steps before → after | Voltage (µV) | Secondary current (mA) |
|---|---|---|---|---|
| .991 | 8 | 402045 → 382143 | 354 → 162 | 3.14 → 1.68 |
| .996 | 3.3 | 693964 → 628095 | 305 → 303 | 21.56 → 19.98 |
| .998 | 5 | 896572 → 823291 | 69.63 → 19.13 | 23.83 → 14.64 |
| .9985 | 6.8 | 968453 → 893442 | 12.73 → 5.81 | 9.44 → 4.87 |
| .999 | 5 | 1036672 → 963940 | 5.13 → 2.22 | 2.54 → 1.21 |

At k = 0.996 the largest sampled voltage error rose from 1.267 mV to
1.272 mV. This case is sensitive to phase and to the reference tolerance.
These are checks of sampled model responses. Refine the time grid and
the ODE reference before drawing conclusions about peaks.

### Reproduce the other references

For the Gear checks use ngspice 47 at 27 °C with `maxord=2 reltol=1e-5
abstol=1e-11 vntol=1e-7 chgtol=1e-17 itl4=200`. Halve the maximum
step from 2 ns for 06, 200 ps for 08, 10 ps for 09 and 2 ps for 10–11.
Interpolate only complete traces. In 06 implement the continuous switch
as a conductance with log interpolation between the off and on values
using 3x²−2x³, where x is the clipped fractional gate voltage. In 09
and 11 move the Level 1 fixed gate capacitances to explicit capacitors.
The models in 08 and 10 share BSIM4 device equations across simulators.
For 03, 04 and 14 the reference integrates the reduced equations
with RK4 at 1 ns and 250 ps.

For the later 42-case campaign see [Exa replays](../exa/README.md).
