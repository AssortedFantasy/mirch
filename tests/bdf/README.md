# Projected charge BDF

The [eleven circuit replays](edges/README.md) cover smooth-source projection,
startup, contact dynamics, missed edges and two unresolved body-charge failures.

Select `method=bdf` in a native `.tran` or checked `tran(...)`, or append
`tran.method=bdf` to a run. Omit the field or select `auto` for the
usual dispatch. These commands run the same circuit with different methods.

```sh
make -j2 out/mirch
out/mirch tests/transient/ring.cir tran.method=bdf
out/mirch tests/transient/ring.cir tran.method=sdirk2
out/mirch --profile tests/transient/ring.cir tran.method=bdf
python3 tests/bdf/check.py out/mirch
```

### Contact currents in passive RC

A contact can carry current even when both endpoints round to the same
voltage. In fixed RC networks with independent sources, BDF and trap use
the low words of unlifted contact voltages in conduction, the KCL scale,
the current defect and sampled readings. They interpolate a requested
drop directly. Subtracting two absolute voltage columns in a saved trace
cannot recover this detail. Ask for the difference directly, for example
`v(tap,gate)` or `i(Rvia)`.

The [parallel-contact test](check.py) compares the two branch currents
with the odd-mode response of a capacitively coupled pair. It also checks
KCL at every recorded sample and power on a reversed branch. For
instantaneous capacitor readings the slope solve uses the low words
too. With resistively isolated voltage drives the capacitor alone can
control the step size. The check uses the exact tail of a one-pole ramp.
See the
[extracted networks](../../bench/spef/README.md) for an end-to-end replay.

### Scheduled samples

For point samples, follow the bracket and the value separately.

1. [Trajectory selection](../../src/trajectory.cpp) calls `Meter::sole_consumer`
   for BDF and trap without tracing. If there are no continuous measurements,
   [`needs_interior`](../../src/meter.hpp) skips the interior grid on steps
   without a pending sample. The meter still sees every endpoint and jump.
   On a step with a request it uses the full grid for the sampling bracket.
   Tracing, shooting warmup and continuous measurements keep the full grid.
2. In [`Observations`](../../src/bdf.cpp), `schedule` selects eligible
   node voltages, voltage differences, branch currents and projected MOS
   drain currents. On each accepted step, `points` evaluates the polynomial
   at the requested instant. A request at a jump takes the incoming value.
3. After `meter.finish()`, `observations.finish(results)` replaces those
   point values and keeps their brackets. SDIRK's
   [`EndpointError`](../../src/step_curvature.hpp) controls step error
   separately.

Compare point-only and average requests in
[`scheduled_samples`](../bdf_quality/check.py). Linear interpolation
between grid points had discarded the higher orders. At 99 ns on a
0–2 V ramp over 100 ns, a 0.05 V³ current law now draws 0.3881196 A
within 0.5 nA. The charge-law test checks dQ/dt separately. The
[series ammeter test](../drain/check.py) compares the projected MOS
current with an explicit branch.

```sh
python3 tools/test.py cli/bdf_quality cli/drain
```

### Sinusoidal drive

With no charge or flux in an R, diode and BJT circuit, each solution
is a static bias. Automatic BDF uses its variable-order interpolant
between those solves. The two-transistor example in consolidated 07.03
took 128 steps, down from 4,022. Its minimum collector voltage changed
by 8 µV. A finer BDF run put that minimum within 9 µV of both results.

For linear RL networks, `fast_rl` compares the conservative cost estimate
ω × ΣL × Σ(1/R) with the cubic step scale. It requires resistive or voltage
return paths and excludes active feedback. It leaves every shunt in the
equations. At 100 kHz and 1 mH in parallel with 100 kΩ, the [regression](check.py)
checks both the first 10 ns time constant and the late amplitude. A
current cutset still needs [instantaneous projection](../corner/README.md).

The [original experiment](../../lab/bdf/README.md) describes the charge
derivative, leading error estimates, PI controller and earlier failures.
The production method uses the normal bias, explicit state and prebias
starts. It solves one endpoint per trial and grows from backward Euler
through order five. Step growth is limited to 1.35. The [winding
checks](../../docs/history/bdf.md#inductors-and-trapezoidal-integration) can temporarily limit the
order to two.

- JSON reports `stats.method=bdf` or `trap`, `control=projected`, the
  configured `order_limit`, `peak_order`, the number of temporary
  reductions to order two (`order_drops`) and the largest
  `scaled_residual` of the accepted Newton endpoints. That ratio must
  be ≤1. It checks the discretized equations before instantaneous
  current projection. It cannot bound global error.
- The shared meter and trace receive the state interpolant at 16 subdivisions
  per accepted step. A constant initial bias can reuse the DC state as
  described in the [latch replay](../../docs/history/bdf.md#compact-latch-hold). Otherwise only the endpoints
  are Newton solves. Interpolation
  can miss an excursion or introduce overshoot. Adding current probes can
  change the grid because the predictor also checks those currents.
- Restart at every source corner. The arriving value wins an exact-time
  observation. When the passive slope network is unavailable, extrapolate
  the jump in the linearized equations over decreasing time scales.
  A voltage jump or a nonlinear current sensor then needs a
  [nonlinear corner solve](../../docs/history/bdf.md#mixed-device-corners).
- The first backward Euler step checks the projected current error
  through resistors as well as the state error. Even a 10 nV drop can
  carry 1 mA through a 10 µΩ wire. Smearing that edge into a long ramp
  can dominate the net energy of a charge and discharge cycle. The
  [regression](check.py) checks the RC current after one time constant
  and compares source work to the independently integrated Joule heat.
  Both updates use the same algebraic voltage equations, so their
  difference has zero forcing on those rows.
- For V/E/H integrals, remove the measured constraint and sum KCL over
  one side of its voltage-source tree. Integrate the conduction interpolant
  by three-point Gaussian quadrature and add the signed change in charge.
  Reevaluate nonlinear charge at interpolated window boundaries. For fixed
  storage, retain small state increments separately from the DC offset.
  If a larger island around that terminal has only fixed capacitors
  crossing its boundary, use their signed `C ΔV` directly. This avoids
  subtracting two large current pulses to recover a small net charge.
  An external conducting path or an unknown terminal prevents that cut.
  The integral sampling count is the number of overlapping BDF steps.
- The regenerative current test follows free feedback terminals. A node
  connected to ground through independent voltage sources already has a
  prescribed voltage. Its KCL sets the supply current, so a small current
  residual there cannot perturb the control voltage. Current controls
  on F and H branches retain their own test. If a finite contact ties
  the controller to a prescribed rail, test the actual voltage motion
  through R times the branch current increment, and check that current
  independently. The [two-pole case](check.py) checks a 400 V bus with
  a local transconductor, 100 fF to ground and feeds from 1 mΩ to 1 Ω.
- Delayed lines, feedback switches, local races, specialized solver flags and
  transient sensitivities cannot select BDF. The usual device probe and
  initialization restrictions apply. No automatic method substitution.

## Automatic selection

For [distributed RC wiring](../../bench/spef/README.md), direct transient
runs at relative tolerance 1e−4 or tighter can use BDF after structural
methods decline. Both ends of each coupling capacitor need ground
capacitance and resistive isolation from the voltage sources. The
[control pair](../spef/check.py) removes a shunt and moves one endpoint
to the driver to check the boundaries.

After structural shortcuts, `method=auto` selects BDF for driven CMOS
with both polarities and capacitive storage (BSIM4, OSDI, explicit C,
Cgs or Cgd). Independent voltage or current drive includes PULSE, PWL
and SIN. The rule is independent of device count and model uniformity.
Buffers, dependent sources, smooth behavioral laws, junction diodes,
bipolar devices and package inductors can share the same trajectory.

Smooth nonlinear behavioral feedback can also use BDF at the default
relative tolerance or tighter. Require a grounded capacitor in the
feedback path, positive fixed RC, grounded voltage drives off the
capacitors and excitation by PWL, PULSE or a released capacitor IC.
Behavioral currents must drive capacitor states. With voltage laws
alone, require a finite maximum step and a DC bias start. This rule
allows `idt` but excludes `ddt`, explicit clocks in the expression,
sensed currents, switching predicates, moving storage and prebias.
Other selection rules can still apply outside this class.

For the wider selection rules and exclusions see [transient controls](../../docs/transient.md#transient-steps-and-initial-state).
Use `--explain` on the actual circuit. Test both sides of each dispatch
condition against the explicit integrators, including the [retention case](../stability/retention.md).

## Earlier experiments

[Case histories, failure analyses and replay commands](../../docs/history/bdf.md)
