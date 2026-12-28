# Projected charge BDF

Select `method=bdf` in a native `.tran` or checked `tran(...)`, or append
`tran.method=bdf` to a run. Omit the field or select `auto` for the
usual dispatch. These commands run the same circuit with different methods.

```sh
make -j2 out/mirch
out/mirch tests/transient/ring.cir tran.method=bdf
out/mirch --generic tests/transient/ring.cir
python3 tests/bdf/check.py out/mirch
```

The [original experiment](../../lab/bdf/README.md) describes the charge
derivative, leading error estimates, PI controller and earlier failures.
The production method uses the normal bias, explicit state and prebias
starts. It solves one endpoint per trial and grows from backward Euler
through order five. Any inductor, including a coupled or saturating
winding, caps the order at two because BDF3–5 can excite an undamped
oscillation. Step growth is limited to 1.35. This structural check does
not detect every active oscillator. Check phase drift over the full run.

- JSON reports `stats.method=bdf`, `control=projected`, `order_limit`,
  `peak_order` and the largest `scaled_residual` of the accepted Newton
  endpoints. That ratio must be ≤1. It checks the discretized equations
  before instantaneous current projection. It cannot bound global error.
- The shared meter and trace receive the state interpolant at 16 subdivisions
  per accepted step. Only the endpoints are Newton solves. Interpolation
  can miss an excursion or introduce overshoot. Adding current probes can
  change the grid because the predictor also checks those currents.
- Restart at every source corner. The arriving value wins an exact-time
  observation. When the passive slope network is unavailable, extrapolate
  the jump in the linearized equations over decreasing time scales.
  An unresolved limit or a nonlinear voltage jump fails the solve.
- For V/E/H integrals, remove the measured constraint and sum KCL over
  one side of its voltage-source tree. Integrate the conduction interpolant
  by three-point Gaussian quadrature and add the signed change in charge.
  Reevaluate nonlinear charge at interpolated window boundaries. For fixed
  storage, retain small state increments separately from the DC offset.
  The integral sampling count is the number of overlapping BDF steps.
- Delayed lines, SDIRK profiling, local races, specialized solver flags and
  transient sensitivities cannot select BDF. The usual device probe and
  initialization restrictions apply. No automatic method substitution.

## Evidence

The focused test checks an RC half-rise and delivered energy, a floating
sensor at a ramp, a 10 as clipped integral, trace order, a missing crossing,
and two regenerative seeds against exponential growth. The common-mode
case starts only 2 nV apart. The expected 100 mV separation occurs at
`ln(0.1 / 2e-9) ns`.

From base `e989348`, replay the [powered 4×4
multiplier](../../bench/pdk/MULTIPLIER.md) using the same model kit,
power-up and Gear reference as the lab. Append `tran.method=bdf` to the
Mirch runs. With trial and fine controls I observed 2,449 and 3,509 steps.
Against 0.25 ps Gear the largest bit differences were 3.302 and 3.335 fs,
sample differences 0.521 and 0.336 µV, and supply charge differences
0.105 and 0.022 aC, rounded up. Halving the reference grid itself moved
a bit by 8.744 fs. Both runs share the device equations with Gear.

The equilibrium 4×4 launch at default tolerances exposed a failure
in the first BDF implementation. At 50.00024 ps the current prediction stayed below its
acceptance threshold but above the PI target. Each smaller step amplified
charge noise until Newton stalled. A passing current check alone no longer
shrinks the next step. Rejections still require a smaller step. Retrying
the DC launch took 2,816 steps with 16 rejections and −42.7196 fC.

An unrelated knot one tick before the end of a 12→13 V ramp can put
two identical rounded samples across a charging capacitor. Keep each
original source slope through unrelated events, impose the voltage
increment in Newton and check absolute KVL again. The regression now
recovers −2 pA through a 1 pF load behind a gain of two, then zero
immediately after the ramp. On nonlinear feedback paths, predicting
static KCL directly avoids mistaking the curvature of a clamping diode
for an error in the net current. A compact gate's roundoff check also
accounts for the other terminals participating in its charge law.

These measurements do not establish a general speed or accuracy ratio.
A closed-loop 500 kHz switching converter exhausted one million steps
before 25 µs of an 84 µs run, and a compact SRAM read could fail Newton
under tighter controls. After these changes the converter completed in
611,823 steps. On the FF four-cell read with three access fins and
`rtol=1e-5`, an offset of 36.5625 mV retained the zero. At 36.6064453125 mV
it flipped. Keep a converged reference and compare the measurements that
affect the design.

### Predicting quiet devices

The [CMG 107 tangent predictor](../transient/README.md#predicting-quiet-cmg-devices)
can form the first Newton correction when there are at least two
accepted points after a restart. Both acceptance paths require a new
physical stamp after that correction. Projection still uses the last
factored matrix, which may contain predicted slopes. Check on a different
carry path and against Gear, including charge.

For the [multiplier replay](../../bench/pdk/MULTIPLIER.md#replay), use
`--method bdf --controls trial --b 15` with one allowed logical CPU.
Two fresh CLI pairs in AB, BA order against projected BDF before CMG prediction
with the same device adapter took 3.40 and 3.73 s without
prediction and 3.09 and 2.97 s with it. Timers include deck generation
through JSON consumption. Peak child RSS was 24 MiB including the
launcher. Steps changed from 1,780 to 1,779 with 19 rejections each.
Newton iterations **increased** from 3,973 to 3,986. Maximum changes
were 0.0067 fs for a bit time, 0.030 µV for voltage and 0.0037 aC for
rail charge. A four-CPU pair took 1.54 → 1.57 s despite CPU time
falling from 4.09 to 3.61 s. The default equilibrium-start profile
failed Newton just after 50 ps in both versions. With both the corrected
step controller and the predictor enabled, the default launch completed
in 2,825 steps with 17 rejections and −42.7196 fC. The powered trial
and fine replays took 2,449 and 3,511 steps. The largest discrepancies
against refined Gear were 3.34 fs on bit times and 0.106 aC on charge.

With `--power-up --controls trial fine` and the two ngspice Gear grids,
both B=15 and B=9 passed. Worst differences from finer Gear across
all four runs were 3.66 fs for a bit, 11.53 µV for extrema, 0.52 µV
for samples and 0.314 aC for rail charge. Halving the Gear grid alone
moved a bit by up to 12.38 fs. Neither comparison tests model fidelity.
