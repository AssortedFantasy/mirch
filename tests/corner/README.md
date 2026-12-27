# Voltage jumps from continuous current ramps

A programmed current through an ideal 100 nH inductor rises from 0 to
1 A in 100 µs. The voltage jumps from 0 to **1 mV** at the start of
the ramp because V = L di/dt. A sample 1 ps later already sees the full
millivolt. Linear interpolation between the onset and the first accepted
step used to report 1 µV there. A 500 µV crossing appeared inside a
window starting after the true crossing.

The [load comparison](../decision/launch.cir) exposes the consequence.
A adds a 500 µV bias to 50 nH. B has no bias and 200 nH. The exact
readings are 1 and 2 mV respectively. Several refinements once agreed on
the wrong preference because they shared the interpolated discontinuity.

```sh
out/mirch compare tests/decision/launch.cir \
  --a L1.l=50n Voff.dc=500u --b L1.l=200n Voff.dc=0 --minimize launch 20uV
python3 tests/corner/check.py out/mirch
```

## Computing both sides

On passive networks of R, L, C and independent sources,
[the corner solver](../../src/corner.cpp) separates the limiting values
before integrating past each PWL or PULSE slope change. It never adjusts
the stored capacitor voltages or inductor currents.

- A change in current slope can change the potential of an entire group
  of nodes. Contract every R, C and ideal V edge. Differentiate the sum
  of KCL over each remaining group. Each L contributes a conductance
  1/L between groups and the programmed current derivatives supply the
  right-hand side.
- A change in voltage slope can change the branch currents of ideal
  voltage sources driving capacitors. Write KCL in the change of slope
  on the C and V graph. Capacitors contribute C as conductance. Relative
  voltage slopes are prescribed by the source ramps. One common slope per
  connected component is arbitrary.

A point measurement exactly at the knot retains the arriving value. A
crossing caused by a jump is timed at the knot. The meter integrates the
following segment from the departing value, adding no area for the jump.
The initial point is the chosen preparation. Given-state initialization
already accounts for the initial source slope. Trace CSVs use the first
representable time after a jump for its right limit if there is space
before the next step.

The tests include a smooth shunted RL response and a capacitor loop with
two series capacitors. Explicit level 1 MOS gate capacitances
also enter the capacitor graph. Diodes, voltage-controlled current
sources and level 1 channels with continuous terminal differences have
no instantaneous change in their static current. For inductive jumps
these devices must lie inside a contracted island. Dependent voltage
constraints and nonlinear terminal charges remain outside this solve. Other circuits may still smooth algebraic transitions over a
short restart step. Temporal refinement alone need not resolve them.

## Unresolved observations

The unsupported case changes the ramp driver to a dependent voltage source.
This topology has no exact boundary solve. The SDIRK integrator permits
an algebraic variable to jump in a short step after the breakpoint
when the two stages agree to 0.1% of its increment. Nonlinear charge
also grants additional current tolerance. A changing contact current
can ride on a discontinuity, leaving the two stages farther apart.
For charge-controlled currents, test for a failed ordinary interpolation
check regardless of how closely the stages agree.

If such a current has a point probe strictly inside the first step,
retry to land on the earliest affected probe. The new endpoint must
pass the usual solver checks. The meter sees only accepted values.
For example, sampling the [BSIM4 gate](../../models/bsim4/README.md#short-ramps)
one tick after its ramp starts at 125 ps gives −20.31 µA. In the first trial,
extending the run to 150 ps moved that sample inside an interpolation
interval and the reported value fell to nearly zero. The regression
tests both stop times.

An affected point still inside an unresolved jump, for example at a
dependent voltage source, has status `unresolved_jump`. A threshold crossed
by the change has status `uncertain_crossing` when it can affect the
selected arrival, including a crossing that could move into or out of
the requested window. A missing later crossing is still reported as
missing. The continuous output voltage remains available at the same
instant as the unresolved current.

### Clipped windows

The dependent source in `clipped_windows()` doubles a 1 V/ns ramp.
Charging 0.5 pF draws 1 mA. In the first 10 attoseconds, `i(E1)` therefore
reaches −1 mA and integrates to −10⁻²⁰ C. On `bd828ca` the meter joined
the arriving zero current to the first accepted current across a jump.
It returned −10 µA and −5 × 10⁻²³ C, both with status `ok`.
Run `python3 tests/corner/check.py out/mirch` to check the recovery
with and without a point probe and the dual inductor voltage.

For a voltage or branch current exempted from the restart interpolation
test, SDIRK retries at the first interior boundary of a minimum, maximum
or integral window. Roundoff can erase a biased current ramp's increment
on a shorter step. A biased voltage drive feeding a dependent source can
also lose the increment when stepping resumes. In those cases,
the meter withholds clipped answers with `unresolved_jump`. A complete
sampled extremum needs only the accepted endpoints. For complete affected
intervals an integral uses the two SDIRK stages with weights 1−γ and γ,
preserving the solver's charge or flux quadrature. Other intervals keep
the usual clipped trapezoids. JSON `stats.jump_quadratures` counts these
replacements, which cannot be reconstructed from an accepted-point CSV.
The [adjoint](../../bench/gradients/README.md) applies the same stage weights.
Without stage means an affected nonempty integral returns `unresolved_jump`.

This is a local diagnostic. It does not enclose the interpolation error
for arbitrary smooth or nonlinear waveforms, find hidden pulses, or
bound extrema or integral errors. Refine those measurements separately.

For topologies without an exact corner projection, the restart test
requires a short interval before allowing an algebraic jump. A 1.43 nV
inductor step in [the regression](check.py) produced a scaled defect
of 1.042 independent of the interval width. A smooth-error controller
exhausted all 32 retries. After eight rejections at such a restart the
solver speeds up slow reductions toward the short-interval test. It
stops accelerating once that test applies. The same error and
jump tests still apply. The voltage during the ramp is resolved and the
crossing at the jump stays uncertain.
