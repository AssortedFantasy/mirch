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
these devices must lie inside a contracted island for this shortcut.

## A continuous attosecond transient

A 1 µH winding in parallel with 1 TΩ obeys
`(L/R) dv/dt + v = L dI/dt`. The time constant is 1 as. A 0 to 1 mA
ramp in 10 ns gives 63.212 mV after 1 as, 100 mV at the corner and
36.788 mV another 1 as later. The check samples both edges, then
reverses the drive, adds a 1 A bias and splits the return resistor.

At 1 mA a single current ulp across 1 TΩ is about 0.22 µV. Repeatedly
correcting that rounded difference once stalled SDIRK2 and BDF.
For a ramp-driven winding node with a fixed resistive return, the
[correction](../../src/winding_kcl.hpp) now balances changes in branch
currents against source slope times step length. The absolute endpoint
KCL check still applies. SDIRK2 also keeps its interpolation test on
these continuous voltages even when both stages land past the decay.
This path covers passive linear RL networks with affine sources between
knots. It excludes switching and time-dependent inductance.

## A floating FinFET tank

The Ronna 06 reproducer drives a cross-coupled CMG 107 pair from two
2 nH windings. A 400 µA ideal tail and a current kick impose
`Ia + Ib = 400 µA − Ikick` when body current is negligible. With
`Lparallel = 1/(1/La + 1/Lb)`, differentiating gives

```text
Lparallel (Va/La + Vb/Lb) = Vrail + Lparallel dIkick/dt.
```

The 0.7 V rail and a triangular 200 µA kick predict **0.720 V** from
0 to 10 ps, **0.695 V** from 10 to 50 ps and **0.700 V** thereafter.
The differential 2 pF capacitor holds its voltage across each jump.
The bare differential period is `2π sqrt((La + Lb) C)`, about 562 ps.
This is a check on the small transient response. It does not establish
sustained oscillation.

At `afbe1b5` the first 100 SDIRK2 steps covered only 2.98e−20 s.
The interpolation test treated the common shift as a change in stored
state. Shrinking the interval eventually amplified charge roundoff.
For a PWL or PULSE current ramp the [corner solver](../../src/corner.cpp)
now tries translating drain, gate, source and both intrinsic contact
potentials together, leaving the contact drops fixed. It checks the
[device stamp](../../src/osdi.cpp) at both sides for two independent
intrinsic charges, unchanged terminal charges and contact currents,
zero body charge and negligible body leakage and conductance. The
leakage budget is one machine epsilon times the sum of absolute drain
and source currents, including a conductance test over at least 1 V.
Failure leaves the original state for the ordinary solver. The stages
always retain the full device equations. A resolved substrate path
can still make a different circuit hard to advance.

Run the [optional checks](cmg.py) with an [ASAP7 process](../../docs/pdk.md)
prepared with `--all-corners` and the CMG 107 module.

```sh
MIRCH_THREADS=1 python3 tests/corner/cmg.py out/process/asap7-corners
```

The original 2 ns case took 1,850 accepted and five rejected SDIRK2
steps. The positive output ranged from 0.6994289634 to 0.7005805577 V
over the final nanosecond. At `rtol=1e-7 atol=1e-10`, rising differential
crossings gave periods of 562.0920 ps (SDIRK2), 562.0931 ps (BDF)
and 562.0924 ps (trapezoidal). All three use the same corner calculation.
The test also changes one winding to 3 nH, reverses the kick and adds
gate-to-body capacitance. The last change must suppress the jump.
A separate ngspice 47 Gear 2 run with the same OSDI module and a
0.1 ps maximum step stopped at 1 fs with a timestep error.

## A load step inside a feedback loop

A 0.3 A load ramps to 1.5 A in 100 ns. Between the load and the
supply lies 4.7 µH. Between it and a charged 31 µF capacitor lies
0.35 nH of series inductance. Both currents are continuous, so DCR
and ESR drops are continuous too. The change in current slope sees
the **parallel** inductance. Expect an immediate output change of

```text
−(1.2 A / 100 ns) / (1 / 4.7 µH + 1 / 0.35 nH) = −4.19968726 mV
```

In [feedback()](check.py) the gain of 14 moves the amplifier output
and the other end of its lead capacitor by +58.79562 mV. The new clamp
and resistor currents require −14.58979 µA from the amplifier branch.
The test checks both PWL and PULSE, including the first sample one tick
after the edge, the crossing and the last entry into the settled band.

For an inductive cutset with controlled sources, Mirch solves a coupled
system at the knot. Keep every capacitor drop and inductor current fixed.
Each connected C and independent V component can shift as a whole.
Use the remaining node variables for changes in relative voltage slope.
Use each L branch for a change in current slope and each voltage source
branch for its change in current. Subtract the arriving circuit equations
from the departing ones and solve with the device Jacobian. One redundant
KCL equation per floating island becomes the derivative of the island's
total current. A controlled source forcing a capacitor voltage step can
require an impulse, so a singular boundary solve fails explicitly.

This path covers fixed RLC including mutual coupling, independent
PWL/PULSE sources, E/G/F/H, junctions and level 1 MOS with constant gate
capacitance. Each G/F output, diode and MOS channel must stay within a
single island connected by R, C and voltage output branches. More general
dependent voltage loops can make the boundary system singular. The stage
adjoint retains its separate short-step quadrature. Compact internal
charge and smoothly varying storage need additional projection equations.

At `e989348`, two closed-loop 500 kHz buck variants with this load and
ESL stopped at 65 µs with `E_TIME_RESOLUTION` or `E_NEWTON`. Replays
with the coupled solve reached 84 and 70 µs respectively. Both measured
−4.19968726 mV at launch. The regression above isolates the mechanism
without requiring either private deck. Adding a rail capacitor changes
the circuit. Even 200 pF makes the output voltage continuous and gives
a local 0.35 nH LC frequency of about 602 MHz before loading and damping.

The [adjacent-knot regression](check.py) forces an accepted step one
representable timestamp long. Subtracting rounded endpoint currents
can erase that entire increment. On short steps preserve the sum of
inductor current increments from the programmed current slope. Check
the physical KCL again at the rounded endpoint as usual.

## Buffered capacitors

A voltage-controlled voltage source (E) can join the capacitor slope
network when a path of capacitors or ideal voltage sources connects its
control pins. Differentiate the voltage constraint while keeping the
control port open. A chain of such sources can also be resolved from
its input, in either declaration order. This supplies the current of
the driver and the [capacitor](../current/README.md#capacitor-current-and-charge).
At 1 GHz, a 1 V sine driving a 1 pF capacitor through a gain of two
requires 12.56637 mA peak. Its instantaneous current vanishes a quarter
cycle after launch even if an unrelated source introduces a corner there.

## Sinusoidal drive through a controlled source

A 100 kHz sine across 1 nF draws 628.318531 µA per volt of peak
amplitude as it passes through zero. With a 100 Ω parallel load the
source supplies 10 mA per volt at the voltage peak instead. In the
dual circuit a 10 mA peak sine through 1 mH gives **2π V** at launch
and **4π V** peak to peak. At `e0ede08` SDIRK2 ran out of representable
time near the E or H branch current zero. G driving L stalled in Newton
and BDF failed to recover the initial voltage. Even the independent
I and L pair could fail shooting with `E_SENSITIVITY`.

Run `python3 tools/test.py cli/corner` for all three transient methods
and driven shooting. The original E, H and B voltage gains are 1, 2
and 2. The 50 µs auto runs report 1.999994 V, 4.000000 V and 3.999999 V
peak to peak, respectively. G, F, B and independent current drive give
12.566370 V. The checks also compare signed point samples and both
ends of a shooting cycle. Adding an RC control pole at the drive
frequency gives the same steady voltage as shunting the directly
driven coil with 628.318531 Ω. Both start at π V in steady state.
Only the unshunted coil requires a voltage correction.

For fixed linear RLC networks with SIN excitation, the
[solver](../../src/corner.cpp) differentiates the storage-free equations,
including resistive controls and current sensors. It keeps the original
stage currents and voltages for charge and flux integration. To recover
instantaneous samples it solves for slopes and algebraic corrections
together. A correction can shift a capacitor component as a whole or
change a branch current when the static constraints are insensitive
to that coordinate. The same sparse matrix serves both stages, source
corners, shooting restarts and the homogeneous orbit tangent.

At `ffb58ce` adding a 1 pF input capacitor to the E buffer with a
series 0 V output probe made the slope system singular. Neither
voltage branch alone closes the output capacitor loop. Summing
differentiated KCL over the full component cancels both unknown
branch-current derivatives. The measured launch current is
1.2566370614 mA, with opposite sign for a reversed probe.

A series 100 Ω resistor translates with the winding terminal. The
additional 1 V in quadrature gives 12.72453 V peak to peak for the
pair. The solver contracts resistors and ideal voltage constraints
when identifying these shared shifts. More general combinations
of coupled algebraic jumps can still fail. A differential monitor
across the series resistor sees its unchanged drop. An absolute
voltage monitor can require a second output jump and produce a
singular constraint diagnostic. At `7d3234e` interpolation gave
62.83 mV at 1 fs in place of the 6.283 V launch.

The same controlled winding calculation accepts PWL and PULSE.
A 1 V/µs ramp through 10 mS into 1 mH produces an immediate 10 V
and 10⁻¹³ V·s in the first 10 fs. A remote nonlinear device can
prevent this projection. The SDIRK check then requires an
`unresolved_jump` at the point probe and `uncertain_crossing` for
the affected threshold while retaining the flux integral.

This method requires fixed storage and affine, time-independent
behavioral laws. Sensing a capacitor current through H and driving
another capacitor can require a second differentiation. The regression
checks for a singular constraint diagnostic in that case.

### Controlled drive through coupled windings

The Yocto 03 circuit at `9b484b9` stalled in Newton for G, F and B
current drive. An independent I source completed the transient but
failed shooting. The [affine projection](../../src/corner.cpp) now
keeps the full mutual flux Jacobian when the coupling matrix has
full rank. A zero-flux mode can move winding currents while preserving
flux, so rank-deficient couplings retain their previous path.

Drive the 1 mH primary with a 10 mA peak, 100 kHz sine. Load the 4 mH
secondary with 100 Ω. Since `i2 = −v2/R`, the winding equations give

```text
v2 + (L2/R) v2' = M i1'
v1 = (L1 − M²/L2) i1' + (M/L2) v2.
```

For k = 0.8 the primary jumps to **2.26194671 V** while the secondary
starts at zero. Its steady peak is **0.399683747 V**. The 40 µs load
time constant still affects peaks in a window from 30 to 50 µs, where
auto measured **0.80009638 V** peak to peak. The [check](check.py)
uses signed samples including the decaying term, reverses the coupling
to −0.6, and compares both ends of the shooting orbit to the phasors.

## A differentiator with finite amplifier gain

At `9b484b9`, Yocto 01 exhausted the BDF step budget after 10.9 ns.
The SDIRK2 feedback test stalled near 501 ns. Even a 100 Ω input lead
left SDIRK2 and trapezoidal integration unable to finish Yocto 02.
The controlled input is tiny and its increments vanish near extrema.
The extra test against regenerative growth can then demand an interval
smaller than a clock tick.

For `vout = −A vinv` with a feedback resistor Rf and a series Rin and C
at the input, KCL gives

```text
tau = C (Rin + Rf/(1+A))
H(s) = −A Rf C s / ((1+A) (1 + tau s)).
```

With A = 100,000, Rf = 10 kΩ, C = 1 nF and no input lead, the pole
has a time constant of **99.999 ps**. A 1 V peak, 10 kHz drive predicts
**1.256624495 V** peak to peak. The original 200 µs run gave
1.256624408 V in auto, 1.256623096 V in BDF and 1.256624680 V in trap.
The [check](check.py) also tests the launch at one time constant,
10 Ω to 1 kΩ leads, a Norton equivalent, a delayed damped sine and
shooting closure. The [polarity test](../transient_feedback/check.cpp)
requires the guard to stay on for a growing pole and a singular DC gain.

For a small fixed linear network with one capacitor, write its voltage
as `aᵀx` and the circuit as `Gx + C a (aᵀx)' = b`. Let `z = aᵀG⁻¹`.
The only possible time constant is `C z a`. The
[solver](../../src/driven_capacitor.cpp) bounds the inverse residual of
the stamped static matrix with outward rounding. If the resistance
`z a` is positive after accounting for that error, the extra growth
test is unnecessary. The ordinary state and balance tests remain.
The screen is limited to SIN-driven networks of at most 32 unknowns
and 64 devices with R, C, V, I and E/G/F/H sources.

With only that change, SDIRK2 still needed 601,938 steps for Yocto 01.
The problem was differencing the driven part of charge to recover a
current. For a slow sine contribution `bₛ`, SDIRK2 now integrates
`C (aᵀx − z bₛ)` and supplies the known derivative `C z bₛ'` at both
stages. It also includes that derivative in the endpoint KCL check.
The same run took **2,309 steps**. The transformation applies on the
linear two-solve path for `tau |s| < 0.1`. It leaves the homogeneous
shooting tangent unchanged. Reverse parameter replay, stage-charge
quadrature and switched or delayed-line solves keep their original
stage equations. A large DC offset can still erase increments when
differencing a rounded input. Replacing `sin(0 1 10k)` with
`sin(1Meg 1 10k)` in the lead-free circuit left the SDIRK2 amplitude
within 2 ppm, but trap failed and BDF exhausted a 50,000-step budget.

Replay with

```sh
python3 tools/test.py -j3 cli/corner unit/transient_feedback
```

## Unresolved observations

The unsupported PWL-only case inserts a resistive tap ahead of the buffer.
This control voltage has no prescribed slope in the capacitor graph. The SDIRK integrator permits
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
requires a short interval before allowing an algebraic jump. After eight
rejections, the solver accelerates slow reductions toward that interval.
The original counterexample in [small_jump()](check.py) had a scaled
defect of 1.042 independent of the interval width. Its 1.43 nV inductor
step now has an exact projection and crossing time.
