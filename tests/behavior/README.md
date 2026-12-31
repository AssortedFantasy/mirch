# Behavioral thresholds

From the project root, run `python3 tests/behavior/check.py out/mirch`.
A 1 µs first trial samples a 3 ps pulse at 0, 0.292893 and 1 µs.
Every sampled value is zero. Two distinct thresholds (or two roots
of one quadratic) predict a 15 pV·s integral. Charging a 1 µs RC for
3 ps and letting it decay for 289.997 ns checks the analog effect.
A table and an absolute-value limiter supply the same triangular
pulse independently.

## Behavioral state

Two tests exercise differentiation through voltage sources. A 100 kHz
cosine rides on 12 V and drives a pair of reversed voltage copies. Its
closed-form slope checks polarity and the trajectory between extrema.
In a feedback controller, KCL at the second RC stage independently gives
the rate of the output. Taking the rate of a rounded sample of the
controller's error instead can stall the solver near a turning point.
Direct integration follows unity-gain differential copies down to their
controls and evaluates the time partial of smooth time-only sources.

Quetta case 03 on `e749ae1` failed with `E_SINGULAR` in all four
method settings. The first meter must leave its stationary bias of
zero and take the value 0.628319 V at the start of the sine. The
second meter's implicit derivative held that voltage at zero during
event projection. For two meters on prescribed voltages, direct
integration now applies the chain rule to the first voltage law,
using source slopes and curvatures for its inputs and private rates.
A real capacitor across the first meter still holds its voltage.

The [two meters](../../docs/devices.md#behavioral-sources) give
`−(2π·0.1)² sin(2π·100 kHz·t)` V. The predicted peak is 0.394784176 V.
BDF measured 0.394781493 V and the other settings came within 27 nV.
With `tran.rtol=1e-7 tran.atol=1e-10` all were within 5 nV.
Run `python3 tests/behavior/check.py out/mirch` to check a squared
damped sine on a floating input, a clock and explicit time together.
A delayed cosine gives a finite step. Reversing a ramp requires an
impulse even if a 10¹⁶ V offset hides the jump. The check conservatively
rejects changes of the underlying slope.

Ronna case 01 on `afbe1b5` reached the same initialization failure with
a third meter. Each meter now requests the derivative order it needs
from its inputs. For a 1 V, 1 MHz sine with three 100 ns factors, the
third voltage is `−(0.2π)³ cos(2π·1 MHz·t)` V. The original sample at
2.25 µs is a zero crossing. The default run returned 0.765 nV, and a
run ending at 1 µs returned −0.248050213442399 V at the negative peak.

The same [behavior checks](check.py) square a damped sine before six
meters. The fundamental, second harmonic and decaying envelope predict
−1.10011142836536 V at meter three and 0.605084919133256 V at meter six
after 1 µs. All four method settings were within 5 fV for both SIN and
an equivalent time expression. A delayed cosine must fail at meter three
even when a large offset hides the curvature jump. Guarded laws and
feedback still require the electrical trajectory. A two-meter loop checks
that path against `x″ + x = t` with time in microseconds.

A switched buck converter checks the same identity across commutation.
The inductor current continues through turn-off, so the output capacitor
initially moves by less than one ulp of the error signal. On `7e7b02a`
the copied derivative exhausted 10,000 steps near 261 ns. The switched
solver now differentiates the underlying voltage increments during
integration and uses the same wiring during event projection. At 900 ns
the meter reads 7.75067 mV. The test checks both polarities against
`1 us * (Vout/Rload - IL) / Cout`.

A derivative of a voltage difference can combine a prescribed ramp
and a solved feedback voltage. Direct SDIRK2 detects slope changes
on a grounded drive after following voltage copies. It solves for
the departing rates with the arriving storage held. The reduced RC
test predicts 1 − exp(−0.5) V after a 1 µs ramp and checks that an
extra capacitor across the jumping control voltage prevents a solve.
General derivatives of nonlinear expressions can still require a
smaller step or fail at a slope break.

For transient sensitivity the forward stages also use the underlying
increments of unity-gain voltage copies. On `3af5f2e` differentiating the
rounded copy in the clipped PID loop could exhaust time resolution near
4.154 µs. The reverse solve retains the original algebraic constraint so
an editable unity gain still contributes its derivative. The test checks
the 35 µs voltage derivative against two independent resistor edits,
then checks a reversed rate probe against a ramp's analytic RC response.

Try the [chirped oscillator, PI loop and charge monitor](../../examples/behavior/README.md).
The regular check exercises bias, AC, transient and sensitivity. The
optional `python3 tests/behavior/rates.py out/mirch --show` compares
differentiated sensor outputs with analytic currents and integrated charge.
Repeat with `--method bdf` and `--method trap` to test multistep restarts.

The triangular-input tests also put two derivative meters on the same
circuit. At 1 µs the tuning slope reverses from +1 to −1 V/µs while the
integrated phase continues at 2 cycles/µs. During the event solve,
`ddt(v(phase))` already holds the arriving phase voltage. The behavioral
drive supplies its slope after the solver checks its voltage. This avoids
a duplicate constraint, including with a shifted reference and reversed
meter. Independent parallel voltage drives still fail the rank check.

For a smooth, time-independent voltage law of one integrated voltage,
direct transient meters apply the chain rule at each stage. The private
rate coordinate follows the integrator, so a saturated output losing a
voltage bit cannot turn that bit into a large rate. The 10 MHz test
checks both orientations of a phase detector, including its π/4 V peak
and the area under the first quarter-cycle. On `9b484b9` all three
integrators failed. In the original Yocto 46 feedback loop the final
control voltage was −56.308651 mV, within 1 nV of expanding the
derivative in the input deck. This tests the implemented circuit. Its
phase detectors have no connection to the charge pump.

Yocto V8-02 on `9cc8025` hit `E_SINGULAR` when a unity-gain E source
inverted the integral before a tanh stage. The meter now holds the
integrator's voltage at projection, following the polarity through each
copy. The 10 ns rise to 5 V gives `x = 0.475 V` at 100 ns. On the
original deck the corrected meter read −4,022,161.46 V, within 0.11 V
of `−5e6 / cosh(0.475)²`. [The regression](derivative.py) adds an offset inside
tanh and moves the copy's reference. It checks both the rate and a
comparator driven by the same derivative.

On `fb42859`, releasing a clamp with a three-stage behavioral drive
failed at a singular slope pivot. The `storage.py` cascade starts at
0.5 V and integrates at 1 V/µs. Gains of two and three give 6 V/µs
at a 1 nF load, so the driving source must deliver 6 mA at release.
The check runs both declaration orders. Projection can propagate rates
through smooth intermediate sources already at their demanded voltage.
Guarded or jumping intermediates retain their algebraic equations.

A self-controlled current `I={25p*ddt(v(p,n))}` on branch `p n`
shares the constitutive charge path with `Q={25p*x}`. This requires a
positive constant differential capacitance. Other controls, active
gains and `init=given` keep their rate equations. The derivative source
has no independent initial voltage. The parallel nonlinear shunt test checks
the area under the voltage against integrated KCL after settling and
compares the crossing time with an independent fixed-capacitor deck.

A nonlinear capacitor has two predictions of its current, the time
difference of charge and capacitance times the time difference of
voltage. Those disagree by first order in step size. Feeding the residual
back to the simulator as a measured voltage can force arbitrarily small
steps. On the last circuit in `check.py`, the drive predicts the current
through a capacitor and voltage across a flux coil independently.

For a voltage across a nonlinear capacitor the solver can advance the rate
in charge coordinates, `C(v)·z = dQ(v)/dt`. It does the same for current
through a series voltage sensor and flux coil. Positive differential
storage preserves the continuous equation. This applies to direct
transient integration. Replay for derivatives and explicit switch
networks keep the original rate equations.

## Behavioral math and event timing

At a continuous clamp knee with projected capacitor current, the
accepted point can sit a few ulps past the exact threshold. The next
step then sees a small correction even as its duration tends to zero.
SDIRK2 retains the recent control motion across such a knee and
discards the old slope prediction. A discrete branch change resets both.

An affine behavioral comparator can also drive a switch with a floating
capacitor in the load. During short event probes the return conductance
can disappear when added to C/h. The linear stages now use the same
common and differential voltage coordinates as passive switch loads,
including the backward check in the original coordinates.

Run `python3 tests/behavior/check.py out/mirch --sweep` to include
120 sine and cosine pulse trains, 36 chirps and 33 staircase integrals. The
ordinary check uses a small selection plus analytic AC slopes and
capacitor charge. No model download or reference simulator is needed.

A 10 MHz comparator `sin(2*pi*10Meg*time)>0` can read false at all
three trial samples over 1 µs. The true area is 0.5 µs at unit amplitude.
For threshold h over any integer number of periods, the duty cycle is
`acos(h)/pi`. A probe of the phase at quarter turns catches narrow
pulses even when the three output values agree. With h = 0.99999999,
probing phase alone needed 99,028 accepted steps for one 1 MHz cycle
in development. Rechecking a smaller bracket before committing a tiny
prefix reduced this to 13 steps on the same machine. The sweep checks
the integral, including reversed phase and shifted clocks. For chirps,
inverting the phase law gives the pulse edges directly.

A ramp from −0.25 to 3.75 over 1 µs drives a staircase current of
1 mA times the input rounded down. Integrating the five levels gives
1.25 nC, or 1.25 V on the 1 nF test capacitor. A separate jump across
500 codes checks that coincident thresholds advance together.

These checks cover monotonic phase and ramps. A nonlinear control can
still reverse between samples. A fractional power near a zero crossing
can also vary too rapidly for the requested current tolerance at adjacent
representable times. For example, an ideal `PWRS(2e6*time-1,1.5)`
voltage across 1 nF can reach `E_TIME_RESOLUTION` at 0.5 µs.

## Startup at a restricted domain

At the initial Newton guess, a valid `log(v(n))` or `sqrt(v(n))`
can see a zero argument because the divider feeding it has yet to
solve. On a device-domain failure at DC, Mirch can estimate controls
by temporarily holding behavioral drives at their last finite values
or zero, for up to eight passes. A successful result must solve the
original circuit. A loaded divider in the regression requires
`3*z+sqrt(z)=1.5`, giving 0.3133945031 V instead of the unloaded
0.5 V. Zero and reversed supplies still fail the logarithm check.

The small-signal check uses the same ladder with a square root feeding
a logarithmic transconductance stage. The norm of the two tap voltages
at 1 pV supply is 745.356 fV. A final Newton update can carry that
entire signal even when an absolute tolerance already passes.

## Clamped positive feedback

Yotta case 21 sets `v(out) = -0.3*sqrt(max(-v(out),1e-6))`. The
clamped candidate −300 µV violates the clamp. Squaring on the active
branch leaves the unique solution −90 mV. On `7e7b02a` Newton cycles
between −300 and +339.16 µV, including with a 1 mS shunt. The feedback
residual has the same sign at both ends. With the floor reduced to
`1e-24`, even +0.30 pV could pass the absolute tolerances.

When one static behavioral law supplies the only nonlinearity, Mirch
can sample it along the line of a reversing Newton step. Holding that
value makes the remaining equation affine in the step multiplier.
Repeating this scalar solve can reach beyond the segment. In this
example, each pass halves the logarithmic error on the active branch.
Mirch limits the trial to 48 samples and skips extrapolation for
nodeset hints and warm sweep points. Every candidate still needs the
full residual and undamped Newton checks. The output correction must
also settle relative to its terminal voltages, even below 1 pV.

Replay with `python3 tests/behavior/check.py out/mirch`. The original
case now gives −90 mV in seven Newton solves. Checks cover both signs,
voltage and current drives, the clamped root and the small-signal gain
of a cube-root law. Fixed-point iteration can diverge. A quadratic
without real roots and a 2 fV discontinuity without a consistent state
must still fail.

## Coupled feedback

Quetta v2 cases 01 and 02 replace the self-loop with two laws. At
`e749ae1` both exhausted 100 Newton iterations even with a 1 mS shunt.
For case 01 the increasing map of the voltage magnitudes forces equality,
so the same −90 mV prediction holds on both nodes. Lowering the floor
to `1e-24` made that revision report success at **+0.30 pV**. Both
outputs must settle relative to their own terminal scales.

In case 02 write `X = −v(x)` and `Y = −v(y)`. The offset forces
`X ≥ 0.05`, hence both clamps are inactive. Eliminating `Y = 0.4√X`
gives `(X−0.05)^4 / X = 0.000256`, strictly increasing on `X > 0.05`.
The predicted and observed voltages agree at −125.249576 and
−141.562467 mV.

When Newton reverses and all nonlinearities are static behavioral
sources, Mirch can hold their outputs and solve the remaining linear
network. It resamples all drives together, reusing one factorization.
Once successive drive values differ by at most 0.1% it resumes Newton
with the original equations and checks. Both cases needed eight Newton
solves and one extra factorization. A singular held network or failure
to settle in 48 passes discards the trial. Predicates, nodeset hints
and warm sweep points skip it.

Replay [the coupled checks](coupled.py) with
`python3 tests/behavior/check.py out/mirch`. They mix current and voltage
drives, check small-signal gain, vary the floor, add a third source
and a loaded divider, and require rejection of two inconsistent loops.

## Loaded comparator

Use the repository's 500 kHz converter with an ideal 5 V comparator
in place of the finite-gain amplifier. The switching times now depend
on feedback from the solved converter. Keep the other components,
driver and reporting windows unchanged.

```sh
mkdir -p out/behavior
cp examples/power/buck.inc out/behavior/
sed 's/2.5+2.5\*tanh(100\*v(ramp,cmd))/IF(v(ramp,cmd)>0,5,0)/' \
  examples/power/buck.cir > out/behavior/comparator.cir
for gain in 11 14
do
  out/mirch out/behavior/comparator.cir gain=$gain
  out/mirch out/behavior/comparator.cir gain=$gain tran.rtol=1e-4 tran.maxstep=25n
done
```

Before these changes (`47fcc29`) predicates could be missed entirely
inside a step. With the initial event detector the first gain exhausted time resolution
at 208.248 ns. A residual gate correction of 72 pV affected both stages
after switching, independent of step length. Taking one further Newton
correction in the storage-constrained event solve and rechecking the
original residual and update tests gave these results.

| Gain | Minimum output (V) | Refined (V) | Peak coil current (A) | Refined (A) |
|---:|---:|---:|---:|---:|
| 11 | 3.19915943 | 3.19916043 | 2.56137211 | 2.56137186 |
| 14 | 3.19651760 | 3.19651802 | 2.75942489 | 2.75942245 |

Refinement checks numerical consistency on this circuit. It cannot
prove absence of every hidden excursion or establish the physical
accuracy of an ideal comparator.

Replace `IF(v(ramp,cmd)>0,5,0)` with `LIMIT(2.5+250*v(ramp,cmd),0,5)`
in the generated deck and repeat to test a finite-slope corner.
At gain 11, stepping just past a knot exhausted double time resolution
at 153.978 µs. Probing a continuous knot from its approaching side
before ordinary timestep reduction gives 3.20237940 V minimum output
and 2.56032820 A peak current. Refinement gives 3.20237904 V and
2.56032817 A. Both runs keep the original feedback error checks.

## Sensitivity across a continuous corner

At `e0ede08`, transient sensitivity refused `IF(V(in)>0,V(in),.1*V(in))`.
The [divider test](conditional.py) moves the threshold crossing by varying
the input resistor. With time in µs the control is `t−0.75` V and its
derivative is `(2.5−2t)/4000` V/Ω. The output derivative is 37.5 µV/Ω
at 0.5 µs and −125 µV/Ω at 1.5 µs. Both values matched within 1 fV/Ω.

The area derivative integrates those slopes over the two intervals.
The moving boundary contributes zero because the arms meet. The exact
result is −45.3125 pV·s/Ω. With `maxstep=1n` the fixed-grid adjoint gave
−45.425 pV·s/Ω, improving to −45.32375 pV·s/Ω with `maxstep=.1n`.
A second instance with a threshold displaced by 10⁻²⁴ V still has a
jump and must fail. Run `python3 tests/behavior/check.py out/mirch`.

## Capacitive load

Run `python3 tests/behavior/check.py out/mirch`. A 10 ns ramp drives
`B1 out 0 V={tanh(10*V(in))}` from a −1 V input to +1 V. The load is
1 kΩ in parallel with 1 pF. At the midpoint the resistor draws zero and
`dV(out)/dt = 10 × 2 V / 10 ns`, so the source must supply 2 mA.
By symmetry the resistor draws zero net charge during the rise. The
source current integral is therefore −2 pC × tanh(10).

At `23a2f1d`, SDIRK2 exhausted time resolution at 4.46748 ns checking
the stage value of `i(B1)`. With the differentiated voltage constraint,
the 2 µs transient takes 2,693 accepted steps and 18 rejections at default
tolerances with `maxstep=20n`. The sampled midpoint is −1.999992 mA and
the integrated source current is −2.000013 pC. The test checks both
directions with SDIRK2, BDF and trapezoidal integration. A separate
floating output, controlled by a solved RC voltage and time, tests the
initial slope with unequal capacitors and reversed pin order.

A `LIMIT` on a 0.5 V/µs ramp driving 1 nF exhausted SDIRK2 time
resolution at the 1 V clamp on `f659a73`. The capacitor voltage stays
continuous, but the source current jumps from −0.5 mA to zero. During
current projection the voltage law keeps its incoming slope through the
knot, then switches branches for departure. Tests reverse the ramp, swap
the bounds, cross two moving rails and check current and integrated charge
for `TABLE`, `ABS`, `URAMP`, `MIN`, `MAX` and a clipped sinusoidal clock.

For the 1 µs RC tail in `check.py`, a predicted crossing can round to
the same solved input for many clock ticks. Retry within the bracket
before committing any such step. A floating 1 nF load returned to 2 V
exposed a second failure at the 0.9995 V clamp (7.601 µs). On `24e5d0e`
Newton repeatedly converted a 2.22 × 10⁻¹⁶ V rounding residual into a
current correction proportional to 1/h. At short steps a latched voltage
law with no explicit time dependence can use its tangent in increment
coordinates when both motion and the difference from the stamped law are
small enough. The full absolute voltage law still gates acceptance.

Run `python3 tests/behavior/check.py out/mirch --sweep` for 432 RC
variants among other checks. At 5 µs the 1.5× rising case should carry
1.5 mA × exp(−5) through C2, then settle to 0.9995 V with −0.9995 nC
drawn from the source. Changing the reference shifts neither the current
nor the charge.

A continuous IF can change slope while keeping the capacitor voltage.
At the event, the departing equation replaces the already imposed voltage
constraint with its derivative after checking compatibility. For moving
arms, the normal 1 pV voltage residual floor accommodates events just past
the threshold. For constant levels even a 0.1 pV step fails. A 2 V jump requires a 2 pC impulse. Mirch refuses it and reports both
voltages. A genuinely redundant pair of voltage drives still fails the
rank check. These tests do not establish a method for impulses, arbitrary
algebraic control voltages or current-controlled derivatives.

[Storage checks](storage.py) cover two ways an ideal voltage drive can
meet stored energy. A behavioral sine driving a flux winding through a
resistor closes the winding's current path, even through a cascade of
voltage followers. Integrating the scalar flux equation predicts the
winding voltage independently. Sensing the winding itself with a unity
follower cancels the resistor drop and leaves the current unconstrained
by that path. Linear flux laws (with or without a fixed offset) are also
compared directly against ordinary inductors across coupled windings,
nonlinear static loads and time-dependent behavioral sources on all three
integrators.

An `idt` state evolves even in an inactive IF arm. On a 1 V/µs ramp,
`if(v(in)>1,1Meg*idt(v(in)-1),0)` demands a −0.5 V jump at 1 µs. A parallel
1 nF capacitor would require a −0.5 nC impulse, so Mirch reports
`E_SWITCH`. To start accumulating only after the crossing, use
`1Meg*idt(if(v(in)>1,v(in)-1,0))`. The capacitor should then reach
125 mV at 1.5 µs and draw 0.5 mA. The test checks both and the
integrated source current, including a case with two independent states.

## High-gain negative feedback

[Run the amplifier sweep](feedback.py) with
`python3 tests/behavior/feedback.py out/mirch`. A buffered inverting
amplifier has a 10 Hz pole, a finite output resistance and a 10 pF load.
Change gain, common mode, resistance and saturation law. At DC the
summing-node KCL reduces to a monotone scalar equation. Bisect it and
differentiate the gain law at the root. A two-node complex solve then
predicts the transfer, input and output resistance and 29 AC samples.

On x86-64 at `68805b8`, 1,449 of the 7,680 amplifiers failed both
`.tf` and `.ac`. A saturated drive can alternate between both limits
even when its midpoint misses the narrow region of finite gain.
Mirch detects opposing Newton steps and can bisect a behavioral voltage
residual along that step. Changing the voltage drive to a transconductance
stage into an equivalent RC load exposed 303 further failures of that
approach. For a KCL row, Mirch can replace the drive's tangent by its
sampled current while retaining the other terms' linearization.
The result only proposes a new trial.
The full Jacobian, physical residuals and update limits must still pass.
At high common mode the solver can also carry two extra voltage
corrections before reporting the small-signal slope.

All 7,680 circuits then solved both analyses. The largest relative
difference from the independent predictions was 8.52 × 10⁻⁸ or less.
The 6,231 successful baseline transfer runs required 2,742,058 Newton
steps. All 7,680 transfer runs together took 50,519 after the change.
The command also exits nonzero if any relative error exceeds 10⁻⁷.
This tests idealized negative feedback. Neither the unique-root argument
nor the accuracy threshold extends to arbitrary multi-stable circuits.

With only 53 bits in the DC voltage accumulator, even the 12 V, gain
10⁵ current-source smoke case failed to converge. Hosts without
binary128 or extra bits in `long double` use two binary64 words for
refined DC voltages and drop arithmetic. Forcing this path on x86-64
passed the same sweep and error bound. This preserves small corrections
on a DC offset within binary64 range. Overflow and very small subnormal
tails remain limits.

## High-side sensing

A 10 µA source across 100 µΩ on a 400 V rail produces a 1 nV drop.
At `4251de4`, Mirch measured the drop correctly, but a behavioral
`1e9*(V(tap)-V(bus))` amplified it to 0.9999894245993345 V. The law
had rounded each leg separately. At 1 fV the comparison
`V(tap)>V(bus)` even gave the wrong logic level.

Run `python3 tests/behavior/check.py out/mirch` to check both decisions
and the small-signal slope of a saturating amplifier. The optional
`python3 tests/behavior/high_side.py out/mirch` varies five drive types,
shunt resistance, current, rail, output reference and sensing law.
Each output has an analytical target derived from the shunt current
and resistance. At the same revision on x86-64, 336 cases failed bias
and 480 more missed the 10⁻⁷ relative tolerance. With direct differences
bound as differential controls all 9,000 passed. This checks DC bias.
It cannot recover information already lost in a separately scaled term
or in a time integration step.

## Derivative feedback and a finite-time fold

Run `python3 tests/behavior/check.py out/mirch`. The
[derivative checks](derivative.py) use the Yocto 42 and 43 equations.
With a prescribed sine, let u = 10 sin(2πt). Then

    m' = (u' + 0.1)(tanh(u) − m).

A small error near the positive peak grows by exp(20 − 0.05) before
the negative peak. Integrating the forcing with the factor exp(u + 0.1t)
gives 0.08205664 V at 1 s. On `9b484b9` BDF gave 0.042870 V and trap
0.076322 V. Guarding the capacitor displacement in a feedback loop gives
0.082035 V and 0.082058 V. Replacing the derivative by the exact cosine
also needs this guard. It costs steps on other feedback circuits, too.

With the 1 Ω feed and load current 0.5 V(x) + 0.2 m, let g = 5 V(x)
and d = tanh(g) − m. KCL gives Vin = 0.3 g + 0.2 m. Differentiating gives

    (0.3 + 0.2 d) g' = Vin' − 0.02 d.

The test integrates this scalar equation to 0.5 s, where m = 0.11705783 V.
Originally BDF and trap failed at release and SDIRK2 stopped near 0.248 s.
The slope projection now includes the source at release and excludes
algebraic KCL roundoff from the differentiated drive. A private stage
rate in a smooth current law can also pass its interpolation test on
the integrated voltage error. Terminal states and KCL remain checked.

To locate the fold, continue with g as the independent variable and
integrate dt/dg using the reciprocal equation, substituting
m = 10 sin(2πt) − 1.5 g. At 0.5093548392 s, d reaches −1.5 while
Vin' − 0.02 d is −12.51467 V/s. The time coordinate turns back.
A 3 s run must fail on this branch. All methods now report a Newton
failure near the fold at default tolerances. The solver does not classify
the singularity itself.

## Phase feedback and loaded gates

On `d643c49` the Zepto phase detector could exhaust clock resolution
when its clipped output left zero. For fixed RC and level-1 MOS
feedback with voltage-driven integrators, SDIRK2 follows grounded
behavioral voltages back to prescribed drives and integral states.
It checks growth on those states and the controls driving their rates.
Algebraic cycles keep their own growth tests. Unmeasured outputs in
the chain and the plates of their gate capacitors use the endpoint
curvature estimate. Queried voltages retain the interpolation test.

Run `python3 tests/behavior/check.py out/mirch`. The [detector](phase.py)
integrates the two filter voltages and oscillator phase independently
by RK4 in 20 ps steps. At 500 ns the hard detector predicts 142.831 mV
and the smooth detector 123.952 mV. These are transient samples.
Neither establishes phase lock.

The [gate test](storage.py) puts two integrals upstream of a clamp and
a 3 fF MOS gate. Both rates contribute to the 2 V/µs ramp at clamp
release. The 6 nA gate current stops at 400 ns, giving 2.4 fC in all.
Voltage slope projection uses the integrands as the instantaneous
state rates. Charge projection at release already includes these
right limits, so the initial slope change must be applied only once.
