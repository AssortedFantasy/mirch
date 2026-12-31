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

When an untraced transient asks only for point samples, BDF and trap
skip interior interpolation on steps without a sample. They still
deliver every accepted endpoint and jump to the meter. A step containing
a request uses the full dense grid for sampling brackets. For direct
node voltages, voltage differences, branch currents and projected MOS
drain currents, evaluate the step polynomial at the requested instant.
The [series ammeter test](../drain/check.py) compares both readings. Linear interpolation between grid
points had discarded the higher orders. At 99 ns on a 0–2 V ramp over
100 ns, a 0.05 V³ current law now draws 0.3881196 A within 0.5 nA.
The corresponding charge-law test checks dQ/dt separately. Traces,
shooting warmup and continuous measurements still receive every point. Compare the point-only and average requests
with `python3 tests/bdf_quality/check.py out/mirch`.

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
checks](#inductors-and-trapezoidal-integration) can temporarily limit the
order to two.

- JSON reports `stats.method=bdf` or `trap`, `control=projected`, the
  configured `order_limit`, `peak_order`, the number of temporary
  reductions to order two (`order_drops`) and the largest
  `scaled_residual` of the accepted Newton endpoints. That ratio must
  be ≤1. It checks the discretized equations before instantaneous
  current projection. It cannot bound global error.
- The shared meter and trace receive the state interpolant at 16 subdivisions
  per accepted step. A constant initial bias can reuse the DC state as
  described [below](#compact-latch-hold). Otherwise only the endpoints
  are Newton solves. Interpolation
  can miss an excursion or introduce overshoot. Adding current probes can
  change the grid because the predictor also checks those currents.
- Restart at every source corner. The arriving value wins an exact-time
  observation. When the passive slope network is unavailable, extrapolate
  the jump in the linearized equations over decreasing time scales.
  A voltage jump or a nonlinear current sensor then needs a
  [nonlinear corner solve](#mixed-device-corners).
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

### Roundoff at a storage-free inverter

A level 1 MOSFET without overlap capacitances stores no charge. When
every other element on the same node is also known to store no charge
there, trap imposes instantaneous KCL. Retaining the preceding KCL
residual in the trapezoidal sum makes that residual alternate. A gate
with feedback can interpret this as unresolved motion.

In a 10 MHz Pierce oscillator on `fb42859` the step collapsed to
1.06e−22 s at 580.476 ns. With the instantaneous constraint, trap
reached 10 µs without a recovery step. At 580.5 ns the inverter output
was 1.650459228 V, within 3 nV of SDIRK2. Adding 50 fF of gate-drain
capacitance to each device retains the full history and reduces the
peak over 5–10 µs from 1.650639459 V to 1.650622030 V. BDF agrees
within 7 nV on both peaks.

### A conducting channel on a moving supply

On `afbe1b5` the [moving-channel test](../bdf_quality/check.py) reached
one million BDF steps at 2.73 ps of a 2 µs ramp. At 100 V a binary64
voltage increment is 14.2 fV. The 600 kS channel converts it into
8.53 nA, exceeding the residual allowance even when the underlying
current is smooth. Shrinking the step never improves that voltage grid.

On stalled BDF and trap Newton iterations, evaluate the level-1 current
law on the compensated terminal differences. Apply the correction with
opposite signs at source and drain before the original KCL tests.
Use the same differences in the channel current probe. The 20 pF
capacitor across the channel has a 33 as time constant. At 4 A/s the
predicted lag is below 0.14 fA. Run `python3 tests/bdf_quality/check.py
out/mirch` to check both polarities and current reversal. BDF now
recovers ±2 µA in 70 steps, trap in 91 steps, both within 5 pA.
Individual absolute node voltages still round to binary64.

### A sinusoidal transformer can ring between commutations

The [Y–delta test](check.py) drives three pairs of windings at 10 kHz.
Each 1 mH secondary presents 39.6 µH of leakage with its primary
shorted. A 2 pF diode can excite MHz ringing even on this smooth drive.
For a full-rank coupled filter with resistive leads, junction charge
behind series resistance and only DC and undelayed sinusoidal voltage
excitation, BDF now uses the [converter correction](#inductors-and-trapezoidal-integration)
and its resolved-mode guard. The state and projected defect tests stay
in place. Explicit storage release, prebias, active devices and loose
controls (`rtol > 1e-4`) exclude this case.

Run `python3 tests/bdf/check.py out/mirch`. At 5 µs the balanced bridge
takes 2,555 steps compared with 9,895 on `e749ae1`. Both give 524.595 µV
across the 47 µF load capacitor. Integrating the source less lead drops
predicts the flux change on both sides to within 15 fV·s. This check
alone cannot establish phase accuracy over many ringing cycles.

For trapezoidal integration, consider an exact charge `Q = a t³`.
The residual of `2 ΔQ/h + F(new) + F(old)` is `−a h²`. The quadratic
extrapolation misses by `a h³ r₁ r₂`, where `r₁` and `r₂` are the
distances from the new endpoint to the two older history points in
units of h. The charge projection uses `2/h` times that miss. Divide
its response by `min(12, 2 r₁ r₂)` to estimate the endpoint error,
capping the divisor at its uniform-grid value. Use this estimate only
for unmeasured states in the same sinusoidal filters. Keep the state
predictor and the full projection for queried nodes. Power and derived
current probes disable this estimate.

For SDIRK2 the same filters can use the [curvature estimate](../switch/README.md#ringing-after-the-inductor-current-reaches-zero)
between accepted endpoints. An unsampled contact also needs the change
in curvature of its stored junction charge. Estimate this independently
of its current and retain the conduction charge test. Controls and
measured states still use the full interpolation test. The 5 µs bridge
takes 12,166 steps with SDIRK2 and 8,731 with trap. Both match the
BDF output within 2 nV.

The [8 MHz check](check.py) reverse biases the diode to isolate a
nearly lossless winding mode. Neglecting the 1 mΩ lead, 1 TΩ shunt
and reverse diode, a forced LC predicts 0.505490 V and 22.725 µA at
400 ns. The switched PI proposal below missed the voltage by 308 µV
in trap. Keeping the original PI proposal reduced this to 170 µV,
and `tran.rtol=1e-6 tran.atol=1e-9` reduced it to 37 µV. The default
BDF and SDIRK2 voltages differed from the prediction by 9.5 µV and
31 µV respectively. Changing the lead to 1 µΩ still
causes `E_NEWTON` on all three integrators, also on `e749ae1`.

### Magnetizing current and rectifier inrush

The same converter controls now admit a separate magnetizing branch
with positive differential inductance (`Flux=` or `Lsat > 0`). The K
pair still requires constant self inductances. Where the voltage and
charge graph has no constraint loop and every node has a return
independent of the windings, this branch cannot introduce an algebraic
voltage jump. Skip the repeated slope projection there. BDF also reuses
the flux increments from its derivative stencil in the predictor.

Run `python3 tests/bdf/check.py out/mirch`. In the 60 Hz half-wave
case at `d643c49`, both the saturating law and `Flux=.3*x` exhausted
20,000 auto steps at 24.36 µs. They now reach 3.4 ms in 10,050 and
10,016 steps respectively. Fixed 0.3 H also takes 10,016. Subtract the
winding lead drops from the integrated sine. The resulting volt-seconds
agree with both the coupled primary flux and the magnetizing law within
3 nWb on auto. The test also checks transferred load charge, trap and
SDIRK2.

The longer Zepto Z1-14 run still needs `tran.maxsteps=2000000` on
auto. Saturation excites a fast secondary mode. Near 5.1 ms the 39.96 µH
leakage and approximately 39.5 pF reverse junction predict 4.01 MHz,
compared with 4.00 MHz from current crossings. The 60 ms run took
1,865,846 steps and gave 221.529105 A peak magnetizing current and
15.918062 V peak output. Tightening both tolerances tenfold moved those
peaks by less than 4 µA and 5 µV. This comparison leaves long-term
ringing phase unverified.

### When fifth-order extrapolation loses to a quadratic

With a stiff leakage mode, the fifth-order recurrence can keep
exciting tiny oscillations after the visible transient decays. For
sinusoidal filters without diffusion charge, compare the accepted normalized defect
above 0.02 with the raw quadratic extrapolation miss at every dynamic
variable. If the worst quadratic miss is less than half the defect,
try A-stable BDF2 for up to 64 accepted steps before reconsidering
high order. This is a cost heuristic. Preserve every subsequent
state, projected charge, and residual check.

Retain the ordinary winding guard alone when any diode has positive
transit time. A small voltage difference can still imply a large
change in stored carriers. On [Quetta 08](../quetta/README.md) with
5 ns transit time, the extra order changes moved the 290 µs output
from 18.307466 V to 18.307437 V, outside the original 20 µV check.
Tightening the quadratic comparison alone gave nonmonotone results.

Run `python3 tests/bdf/check.py out/mirch`. For 100 µH and 25 µH at
k = 0.9999 the short-circuit secondary inductance is 5 nH. On
`9b484b9` the first 10 µs took 68,457 steps. The same load now takes
about 2,000. Check primary flux against the lead volt-seconds over
one full sine period, and secondary charge against the load resistor
and capacitor. Tightening both tolerances by 20× changes the output
by 1.5 µV. At k = 0.99 the 80 µs run still costs about 531,000 steps.
A fast periodic mode can be physical. Retain the separate 8 MHz
phase and current test above.

### Step proposals during rectifier ringing

For scheduled switches with windings and a charge-storing rectifier,
trap targets a normalized projected defect of 0.85 after a smooth
full-order step. The previous PI controller settled near 0.35.
For three equally spaced historical points the leading predictor
error varies as the product of the new endpoint's distances to
those points. Varying only the new step near uniform spacing gives
a logarithmic slope of 1 + 1/2 + 1/3. Scaling all steps together
gives 3. The updated controller uses gains of 1/2 and 1/3 for
immediate and sustained errors. Trial acceptance is unchanged.

On `fb42859` a coupled SEPIC reached the million-step limit at
89.675 µs. Trap now reaches 100 µs in 955,666 accepted steps with
41,111 retries. The output at 95 µs is 6.848449 V. Setting
`tran.rtol=2.5e-6 tran.maxsteps=3000000` gives 6.848354 V in
1,499,591 steps. These local checks cannot bound global phase error.

## Mixed-device corners

For a source slope change `b`, extrapolate the response of
`(Jf + Jq/h) Δx = h b` as `h` tends to zero. A current-driven winding
has a finite voltage jump `L Δi′`. Its current stays continuous. A
nonlinear observer can jump by more than this linearization predicts.
For example, squaring a signal that changes from 0 to 100 mV gives
10 mV at a gain of 1/V, even though the initial derivative is zero.

BDF and trapezoidal integration now re-evaluate the device laws at
the same time, using damped Newton corrections. Rows without storage
must retain their algebraic balance. In a storage row, changed slopes
can absorb a static current mismatch. To isolate the part requiring
another jump, extrapolate the same inverse applied to the static
residual. Check `Jq Δx = 0` before every move and recheck nonlinear
charge and its Jacobian after each move. An unresolved limit, a change
in storage or a changed storage Jacobian still fails the solve. This
does not model impulses or a general change of storage coordinates.

Successive extrapolations can agree while both still contain a fast
RC transient. For a ramp of slope `b` behind a series resistance, the
junction update is `b h²/(h + RC)`. When `h ≫ RC`, removing the linear
term leaves an apparent jump of `−b RC`. If the proposed move would
change storage, keep refining within the usual limit. Compare the full
extrapolations and check storage on the actual move after dropping
sub-tolerance components. This applies at slope changes and to smooth
SIN current projection.

In [the parallel capacitor check](check.py), a 1 pF capacitor sees
the source directly and a 0.1 fF junction sees it through 1 kΩ.
On `f2f8c27` both methods stopped with `E_STEP` at startup. With
refinement the initial source current is 6.283 nA from the direct
capacitor. The junction starts at zero current and stores −0.1 fC
by the first negative peak. The test does not resolve the full 100 fs
junction transient.

### Trapezoidal history in feedback loops

The [CMG107 stack](compact.py) checks the same three transistors with
and without a supply current sample at 100 ps. At `d643c49` the sample
caused a Newton failure just after 20 ps. The private contact constraint
`V(inner) − V(pin) + drop = 0` has no storage. Carrying a 0.67 pV
projection residual into trap history conflicted with the next KVL
correction. Clear that history and keep the physical residual check.
At 27 °C the average output moved by 24 nV with the probe, and the
−67.22 pA sample agreed with SDIRK2 within 2 fA.

A converged endpoint satisfies `F + dQ/dt = 0` to Newton tolerance.
Carrying `F` to the next step also carries its residual. An algebraic
equation with no charge can then alternate between two small errors
indefinitely. The same problem affects the sum of KCL across a floating
capacitor chain. The feedback predictor can respond by shrinking the
step all the way to one tick.

For feedback circuits without compact models or post-Newton projection,
trap retains the actual charge rate from the accepted Newton equation.
The next step uses `2 ΔQ/h − rate_old`. This preserves zero rate in
algebraic rows and equal and opposite capacitor contributions. The
feedback predictor still reads actual `F`. A rejected trial cannot
change the rate. Source corners start afresh with backward Euler.

The [Schmitt check](check.py) covers Yocto V8-13. At the 10 µs
turnaround on `9cc8025`, a 1.38 nV residual in the behavioral voltage
law appeared as a 0.69 nA defect across 1 Ω even at the shortest step.
The law's algebraic row now contributes zero to both trap history and
the restart comparison. Its Newton test and any separate storage rows
remain active. The Thevenin and Norton forms both give 3.30 V at 10 µs.

For an independent timing check let `u` be input volts and `y` output
volts. With time in ps, `p = (10u + y)/11` and
`y' = 1.65 (1 + tanh(200 (p − 1.65))) − y + (u − y)/110000`.
Start RK4 at 5.45 µs on the low branch with `y = 0` and
`u = 3.3e−7 t`. The 1.65 V crossing is at 5,451,893.61 ps with a
0.1 ps step and 5,451,893.60 ps at 0.02 ps. Symmetry gives the falling
edge 10 µs later. Both trap forms agree within 2 ps. Run
`python3 tests/bdf/check.py out/mirch`.

Two [checks](check.py) reproduce Yocto 44 and 25. On `9b484b9` the ADC
stalled at a 4.96 × 10⁻²⁴ s step and the oscillator failed at 25.8 µs.
For independent references integrate the following reduced equations
by fourth-order Runge–Kutta, halving the step to check convergence.

* For the ADC use ns, V and a 5 ps step. With amplifier outputs `x,y`,
  DAC voltage `d` and clock `c`, the derivatives are
  `x' = −(0.25+d+0.0002x)/1000.1`,
  `y' = −(x+2d+0.0003y)/1000.1` and
  `d' = (tanh(50y)−d)(10c+1e−6) − 0.1(3d+0.0001(x+2y))`.
  The last term loads the DAC through both feedback resistors.
  At 5 and 9 ns the reference is 126.240800 and 47.159023 µV.
  Trap gives 126.240616 and 47.158871 µV in 2,669 steps.
* For the oscillator use a 10 ns step. Integrate each 1 nF capacitor
  drop from the sum of downstream resistor currents less the kick.
  At each stage solve the scalar KCL for the chain's common voltage,
  including the limiter current `2 pA × sinh(Vlim / (1.5 VT))`.
  The fifth and sixth rising zero crossings are 699.738682 and
  855.912714 µs. Trap gives 699.746462 and 855.922226 µs. This
  checks accumulated phase over six cycles only.

### Prescribed voltages and alternating current

A VCVS whose input difference is fixed by independent voltage sources
also prescribes its output difference. Once grounded, that output
cannot regenerate through a change in its load current. Exclude the
corresponding KCL from the extra feedback predictor. Keep separate
tests on any sensed current and on unconstrained voltages.

Run `python3 tests/bdf/check.py out/mirch`. A reduction of Zepto
Z1-19(a) drives a capacitor at 40% of the input voltage. The load
voltage must be 28% of the input with either VCVS orientation. On
`d643c49` the reduction exhausted trap retries and the mixed circuit
stalled at 80.315 ns. The latter now reaches 100 ns in 1,823 steps.

### Switched winding with junction charge

With independent piecewise-linear switch control, a VSWITCH acts as
a time-varying resistor. In a passive winding rectifier SDIRK2 can
then estimate endpoint curvature for internal variables. It keeps
interpolation for requested voltages and tests conduction independently.
With trap, alternating winding voltages can pass every test while
holding the step near clock resolution. On a short interval with
alternation above a tenth of the local voltage allowance, retry the
same step with BDF2 and retain all acceptance tests.

Run `python3 tests/diode/check.py out/mirch` for the first turn-off
in Zepto Z2-05. On `d643c49` trap stalled at 5.018 µs. SDIRK2 ran
out of steps at 10.438 µs. Extending the test to 20 µs with a million
steps allowed and measuring only the output at 15 µs gives
6.1220014 V with SDIRK2 and 6.1219985 V with trap, within 3.5 µV
of BDF. A separate probe of the secondary costs more. With five
million steps allowed the three methods differ there by up to 1.8 mV
at 15 µs. Output agreement alone cannot establish ringing phase.

### Trapezoidal current recovery

An alternating trapezoidal current can persist when shortening the
time step. If a smooth SIN projection fails its limit or linear solve,
reject the trial and use backward Euler for the retry at a quarter
step. Retain the last two accepted points for the state and current
predictors. The new endpoint must pass Newton, defect, projection and
probe checks. A second projection failure at this step propagates.
The arriving state and measured history do not change. Startup and
source slope changes still require their own right limits. JSON
`stats.trap_restarts` counts accepted recovery steps when nonzero.

If only the measured current fails and the worst signal repeats on
alternate samples, trap can use the same damped recovery within 16
clock ticks of the last accepted time or when the cube of the step
relative to the allowed interval falls below machine epsilon. The
interval is the smaller of the step cap and the time to the next edge.
In the [100 fs wordline case](../bdf_quality/fast_write.cir)
the conduction current alternated by 41 pA down to one tick on
`7cf6229`. With one restart, trap resolves the disturbance to −0.74862 V
and the return to −1.2 V. The signed supply charge is −42.8004 fC.
ngspice 47 Gear at relative tolerance 1e−5 and a 31.25 fs step ceiling
gave −0.748615 V and −42.8005 fC.

The [delayed write](../bdf_quality/delayed_write.cir) showed why a
clock check alone misses some stalls. On `8cb4246`, trap settled on
17,259 ticks per step near 20.949 ns. Even 250,000 steps failed to
reach the end at 22.06 ns. A checked restart completed the solve in
20,941 steps with −267.718 fC of signed supply charge. Gear gave
−267.719 fC at both 62.5 and 31.25 fs. A square-root threshold for
the step ratio left 5 of 96 neighboring cases over budget. With the
cubic test all 96 finished. Vary the second access time across
5, 20, 20.137 and 39 ns, the step cap across 1, 5, 10 and 25 ps, and
both bitline resistances together across 10, 100 and 300 Ω. Repeat
with the bitline sources exchanged. The largest relative supply
charge difference between trap and BDF was 1.5 ppm in this sweep.

A current ramp through a winding can move an entire floating BSIM4
circuit. When all four pins of each transistor share an island connected
by resistors, capacitors and fixed voltages, its private contacts can
move with the same island. Sum the differentiated KCL on each island
to obtain its common voltage jump directly. This also works for
SDIRK2. With a 100 nH winding and ±1 mA/ns, all three integrators now
recover ±100 mV and preserve the biased drain current to within 1 pA.
With only the nonlinear jump correction, all three failed Newton at the first jump. A terminal
spanning two islands still needs the general projection.

On `23a2f1d` the [compact winding](../bdf_quality/check.py) failed
with `E_STEP` at the current source. The external winding voltage must
reverse from −10 mV to +10 mV at 10 ps. The BSIM4 body resistances
can change the drain voltage but cannot change that prediction.
The [squaring test](check.py) also checks that placing a capacitor
directly across the ideal jumping output still fails. A finite current
step into the same capacitor gives a continuous exponential response.

```sh
python3 tests/bdf/check.py out/mirch
python3 tests/bdf_quality/check.py out/mirch --compact  # BSIM4 build
```

### Measuring capacitance on a voltage ramp

On a fully driven transistor, the slope of each terminal voltage is
known between PWL or PULSE corners. Solve KCL for the source currents
using the full charge Jacobian times those slopes. At a corner use the
change in slope to obtain the jump. A step average can have first-order
error in instantaneous current even when charge integration is second
order. Trap can also alternate indefinitely, and shortening a BDF step
amplifies roundoff in charge differences.

The [corner solver](../../src/corner.cpp) verifies that independent
voltage sources form a tree spanning ground and every node. This
excludes private contact states and feedback through sensed currents.
The calculation requires DC initialization and time-independent loads.
For compact channels BDF and SDIRK2 require a fixed drain-source voltage
because [reversal](#a-measured-source-current-can-jump-at-channel-reversal)
can change the charge derivative mid-step. Trap retains its earlier
projection for moving drains. Stage charge keeps the raw stage equations.

Run `python3 tests/bdf_quality/check.py out/mirch-models --compact`.
On `9cc8025`, a 100 ns bipolar base sweep from 0 to −3 V took 114,473
trap steps at `rtol=1e-7 atol=1e-12`. With projection the same midpoint
probe takes 251 steps. The two depletion junctions predict
`45 mA / 3^0.33 = 31.3157271 mA`. At `rtol=1e-9` SDIRK2 midpoint
error fell from 82.9 nA to 15.9 pA. On a 0 to 1.8 V BSIM4 gate sweep
BDF took 255 steps at that tolerance. A centered difference of DC gate
charge predicts −730.844 nA at 0.9 V. That check shares the device law
and tests its derivative independently of the transient calculation.

### A measured source current can jump at channel reversal

In Yocto 41, asking for the peak supply current on a tri-state bus
stopped trap at 533.258 ps on `9b484b9`. A BSIM4 channel reversed.
Its [terminal charge](../../models/bsim4/README.md#at-a-sourcedrain-reversal)
was continuous and its derivative changed discontinuously. A smooth
current predictor kept shrinking the step across a 4.2 µA jump.

On eligible compact RC circuits with affine drives, instantaneous
source current probes now request the algebraic projection consistently.
Mixing projected currents and the trapezoidal current recurrence could
otherwise restart the oscillation. With no explicit step cap the stop
time bounds the projection scale. If the projected current still fails
the predictor on a short step, trap checks the split charge integral
for a reversal, reconstructs the arriving current with the previous
charge tangent at the new bias and checks the predictor on that side.
Both limits must satisfy KCL at unchanged stored charge. Dense samples
end on the arriving side and the outgoing value starts a fresh history.
The jump is located to the width of that short step, under the same
limit as alternating-current recovery above. This does not handle a
simultaneous MOS terminal current request or direct CSC stamps.

In the 480–620 ps window, trap reports +160.952636 and −157.892230 µA
in 2,209 steps. With a 20 fs step ceiling, BDF gives +160.951608 and
−157.894076 µA. Both use the same model. An independent
[one-transistor check](../bdf_quality/check.py) computes current from DC
conduction and nearby differences of static terminal charge. It checks
both ramp directions, the extrema around the reversal and the threshold
time with `python3 tests/bdf_quality/check.py out/mirch-models --compact`.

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

The [check](check.py) exercises a buffered voltage law with response
tanh(t²) and a charge pump whose output tracks the hyperbolic tangent
of integrated pulse area. Explicit storage release also exercises
the BDF feedback check on current-driven capacitors. With a 1 nV
imbalance on 1 V and d′ = tanh(d), sinh(d) grows as exp(t). At
20 s the expected 0.467904 V became 0.648818 V with explicit BDF
on `9b484b9`. Checking regeneration gives 0.467917 V.

On Yocto 56 with that check, the clock-recovery loop took 28,611
steps instead of 452,860. At 3 µs it gave 0.414053404 V, within
0.1 µV of trap at `rtol=1e-7 atol=1e-10`. On Yocto 15, the ninth
rising zero crossing was at 905.1868 µs versus 905.1901 µs on the
finer trap grid. Long-term oscillator phase still needs refinement.

Two more fixed RC networks with BSIM4 and an explicit capacitor
use BDF. A PULSE voltage can drive a single MOS polarity, including a
switched-capacitor sampler with a linear voltage amplifier. A SIN
voltage can drive CMOS with smooth time-dependent behavioral voltage
sources, including `idt` feedback. The latter needs gate resistance
on every MOS. Without it, projecting a sine slope through a behavioral
voltage source directly onto gate charge failed at 7.97 ns on the
[phase loop](../transient/compact_feedback.py). Both rules allow DC
sources and linear voltage amplifiers. They exclude windings, moving
storage and events in behavioral expressions.

Run `python3 tests/transient/compact_feedback.py out/mirch-models`.
It checks both polarities against RC decay and reconstructs unwrapped
phase from the integral of the control voltage. On the full 3 µs
charge-pump example, SDIRK2 took 185,570 steps at `e0ede08` and
gave 0.394984595 V at 2.9 µs. BDF took 7,545 steps and gave
0.394984644 V. The 30 µs two-phase sampler went from 348,289 to 43,092
steps, with output at 29.5 µs changing from 0.868589756 to 0.868590740 V.
These are method comparisons at default tolerances.

A single BSIM4 polarity can also use BDF under undelayed SIN voltage
drive. Require an explicit capacitor, DC bias startup, independent
voltages prescribing every gate, positive fixed RLC elements and
`rtol` at most 1e−4. DC current sources are allowed. This path excludes
`capMod=0` due to a possible charge discontinuity at inversion onset.
The [gate test](../transient/compact_feedback.py) compares integrated
load current with the series capacitor's change in charge, with and
without a choke. It checks SDIRK2 selection for delayed drive,
an unprescribed gate and `capMod=0`.

On `9b484b9`, Yocto 14 (100 MHz Class E) and 21 (two-tone mixer)
took 145,139 and 64,750 SDIRK2 steps. Automatic BDF took 21,932 and
3,333 steps for 6.444615 V and 0.337472 V peak to peak. Tightening
BDF to `rtol=1e-7 atol=1e-10` gave 6.444569 V and 0.337475 V.
Refinement matters for close decisions.

Release of a DC clamp with `.ic` also counts as excitation for
capacitively loaded BSIM4 CMOS with only fixed RC and independent
sources. With DC-only supplies and `rtol` at most 1e−4, level-1 CMOS
also qualifies. In [the latch check](check.py) from Yocto 55, the two
inverters reinforce the initial state. After clamp release the only
capacitor moves from 3.1 V to 3.3 V, transferring 10 pC through the
feedback resistor. Swapping the clamp voltages reverses that charge.
On `9b484b9` automatic SDIRK2 ran out of time resolution at 11.787 µs.
Automatic BDF reached 20 µs in 4,051 steps. Both selection rules exclude
explicit storage initialization and a ramped `.prebias`.
The [five-stage ring](../transient/compact_feedback.py)
checks the two-inverter delay against one fifth of the period and
cross-checks late edges with trapezoidal integration. A separate
65 nm ring from Ronna case 14 took 195,330 SDIRK2 steps on `afbe1b5`
and 11,279 automatic BDF steps for 5 ns. Its fifth rising crossing
of 0.6 V was at 3.75891648 ns with BDF and 3.75891652 ns with SDIRK2.

Outside CMOS, BDF also considers driven networks with fixed C, Cgs
or Cgd and at least one of the following devices.

- Level-1 MOS of either polarity
- A diode with CJO or TT, or a smooth behavioral current source
- A BJT or JFET with a SIN drive in the same integration

This second rule excludes prebias, other MOS levels, coupled coils,
general OSDI instances and additional compiled laws such as behavioral
voltage sources. A winding also needs `rtol` at most 1e−4 and either
a MOS channel or a diode network with junction charge, fixed RLC,
DC supplies and one or more undelayed SIN voltage drives.
The latter filter may include coupled windings if the normalized
inductance matrix has full rank. The [series winding test](check.py)
checks the voltage integral against (L1 + L2 + 2M) ΔI with both
signs of M. Perfect coupling can impose an algebraic voltage ratio
that BDF fails to project. For example, setting all three coupling
coefficients of the 50 kHz rectifier to unity gave `E_STEP` at
0.746 µs on `fb42859`. The automatic selector keeps SDIRK2 there.

A separate rule at the same tolerance permits driven bipolar networks
with fixed RLC, independent sources, optional diodes and no prebias.
Require a capacitor or winding, at least one charge-storing BJT and
zero CJS on every BJT. Positive RB, RC and RE on every device isolate
intrinsic charge from prescribed voltage slopes. Without those contacts,
permit current drive and voltage sources that drive only resistors.
Follow ideal DC offsets and zero-volt sensors from each varying voltage
source, excluding ground and nodes held at a fixed potential. A capacitor,
winding, diode or transistor on a driven node rules out this extension.
A direct voltage drive can force junction displacement current at a
corner. This selection heuristic does not guarantee accuracy at arbitrarily
small series resistances.

With only resistors, independent DC or undelayed SIN drives, and
intrinsic BJT storage (no CJS), SIN slopes allow BDF to project
instantaneous current even without contact resistance. The same
1e−4 relative tolerance ceiling applies to automatic selection.

For SDIRK2, sum KCL through unsampled bias sources before testing
the input current. Check conduction separately. Opposing base-emitter
and base-collector charges can cancel, so also scale the unobserved
displacement allowance by differential voltage tolerances times the
off-diagonal charge Jacobian. For direct runs without current queries,
estimate endpoint error on internal variables while retaining full
interpolation checks on measured voltages. Explicit SDIRK2 can still
need many small steps for point samples of the input current.

Run `python3 tests/bdf/check.py out/mirch`. Its complementary
pair drives 1 kΩ through 1 pF of base-emitter charge. With time in
ns, `y' + y = 0.1 cos(t)` predicts 50.694692 mV at 1 ns and
141.421356 mV peak to peak in steady state. On `9b484b9`, SDIRK2
spent a million steps reaching 4.99 ns. Now BDF and SDIRK2 finish
50 ns in 523 and 9,360 steps, giving 50.694230 and 50.694512 mV.
SDIRK2 shooting gives 141.421370 mV peak to peak. This check uses
linear junction capacitances. On the nonlinear Yocto 23 amplifier,
the 10 MHz fundamental was 2.79677983 V with automatic BDF and
2.79677971 V with SDIRK2, versus 2.79677984 V with tighter trap.

DC-only bipolar RC networks also qualify after an `.ic` clamp
release. Require fixed capacitive storage, the same junction and
tolerance restrictions, and no winding. With no prescribed slope
changes, series contacts are optional. A ramped prebias and explicit
storage initialization stay on SDIRK2. The [check](check.py) releases
a 100 mV clamp on 1 pF in parallel with a linear 1 pF base junction.
After 2 ns through 1 kΩ the expected voltage is 100/e mV.

Quecto cases 01 and 02 exhausted one million accepted steps on
`8e1d370`. For this 5 V astable, charging each 1 nF coupling capacitor
through 22 kΩ from about −4.2 V to 0.7 V suggests a period near
2 × 22 µs × ln(9.2/4.3) ≈ 33 µs and a nearly rail-to-rail swing.

```sh
deck=tests/quecto/cases/01_bjt_astable_multivib_auto_esteps.cir
out/mirch "$deck"
out/mirch "$deck" tran.method=sdirk2
out/mirch pss "$deck" --warmup 80u --rise c1 2.5 --probe c1
```

Automatic BDF gave 4.97053058 V in 4,485 steps. With BDF startup
and [SDIRK2 shooting](../transient/README.md), the periodic solution
gave 32.4765883 µs and 4.97053069 V in 56,121 steps. Raising only Rb1
to 27 kΩ lengthened the period to 36.1187615 µs. At `rtol=1e-7`
and `atol=1e-10` the periods were 32.4765885 and 36.1187755 µs.
These comparisons test numerical consistency. The devices are synthetic.

The [check](check.py) uses a 1 µH winding, two 1 kΩ contacts and a linear
1 pF base-emitter capacitance. Critical damping predicts 26.4241 µA
after a 100 mV ramp lasting 1 ns. Moving all 2 kΩ ahead of the winding
and removing the contact model gives the same prediction. Automatic BDF
gave 26.4241 µA in both circuits. A separate Norton and Thévenin pair
drives a 2 pF load through 1 kΩ for one time constant. Both gave
36.7880 mV against 100/e mV.

On `7e7b02a`, SDIRK2 exhausted one million accepted steps at 107.78 µs
in a current-kicked bipolar astable and 9.576 ms in a two-transistor SCR.
The extended automatic selection finished the 150 µs and 20 ms runs in
4,175 and 667,593 BDF steps. The [Yotta replays](../yotta/replay.py)
check late switching and conduction after gate release. Pinning SDIRK2
retains the original limitation.

A conduction-only diode with a load capacitor retains SDIRK2
on its own. The [pad](../current/README.md) needs the same time grid
when adding a direct current probe. BDF uses observed currents in the
step test.

The [bridge checks](check.py) cover three and four phases with and
without diode series resistance. They compare integrated capacitor
current with CΔV and integrated inductor voltage with LΔI. With 5 pF
junctions and 200 mΩ contacts, the three-phase case used 97,235 SDIRK2
steps in the first 100 µs on `3af5f2e`. BDF took 1,184 steps for 1 ms.
Tight tolerances can force very short startup steps. For these, BDF
and trap can integrate the checked junction charge Jacobian instead
of subtracting rounded charges. A zero-resistance contact also enforces
its voltage drop on Newton increments in BDF, trap and SDIRK2 while retaining the absolute KVL
acceptance check.

With SDIRK2, a grounded source feeding stored diode charge through
resistors uses the sum of the lead's KCL equations. The resistor
currents cancel. The error test checks diode conduction in amperes
and displacement in coulombs while preserving the individual stage
equations. An observed or controlled source current, a second drive
or an additional device load keeps the ordinary test. The split-lead
check at 125 µs uses ngspice 47 Gear with a 25 ns maximum step as a
reference for both output voltage and winding current.

BDF and trap can schedule discrete voltage switches when every control
has an independent DC, PWL or PULSE voltage source across its pins.
The [RC check](check.py) uses a hysteretic switch, both control polarities
and a dwell at threshold. For switched RLC networks with a winding,
a diode with series resistance and charge storage, at least one varying
control and `rtol` at most 1e−5, automatic selection prefers BDF. Mutual
inductance is allowed. The solver changes conductance only at accepted
crossings, restores the storage constraints and restarts at order one.

SDIRK2 still handles explicit state release, delayed lines, other
time-dependent device laws and moving storage. A successful `--fold`
quotient keeps its SDIRK2 trajectory. When the quotient declines, the
ordinary automatic selection runs, including compact replica detection.
When `--extract`, `--memory`, `--feed` or `--logic` declines, the
ordinary integrator choice remains available. For the BSIM4 match
line in Yocto 57, `--memory` took 4,296 SDIRK2 steps on `9b484b9`.
All three MOS shortcuts now fall back to 415 BDF steps. The first
miss crossed 0.6 V after 140.832 ps, within 1 fs of SDIRK2. Explicit
integration methods remain incompatible with these shortcuts.

A prebias clamp alone does not count as an independent drive.
For compact circuits with windings, automatic selection compares
`maxsteps × cbrt(rtol)` to `stop / maxstep`. A smaller left side
favors SDIRK2. This estimates the step margin for a BDF2 winding
refinement. Neither the estimate nor the method guarantees completion
within a given budget.

For compact CMOS chains, BDF resolves short steps near voltage corners
with differential charge increments. Tightening either tolerance used
to change the method. On `0d0c0a0`, the [six-stage chain](../transient/bsim.cir)
ran out of its 6,000 steps at 1.058 ns on this command.

```sh
out/mirch tests/transient/bsim.cir tran.rtol=2e-6 tran.atol=2e-9
```

With automatic BDF the chain reaches 10 ns and crosses 0.9 V at
1.315500 ns. The [compact check](../bdf_quality/check.py) varies the
two controls separately, compares this edge to ngspice 47 Gear at
0.1 ps maximum step and checks the integral of the output ammeter
against the load's `C × ΔV`.

When a feedback controller senses a winding terminal in a compact
network, automatic dispatch retains SDIRK2. The [PDN
cases](../../bench/unfamiliar/04_package_pdn_prbs/pdn_damped_prbs.cir) use dependent
sources for mutual coupling. Extrapolating the nonlinear current on
a sensed node can demand a step below the resolution of terminal
charge differences. Direct BDF still fails there. A unilateral
voltage follower leaves the winding eligible. The [paired check](../bdf_quality/check.py)
uses the first 2 ns at constant bias. Shortening this isolated
winding test to just 2 ps can still fail in BDF at startup.

For compact gates with feedback the extra increment test retains
recent accepted terminal motion over its physical duration. A cluster
of tiny steps can otherwise erase this history at a turning point.
Common-mode translation contributes nothing. The additional scale is
capped at 5% of the absolute voltage tolerance. The projected charge,
state and Newton tests remain unchanged.

[The public holdout](../../bench/unfamiliar/README.md)
with `--ng-method gear` preserved all 19 expected outcomes. Automatic
BDF took 22,120 and 22,719 steps on the coupled and shielded fabrics.
Across both, maximum differences from Gear were 4.83 fs on delay,
2.95 µV on victim extrema and 4.03 aC on supply charge.

In the [6T retention test](../stability/retention.py), the 1 nA kick
at TT drove direct BDF to a backward error failure at time zero on
`47fcc29`. SDIRK2 reproduced the independent small-signal growth rate
with both signs of the kick at TT, SS and FF. Automatic BDF now
passes all twelve combinations of corner, sign and step limit too.
After an initial Newton or backward-error failure, a compact circuit
with a PULSE or PWL current drive gets one larger bounded BDF proposal.
Other drive types may coexist. For current ramps alone, when every
first Euler charge increment from a ramp (slope × step²) is below the
resolution of the initial charge, try that proposal immediately. This
avoids filling the history with identical rounded samples. The same
Newton, backward-error and local defect tests apply.
Pass `--bdf` to the retention test to exercise this case.

`--generic` bypasses the shortcuts. A transient sensitivity still uses
SDIRK2. To compare derivatives and values on the same trajectory, pin
`tran.method=sdirk2` for the value run.

Read `stats.dispatch` or use `--explain` for the selection reason on a
direct integration. Independent regions can use different methods.
An integration failure propagates to the caller. The selector never
restarts the solve with a different method. Neither selection nor a
small local defect guarantees a particular delay or energy error.

### Compact latch hold

A circuit at an unstable DC solution stays there until something changes.
Newton corrections to rounded DC voltages can seed a latch and then
amplify that roundoff into a full swing. For fixed R/C, MOS with at
least one time-independent compact adapter and independent DC or
piecewise-linear drives, carry the DC state through each initial flat
segment. Check the transient stamp against both residual limits with
zero charge motion. Honor `maxstep`, clipping, current integrals and
source corners. A nonzero slope ends the hold permanently. Explicit
states, prebias, floating starts and general time-dependent devices
are ineligible. This deterministic equilibrium omits
the noise and mismatch that can determine retention in hardware.

A stateless behavioral voltage controller with level-1 MOS and
DC-only excitation can use the same residual certificate. In Yocto
27 on `9b484b9`, BDF and trap stalled on an untriggered controller.
Adding a 1 kΩ, 10 pF filter let BDF amplify roundoff into an oscillation
averaging 5.088992 V. Neither circuit has a startup disturbance.
All three integrators now give 4.950794646 V throughout the 200 µs
window. This equilibrium says nothing about stability.

Run `python3 tests/bdf/check.py out/mirch` to change the filtered
controller reference by ±1 mV over 1 ns. At 100 ns BDF and trap give
0.99989 V and 0.00660 V on the two branches. A behavioral clock or
integrator moving the reference also ends the equilibrium assumption.
Use BDF or trap for this perturbation test. SDIRK2 can still stall at
the beginning of the reference ramp.

During integration, the compact gate-drop defect compares against
recent terminal motion and the displacement at which one voltage ulp
uses the requested relative allowance. Multiply this latter scale by
the one-norm of the extrapolation error weights and by `alpha*h`,
as for the defect itself. The cap remains 5% of the absolute voltage
tolerance. A passing step limited by this noise scale keeps at least
its current step size. Rejected steps still retry. After eight retries,
halve or further reduce the proposal to get past a nearly constant
defect on a fast internal contact. State, projected charge and Newton
tests still have to pass.

Run `python3 tests/bdf_quality/check.py out/mirch --compact` with a
BSIM4 build. The symmetric 6T cell has gate, body and series contacts.
A redundant 10 ps breakpoint leaves the bias unchanged. At 400 ps
either keep the bias or inject a triangular 1 pA pulse of either sign.
The control case took 123 accepted steps at a 5 ps cap through 600 ps,
with zero rejections. Both signs grew from about 85 pV to 119 pV
differential after the pulse. The separate AC estimate of the growth
rate is 1.77e9 /s. It shares the device equations and assumes one
dominant differential pole. This check covers perturbations much
smaller than the default 10 nV absolute tolerance. It cannot certify
arbitrarily small seeds.

### Power and analog checks

Run `python3 tests/bdf/check.py out/mirch`. On the 20 µs floating-gate buck
in `buck(1)`, the SDIRK2 default in `23a2f1d` exhausted 200,000 steps
at 13.986 µs. Automatic BDF now finishes in 12,216 steps, with 2.53955269 V
at 20 µs. Explicit SDIRK2 still needs a higher cap. With a two-million-step cap it
took 319,777 steps and finished at 2.53955140 V. With both the excitation
and transistor polarity reversed all signs must reverse.

| Positive buck | Automatic BDF | Refined trap |
| --- | ---: | ---: |
| Final cycle mean output | 2.35112061 V | 2.35111767 V |
| Peak winding current | 5.09450926 A | 5.09450615 A |

Both methods share device equations. Independently, the load must
satisfy ∫I dt = C ΔV + ∫V dt / R. The switch-to-output voltage integral
must equal L ΔI plus the winding resistance times ∫I dt. The BDF
measurements closed both balances to within 0.03 ppm. On the
[body-diode buck](../transient/buck.cir) at `tran.rtol=1e-3`,
explicit BDF missed the refined reference by 24 µV at 20 µs, beyond
the existing 5 µV test. At 1e−4 the difference was 2.6 µV. That
threshold is a dispatch heuristic, with no global error guarantee.

The same check compares 159 MHz diode and BJT networks with a
known 1 ns pole. Their errors at 0.2 ns and 200 ns were below 0.1 µV.
A JFET clocked off at −5 V leaves the load resistor discharging the
hold capacitor in parallel with gate depletion capacitance. The
test checks the held voltage after 28 µs against that decay.

One counterexample matters even when voltages agree. A pulse can
end one representable tick before stop. Direct BDF can then lose the
JFET gate current or [bipolar base current](../transient/check.py)
when subtracting two rounded depletion charges. The JFET divider
predicts 140 nA at 25 ps, while explicit BDF gave less than 1 pA
in magnitude. A SIN drive enables instantaneous current projection
at every accepted BDF endpoint, including unrelated corners.
The test checks both the projected result and SDIRK2 without SIN.

For the [6T and 4×4 SRAM write cases](../../models/bsim4/latch.py),
use a converted FreePDK45 library. The stress sweep applies BSIM4 4.8.3 and all twelve combinations
of gate, body and source/drain selectors to the nominal VTG coefficients.
This changes the model settings for the experiment.

```sh
python3 models/bsim4/networks.py out/mirch "$FREEPDK45/process.lib" \
    --circuit latch array --method bdf trap --report
python3 models/bsim4/regeneration.py out/mirch "$FREEPDK45/process.lib"
```

With the controller, gate adapter and short-step charge changes on
base `23a2f1d`, all twelve settings preserved the 200 ps latch hold.
Both methods put the 0.2 V falling edge between 230.15 and 230.29 ps.
All four selected cells and their complements held the alternating
write within 0.1 V of their target rails at 300 ps, 40 ps after
wordline release. These observations check symmetry, polarity and
agreement across methods. Both methods share the device adapter.
The other rows start at unstable equilibria, so this test makes no
claim about retaining a previously stored bit there.

The [perturbation check](../../models/bsim4/regeneration.py) clamps
both bitlines high and keeps the wordline low. At 200 ps it injects
a triangular 1 pA differential pulse of either sign for 2 ps. For
selectors 311 the 1 GHz `G+sC` estimate gave 1.521e11 /s, about 2%
below the measured growth rate. Contact dynamics bend the admittance.
Fitting a real cubic to the complex admittance at 1 and 10 GHz gave
a positive root of 1.55280e11 /s. Replacing 10 with 5 GHz changed
the estimate by under 0.001%. The measured growth from 205 to 230 ps
was 1.55302e11 /s for BDF and 1.55447e11 /s for trap. Both methods
tracked the sign and stayed within 0.5% of the AC estimate across
all twelve modes. The cubic is a local approximation. Refining two
frequencies cannot rule out additional poles.

### Replaying the decision

From base `47fcc29`, the [focused test](check.py) drives two off MOS
banks of 32 devices each, with 0.5 pF gate-drain capacitance per bank and 1 pF load
through 1 kΩ. The 2 ns pole independently predicts 1.90709 ns to
half rail under a 1 ns ramp. Automatic BDF measured 1.907086 ns
in 131 steps and direct SDIRK2 measured 1.907083 ns in 904 steps.
The [ring](../transient/ring.py) checks
automatic BDF against ngspice Gear through ten crossings.

Run `python3 tests/bdf/driven.py out/mirch`
to compare a chain with a 5 fF load per stage. A unilateral follower
should leave delay and supply charge unchanged. The new default gave
the same 668.724 ps arrival and −614.246 fC charge with and without
the follower. Adding physical loads changed the answers.

| Chain | Automatic BDF steps | SDIRK2 steps |
| --- | ---: | ---: |
| 20 stages | 3,463 | 12,750 |
| 40 stages | 6,256 | 24,529 |
| 40 with a voltage follower | 6,256 | 24,529 |
| 40 with a 100 pH supply lead | 12,179 | 25,706 |
| 40 with a junction clamp | 6,173 | 25,634 |

The two methods differed by at most 7.30 fs and 13.0 aC. These
runs share device equations. The focused test separately checks
the known RC response to voltage, Norton-equivalent and sine drives.

Prepare the [ASAP7 TT kit and RVT cells](../../bench/pdk/MULTIPLIER.md).
Use one available CPU for each fresh simulator run.

```sh
run=$(mktemp -d)
python3 bench/pdk/multiplier.py tran --controls trial --report "$run/auto.jsonl"
python3 bench/pdk/multiplier.py tran --controls trial --method sdirk2 --report "$run/direct.jsonl"
python3 bench/pdk/multiplier.py tran --width 2 --power-up --controls trial fine \
    --ngspice "$NGSPICE" --report "$run/gear.jsonl"
python3 tests/transient/ring.py out/mirch "$NGSPICE" --report
```

The 4×4 trial started at 7×15 and ended at 8×15, predicting 105 then
120. Both passed. One pinned pair took 2.995 s for automatic BDF
(1,777 steps) and 21.843 s for SDIRK2 (7,433 steps) from generation
through consumption, with 23.75 MiB peak child RSS each. Last entry
into the final bands was 212.23213 versus 212.23219 ps. Signed supply
charge differed by 4.09 aC. On the powered 2×2, maximum differences
across trial and fine versus finer Gear were 1.33 fs for a bit time,
4.70 µV for extrema and 0.091 aC for charge. All share model equations.
One timing pair under load cannot establish a general speedup.

To exercise the revised feedback guard, append `--bondwire` and
use `--controls trial fine` in the first command. With a 100 pH
lead and 0.1 Ω series resistance the same 105 → 120 launch selected
BDF in 3,597 and 4,904 steps. Across the two grids the largest
differences were 1.09 fs for bit times, 1.26 µV for extrema and
0.148 aC for supply charge. These compare two adaptive grids with
the same charge solver.

Two counterexamples narrow the rule. In the [startup witness](../transient/check.py)
a driven latch released exactly at its midpoint can stall under BDF.
On the [BSIM4 chain](../transient/bsim.cir), change the source to
`Vdd pin 0 1.8` and insert `Rpin pin mid 0.1` and `Llead mid pwr 100p`.
Even with the initial winding guard, direct BDF exhausted 6,000
steps at 1.014 ns. SDIRK2 completed 10 ns in 4,454 steps. A package
inductor can also change which gates are in a feedback loop.
The revised regenerative guard follows floating voltage constraints
and recognizes body-tied supply returns reached through R or L.
A rail used as a signal drain or source retains the full guard.
All voltages, charges and winding modes still face their ordinary
defect checks. Explicit BDF now takes 13,270 steps at a raised cap.
The original 6,000-step budget selects SDIRK2 and completes in 4,445.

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

### Spending the fifth-order error budget

On smooth compact ramps, a constant normalized defect of about 0.12
gave unit growth under the original PI controller at order five.
The new controller targets 0.5 there. It also responds more strongly
to rising errors. All acceptance tests and the growth ceiling stay in
force. On very short steps we retain the accepted charge Jacobian by
swapping buffers when available. Later retries can reuse that same
Jacobian until time advances. Every new endpoint still needs a physical
stamp.

Run with the [ASAP7 kit and ripple fixtures](../linear/README.md).

```sh
MIRCH_THREADS=1 python3 tests/linear/ripple.py --mirch out/mirch \
    --method bdf --case timing charge reverse --bits 8 16 --control loose very
MIRCH_THREADS=1 python3 tests/linear/ripple.py --mirch out/mirch \
    --method bdf --case power --bits 8 16 --control very --ref-step .125 \
    --ref-fine --ngspice out/references/bin/ngspice-47 --cache out/process/cache/asap7
```

For the timing case at `1e-6/1e-9` on one x86-64 thread, compared to
`634f444`, more trials failed but total work fell. Wall times are single
CLI observations on a shared host.

| Bits | Accepted | Rejected | Device evaluations | Seconds |
| --- | --- | --- | --- | --- |
| 8 | 4108 → 3318 | 35 → 171 | 8553 → 6969 | 3.31 → 2.79 |
| 16 | 7852 → 6352 | 38 → 325 | 16057 → 13349 | 11.93 → 9.59 |

Carry delays moved by less than 0.005 fs. On the power ramp, the
largest differences from refined ngspice Gear were 3.71 fs for carry,
4.72 fs for word settling and 0.0064 aC for supply charge. The two
simulators share the same compact model. Watch the rejection cost on
rough signals where a smooth fifth-order estimate can be optimistic.

### Projecting private BSIM4 contacts

A near-ground contact can set the step even when all external voltages
are well resolved. At order five estimate the local effect of its charge
defect. For a degree-six Q(t) with exact history, extrapolation misses by
the BDF derivative error times the distance to the oldest predictor
point. The projected defect applies the Newton inverse to α times that
miss. Divide the private response by α times the distance, capping the
distance at 6h when the history spans longer. This omits the additional
one in the nonstiff state divisor, since a stiff mode can attenuate
the endpoint correction to Q. It is a leading-order estimate. At channel
reversals and other nonsmooth points the ratio can be wrong.

Keep the full projected response on external nodes, lower orders and
trap. Every node still participates in the state test, and measured
currents, regenerative gates and Newton balance retain their own tests.

Run `python3 models/bsim4/portable.py out/mirch-models` after `make models`.
It adds gate, body and diffusion contacts to the synthetic inverter.
Capacitive feedthrough should lift the lightly loaded output above 1.2 V
on the input rise and pull it below zero on the input fall. With a 20 ps
step ceiling, BDF took 933 accepted steps versus 1,164 on `f2f8c27`.
Compared with trap at ten times tighter tolerances, both half-rail times
differed by less than 0.02 fs, both peaks by less than 1 µV and supply
charge by less than 0.05 aC. Both runs share the transistor equations.

### Predicting quiet devices

The [compact predictor](../transient/README.md#predicting-quiet-compact-devices)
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

## Continuous PWM controllers

A pulse can reach a level-1 gate through a continuous network of
grounded behavioral voltage sources. For coupled windings with a
resistive load and diode storage behind positive series resistance,
auto can select corrected BDF5 when every gate has such a path.
The controller may read grounded capacitor voltages and independent
DC or pulse drives. It can include integrals and continuous corners
such as LIMIT. The signal paths between the behavioral sources must
be acyclic. Gate overlap capacitance, other loads on a control output,
discrete predicates, current inputs and derivatives rule this out.
Use a DC start and `rtol` at most 1e−4.

The dense polynomial supplies an interior sample for the same
quadratic crossing search used by SDIRK2. Retry the shorter step,
keeping the nonlinear and projected error checks. No slope jump needs
to be applied to a capacitor on these unloaded outputs. The step
controller targets one third of the projected allowance and limits
smooth full-order growth to 1.125 to reduce repeated loss of the
divided-difference correction.

Run `python3 tests/bdf/check.py out/mirch`. Its flyback checks that
the initial 0.6 V clamp releases and that integrating the error,
including time spent clamped, gives the measured final duty command.
The output at 6 µs agrees with SDIRK2 within 2 µV. A second check
compares peak drain voltage within 0.5 mV.

In Quetta case 07 at `e749ae1`, SDIRK2 spent a million steps on
6.515 µs of a 100 µs startup. The original 12 V command keeps the
controller on its 0.75 V clamp throughout. BDF gave 11.295951 V
at 95 µs in 978,812 accepted steps. Lowering the reference to 8 V
released the clamp and gave 13.727149 V. These are startup values.
Check phase separately before relying on fast secondary ringing.
With the original reference, tightening `rtol` and `atol` by 100×
and allowing four million steps moved the output by 11 µV and the
secondary minimum by 0.6 mV, but the instantaneous secondary voltage
at 8 µs changed from −2.509 V to −2.265 V.

### PWM with gate overlap charge

For uncoupled windings, auto and BDF can also follow a continuous
controller knee upstream of or within a stateless gate driver. Each
driver must prescribe Vgs directly. Level-1 gate overlap capacitance
can draw current, but extra gate loads, current or power measurements,
and feeding a floating gate back to the controller exclude this path.
A change of command slope can change displacement current instantly.
The interpolation check in this case is for voltage measurements.

On `9cc8025` Yocto V8-01 stopped at the 50 ns start of a gate ramp.
Allowing a direct LIMIT alone let the incoming BDF history carry a
slope past the clamp. Vgs at 60.01 ns overshot 10 V by 3.74 mV.
Restart the stencil after accepting a located knee, including an
exact hit with no crossing retry. Run `python3 tests/bdf/check.py out/mirch`.
Two 10 V pulses with 580 ns plateaus and 10 ns ramps give 11.8 µV·s.
With the channel off and diode moved to the fixed rail, Cgd draws
20 mA during a rise. The parallel RLC response predicts 9.81353169 V
at 60 ns and BDF agrees within 0.1 µV. Removing Cgd leaves Cgs
charging through the driver and the original output at 10 V.
The PMOS counterpart in Zepto Z1-01 drove the absolute gate near zero
while Vgs was near −10 V. At 640 ns on `d643c49`, rounding the gate
minus the rail repeatedly lost the next correction. Multiplication
by C/h made that a large displacement current. BDF now includes the
subtraction remainder in the compensated Newton correction and keeps
the original KVL and KCL acceptance tests. With Vgs reversed the gate
area is −11.8 µV·s. The channel-off RLC test gives the same dip.
The voltage checks do not establish one-sided branch currents at a knee.

In Yocto 28 on `9b484b9`, SDIRK2 needed 6,181,662 steps to reach
200 µs. Projected BDF took 288,735. Its 160–200 µs average was
2.066381 V, within 0.4 µV of SDIRK2. The 11.989 V initial output
winds up the integrator against its lower limit. Do not use this
startup average as a regulated output prediction. To exercise a knee,
`check.py` instead sets an 11.8 V reference. At 8 µs the command
has risen from 0.05 V to 0.178826 V. The test integrates the measured
error to check the command independently, then tightens both tolerances.

## Inductors and trapezoidal integration

For a lightly loaded tank try `tran.method=trap`. One backward Euler
step at startup and after each corner supplies the initial flow. Later
steps solve `2 ΔQ/h + F(new) + F(old) = 0` using the same nonlinear
terminal charge, projected defect and Newton checks. Trapezoidal
integration preserves the energy of a linear, lossless LC mode after
startup in exact arithmetic. Phase still drifts. Stiff or discontinuous
excitation can produce alternating numerical currents. Replay with a
smaller step and a damping method before trusting a ringing waveform.

BDF3–5 lack A-stability. For each winding, including coupled or saturating
ones, fit a cubic to the last four accepted winding voltages on their
actual grid. Use the flux derivative after subtracting the series
resistance drop, which can mask ringing on a DC plateau. For a single oscillatory mode, `v'' + b v' + w² v = 0`.
Differentiating gives another equation for the damping coefficient and
squared natural frequency. Require a peak voltage exceeding eight
times both the absolute tolerance and the estimated roundoff floor.
When two successive frequency estimates agree within 15%,
`|b| < 0.4 w` and `w h > 0.04`, return to BDF2. Renew the hold for
half a period while this persists, with a lower threshold of 0.001
radian per step during the hold. The order then grows with new history.
A source corner clears the estimate. Neither rejected trials nor dense
samples advance this test.

For the switched converters above, use a corrected fifth-order formula
on a full stencil. The winding trigger is 0.25 radian per step (about
25 steps per period) once five history points are available. Startup,
the hold interval and the linear free LC tank retain the stricter guard.

On a uniform grid BDF5 damps a resolved imaginary pole by about
`(w h)^6 / 6` per step. Blend the derivative with the sixth divided
difference to remove at most 7/8 of this leading damping term. On the
actual grid let `s = (t_new − t_oldest) / h` for six past points.
The derivative difference `D6 − D5 = (Q_new − Q_pred) / (s h)`
uses the same degree-five extrapolation as the error test. Add
`(7/8) min(1,s/6) clamp(2(s−5),0,1)` times this difference to D5.
This keeps the method fifth order. Newton uses the corresponding
implicit weight for every storage term, including mutual flux.

The taper matters on growing grids. For example, at a repeated growth
ratio of 1.08, applying the uniform-grid correction coefficient to
`y' = 0` produces a parasitic root of modulus 1.056. Here `s < 5`,
so the method reverts to BDF5 (0.884). This check does not establish
stability on arbitrary grids. Keep the original BDF5 state error factor
and all projected charge checks. The PI controller targets one sixth
of the local allowance on these corrected steps. More aggressive targets
saved further steps but hurt winding-current accuracy.

An [analytic switched pair](../bdf_quality/check.py) with opposing
winding directions checks both signed currents and voltage after
10.125 cycles. See the [half-bridge comparison](../seams/README.md)
for a nonlinear example with a conducting rectifier.

This is a local heuristic. Several superposed modes can mask each other,
a driven voltage can resemble ringing, and an active oscillator may have
no windings. The defect and residual checks still apply at every order.
Check energy and phase over the duration of interest.

```sh
python3 tests/bdf_quality/check.py out/mirch
out/mirch examples/power/buck.cir tran.method=bdf
out/mirch examples/power/buck.cir tran.method=sdirk2
```

Starting from `47fcc29`, a 1 µH / 100 pF tank at 1 V and 0 A
should reach phase 63 radians at 630 ns with 50 pJ unchanged.
At `rtol=1e-6` BDF reduced order once. Relative energy loss was
4.92 × 10⁻⁶ and phase lag 0.575 mrad. Trapezoidal integration gave
3.97 × 10⁻⁹ and 0.144 mrad. Raising the trigger to 0.1 radian per
step skipped the reduction and increased BDF energy loss to 3.08 × 10⁻⁵.
Adding 100 Ω or 100 kΩ in series retained order five without reductions
and matched the damped minimum or the real-pole discharge.

The buck replay fell from 405,358 BDF steps to 129,400 with 25 order
reductions. SDIRK2 took 234,340. The post-load minimum was 3.20237548 V
versus 3.20237624 V with SDIRK2. Tightening BDF to `tran.rtol=5e-5`
and `tran.atol=1e-6` gave 3.20237559 V. The [supply lead
experiment](../../bench/pdk/MULTIPLIER.md#supply-lead) includes a case
where SDIRK2 still finishes in fewer steps. Explicit `tran.method=trap`
on the same buck exhausted two million steps before 28 µs of 164 µs.
On the [2 nV latch](../../bench/analog/latch.cir), alternating zero
and roundoff-sized defects used to collapse the trapezoidal step size.
Suppressing PI reductions when the defect is below 0.1 of budget got
the first 100 mV separation at 17.72742 ns, within 0.12 ps of exponential
growth. Every trial still has to pass the original error checks.

### How long does a nonlinear tank keep its energy?

[Yocto V8-16](../bdf_quality/check.py) starts a 1 µH winding at 0 A
and `Q = (v + 0.5 v³) nC` at 2 V. The conserved energy is
`∫ v dQ + L i²/2 = 8 nJ`. Substitute `v = 2 cos θ` into that identity
and use `dQ/dt = −i` to integrate a quarter cycle. The predicted
period is 325.853707 ns. Check the last falling zero as well as energy
after 20 µs because amplitude errors change the period.

At `rtol=1e-6`, `9cc8025` dropped to BDF2 123 times in 51,799 steps.
Energy rose 462 ppm and the 62nd falling zero lagged 17.3 mrad.
The rapid change in differential capacitance near zero trips a guard
built for a single sinusoid. Tightening the full-order step controller
alone still gave 116 drops and **1,060 ppm** growth.

For an RLC network with one winding and voltage-dependent capacitance
or nonlinear flux, use the tapered 7/8 correction and 0.25 radian
trigger above with the free-tank target of 1/128 of the local allowance.
This includes positive resistors and independent sources. Explicitly
time-varying storage, switches and controlled sources do not qualify.
All state and charge tests still apply. No state is rescaled.

The replay now takes 24,367 steps with no order drops. Energy falls
2.80 ppm and the zero leads by 0.110 mrad. At `rtol=1e-7` the loss
falls to 0.296 ppm. These are accumulated integration errors. The
method does not conserve energy exactly. A 1 V start still gains
2.37 ppm at `rtol=1e-6`.

Run `python3 tests/bdf_quality/check.py out/mirch` for the tank, its
nonlinear flux dual, heat in a 10 kΩ shunt and an exact driven sinusoid
with a 40 Ω load. The load matters. At 100 Ω with the compensating
fundamental current reduced to 20 mA, that driven orbit is unstable.
Integrating the linearized equations `δq′ = −δi − δv/R`,
`δi′ = δv/L`, `δv = δq/Q′(v)` on the two basis vectors for one
period gives a largest multiplier of 2.24 (RK4, 512 intervals),
versus 0.916 at 40 Ω. Long runs can diverge from that unstable orbit
even with small local errors.

### Grounded MOS gates and nonlinear ringing

Winding coupling is unnecessary for a pulse-driven switch to excite a
long train of oscillations. The same corrected BDF5 formula described
below also covers level 1 and BSIM4 channels with grounded source
and bulk, ground-referenced pulse drives, a load, external capacitance
and junction storage behind positive contact resistance. Each gate is
directly driven. With BSIM4 each driver can instead have one series resistor. The circuit
starts from DC. The order guard and all charge tests remain active.

Run `python3 tests/bdf_quality/check.py out/mirch-models --compact`.
For a saturated channel sinking a quadratic current ramp into 20 nH
and 1 nF, the analytic drain voltage after 200.125 periods is
4.955706 V. At `9b484b9` ordinary BDF took 76,278 steps and gave
5.014766 V. Corrected BDF took 11,328 steps and gave 4.955918 V.
A separate boost test compares BSIM4 output and inductor current to
SDIRK2 with and without a gate resistor.

On the Yocto unsnubbed boost, SEPIC, Ćuk and BSIM4 flyback, BDF
took 422,183, 368,671, 378,987 and 806,108 steps. Tightening to
`tran.rtol=5e-7 tran.atol=5e-10 tran.maxsteps=4000000` changed
the reported output voltages by less than 2 µV. At 55 fast-node
samples the largest shifts were 3.4, 1.0, 2.7 and 30 mV respectively
(rounded up). Use `sw` for the first three and `sec` for the last,
with `random.Random(700).sample(range(1, stop_us*10000), 55)` in
100 ps units. These comparisons cannot bound global phase error.

The resistor-fed SEPIC exposed a separate roundoff problem. Subtracting
two compact terminal charges can lose bits in both endpoint sums. On
small BDF displacements where both terminal tangents agree within one
part per million of total motion, estimate both operand scales from
the available terminal magnitudes when checking the tangent integral.
The Newton, KCL and tangent-spread limits are unchanged. This is a
roundoff estimate, not a bound on compact-model error.

The four-element gate reduction in the same test failed at a 34 µs
falling edge with a 6.78 × 10⁻²¹ s step at `9b484b9`. After 100 ps
the drive has fallen to 4.975 V. BDF gives 4.98896423 V at the gate
versus 4.98896383 V with SDIRK2. The full Yocto SEPIC with gate and
winding resistance now takes 593,735 steps. Its output average is
3.96664034 V versus 3.96664030 V with the tighter controls above.

### Floating MOS gates and nonlinear ringing

A high-side gate can follow its source while an ideal pulse fixes
`Vgs`. For the coupled level 1 MOS rectifier path, require each gate to
be driven relative to ground or its own source. Check both polarities.
A drive referenced to the opposite winding can feed motion back into
the gate and stays outside this rule.

An uncoupled winding network with floating pulses can use the same
BDF correction when each driver reaches its insulated gate through
one series resistor. Require its own source as the pulse return and
exclude other conducting paths at the gate and driver. All overlap
and package capacitances remain in the solve. This selection is local
to BDF. The automatic integrator selection stays the same.

For these converters, a small amplitude loss can shift the resonant
frequency through the diode capacitance. At full order use
`clamp(2(s−5),0,1)` of `D6 − D5`, with the same step-growth taper
and BDF5 error tests as above. Slow both PI gains to 30% of those for
the switched rectifier so that the correction varies less within
a cycle. On each reverse-biased junction compare its tangent capacitance
to the secant `ΔQ/ΔV`. For the largest relative discrepancy `d`, target
`1/(6 + 90 min(d/0.04,1)^4)` of the allowed defect. This empirical
choice recovers the 1/96 target at 4% mismatch. Neither the requested
duration nor the remaining step budget enters this controller.

Run `python3 tests/bdf_quality/check.py out/mirch`. Two source-referenced
drivers excite opposite windings. The analytic linear response after
200.125 periods exposes an 89 µV voltage error and a 3.4 µA current
error. Replacing the coupled pair with two independent leakage
inductances and adding 5 Ω gate resistors leaves this prediction
unchanged because the test gates draw no current. In a single leg on
`afbe1b5` the order-two fallback took 106,605 steps and missed by
28.47 mV. Corrected BDF5 takes 12,471 steps and misses by 89 µV.
Move the diode capacitances onto the resonant nodes and compare
with independent RK4 integration of the two-state circuit. Doubling the
RK4 grid moved the voltage 0.16 µV. The earlier 99% correction with
a 2% discrepancy threshold took 10,015 steps, with errors of 103 µV
and 5.2 µA. The full tapered correction takes 9,994 steps, with errors
of 96 µV and 0.12 µA.

Why change both settings? On the Ronna three-winding forward converter
the old proposal took 1,062,465 steps to reach 300 µs with an increased
step cap. Raising only the discrepancy threshold to 4% gave 987,697
steps but shifted a sampled secondary voltage by 2.32 V versus a 20×
refinement of the original method. Restoring the full divided
difference gave 987,637 steps and a 0.28 V shift. Against its own 20×
refinement, the output average over the last 100 µs differs by 0.87 µV
while the worst of 55 secondary samples differs by 0.30 V. Samples
use `random.Random(700).sample(range(1, 3000000), 55)` in 100 ps units.
Use `tran.rtol=5e-7 tran.atol=5e-10 tran.maxsteps=3000000` to refine.
This comparison guided tuning. It cannot establish the winding phase.

For separate circuits run `python3 tests/quetta/ringing.py out/mirch
--case q06 --case q20 --case q21`. The largest sampled differences
were 22 mV, 113 mV and 22.48 V respectively. The large late-phase
uncertainty in the current doubler persists.

## Last representable retry

When a solve fails two clock ticks ahead, adding a quarter of the step
to the current time can round back to that time. BDF, trap and SDIRK2
retry at the interior tick with the usual acceptance checks. On
`7cf6229`, [check.py](check.py) exposed a singular two-tick matrix in
BDF and trap and a failed SDIRK2 Newton solve on a 4 V ramp. With the
retry the homogeneous capacitor stays at 0 V and the ramp reaches
2 V then 4 V. A failed one-tick solve still reports its original error.

## Compact terminal charge at a corner

The StrongARM comparator and four-stage Dickson pump in
[compact.py](compact.py) exercise short pulse edges at CMG contacts.
On `23a2f1d`, BDF failed near 20 ps on the comparator and 10 ps on
the pump. At a private CMG contact, source charge can nearly cancel.
The residual of the difference then grows as the step shrinks. In a
separate [diode case](check.py) the 1 mA edge takes one clock tick,
so a retry at a smaller step is impossible.

* On short steps or stalled corrections, BDF and trap can use the same
  checked charge increment as SDIRK2. Integrate both endpoint Jacobians
  over the state increment, including its low bits. Both tangents and
  the sampled charges must agree within their respective bounds for the
  entire connected storage network. Account for BSIM4 source and drain
  reversal. Carry accepted corrections into BDF history. Time-dependent
  storage keeps the sampled charge difference.
* When a sampled charge is used and the Newton update is small, count
  cancellation in BSIM4 terminal charges and CMG 107 contact charges.
  The separate physical KCL cap stays in force. Damping limits trial
  voltages, and a stalled correction or residual gets a fresh Jacobian.
  Acceptance still checks the undamped update.

With a model-enabled binary and the prepared ASAP7 all-corners kit, run

```sh
python3 tests/bdf/check.py out/mirch
python3 tests/bdf/compact.py out/process/asap7-corners
python3 tests/stability/retention.py out/process/asap7-corners --bdf
```

With the charge correction, the diode matched the Shockley prediction of
0.714674310564 V. Reversing the comparator inputs reversed the decision.
The falling side crossed 350 mV at 40.748 ps for either polarity. The
pump reached 0.916038 V at 1 ns from 0.7 V. Against SDIRK2 at
`rtol=2e-6`, BDF and trap differed by less than 0.01 fs in the crossing,
0.036 µV in pump voltage and 0.12 aC in the two integrated source
charges. All three methods share the underlying device laws. Agreement
checks the time integration and leaves the device models unvalidated.

What if neither output has reached a rail? The optional comparator
check also drives 0.5 and 1 µV differential about a 0.5 V common mode.
Swapping the inputs must swap the outputs. During early regeneration,
doubling this small differential should double the response. With
`00e080a`, BDF at `rtol=1e-5 atol=1e-8` gave 2.11025 and 4.22041 mV
at 90 ps, growing to 33.8187 and 67.3829 mV at 110 ps. The signed
output difference after exchanging sides agreed within 64 nV.
Removing the directional predictor changed either output voltage
at 110 ps by less than 0.11 µV. With 1 µV input the test also
checks trap at `rtol=2e-6 atol=1e-9` for both polarities. A clock
corner could stall integration in just one orientation.

For the 1 µV case, ngspice 47 Gear gave 67.367–67.406 mV at 110 ps
across both polarities and 10, 5 and 2.5 fs maximum steps. Use
`comparator(reverse, small_signal=1e-6)` up to the transient line,
the TT cards and OSDI translation from the
[adder reference](../linear/ripple.py), 25 °C, 0.7 V supply, KLU,
`maxord=2 reltol=1e-5 abstol=1e-12 vntol=1e-8 chgtol=1e-21`, and
interpolate the differential voltage. Refinement was nonmonotone.
The spread and the common device model limit this comparison.
No mismatch or noise is included.

The same compact test drives 11 + 00 through a two-bit ripple adder
at 25 °C. Compare a direct supply with one behind a 100 µΩ shunt at
`rtol=1e-6`, `atol=1e-9`. Both should change from carry low to
carry high with both sum bits low. On `0d0c0a0`, the first ramp could
stall when *one* terminal exceeded the √ε displacement screen. Switching
the entire component to sampled differences at that point multiplied
charge roundoff by the BDF coefficient.

Use the [short-step charge tests](../transient/README.md#displacement-current-near-a-breakpoint)
with the cubic displacement screen. In BDF and trap the static Newton
correction also uses the low bits of the state increment. The physical
checks still use the rounded endpoint. Both supplies gave a 350 mV
crossing at 55.4675 ps and
delivered 2.08244 fC in 150 ps, in under 1,700 accepted steps with
no Newton retries. The near-ideal shunt checks sensitivity to
conditioning, without independently validating charge accuracy.

### Tight compact ramps

BDF and trap try the differential calculation on stalled Newton solves
and when `h ≤ ∛ε t`. This changes when we evaluate the two tangents.
Each connected component still has to pass the displacement, tangent
and charge tests. A tangent change above 1 ppm has three possible routes.

* In the absolute test, keep the change within ε times the charge operand
  scale, the relative bound `√(0.001 rtol)` on total motion and 1% of the
  absolute Newton residual budget after conversion to current.
* A terminal charge formed by subtraction can lose multiple ULPs.
  If the sampled discrepancy and the tangent spread both fit the
  existing 64 ε operand bound, also allow `√(0.001 rtol)` times
  the **net** increment. Opposing currents tighten this bound.
* During a fast ramp, the displacement current itself can be much larger
  than that absolute budget. Require the integrated tangent to match the
  sampled difference within **one** ε on the operand scale. Also require
  `|b − a| ≤ √(2 rtol) |(a + b)/2|` for the endpoint Jacobians applied
  to the displacement. This estimates smooth trapezoidal error from
  squared relative variation. Cancellation tightens the test. Smooth
  endpoints can still miss a kink inside the step.

The middle test matters on fast, skewed inputs. On the 4-bit SS adder
(0.8 ps ramps, seed 2, `rtol=1e-6 atol=1e-9`), a private source changed
by 3.88 × 10⁻³⁵ C between endpoint tangent estimates. This was just over
1 ppm of total motion. The discrepancy with sampled charge was already
15 times greater than that spread. One terminal then disabled the
quadrature across the whole group. On `00e080a`, 12,000 steps reached
only 8.001 ps. With the net test, seeds 2, 9 and 10 complete 500 ps in
under 7,400 steps. See the [adder checks](../linear/README.md).

At `rtol=1e-7 atol=1e-10`, on `39c8f5a` the comparator and pump each
spent 10,000 steps around the first pulse. The tight runs in
[compact.py](compact.py) now take about 3,400 and 7,100 steps. The second
pump clock connects only to two capacitors. Its integrated current
matches `20 fF × (ΔV(n2,b) + ΔV(n4,b))`, about −12.8043 fC.

For an independent check, use the [ASAP7 Xyce runner](../../bench/asap7/check.py)
with `comparator(True)` and `PUMP` up to their `.tran` lines, TT at
25 °C, 0.7 V supply, Xyce 7.10 ADMS Gear, `reltol=1e-7 abstol=1e-14`.
Interpolate the falling 350 mV crossing on `om`, integrate `i(Vdd)` for
the comparator and `i(Vphi1)` for the pump by trapezoids. At 25 and
12.5 fs maximum steps the crossing was 40.747925 and 40.747947 ps.
The pump ended at 0.91603799 and 0.91603809 V. Mirch gave 40.747955 ps
and 0.91603792 V. Refinement need not be monotonic. These comparisons
test the numerical calculation with shared model assumptions.

### Alternating branch current under trapezoidal integration

At 27 °C the measured shunt in [compact.py](compact.py) exposed a
different failure on `b036471`. The supply current alternated by about
18 pA even as the step fell to one clock tick near 28.27 ps. Shrinking
the step preserved that component of trap's algebraic recurrence.
A converged voltage and charge trajectory alone did not resolve it.

For affine drives and time-independent compact storage, a rejected
current prediction can trigger the same two-scale linearization used
for source corners. Extrapolate both the algebraic correction and the
charge rate. Freeze all voltage columns contributing to storage,
retain the low bits of algebraic contact drops, then re-evaluate the
devices. Require identical stored charge, instantaneous KCL and the
voltage equations. Retry the original current test. This does not
damp a physical storage mode or authorize an unchecked current sample.

Even a small voltage correction omitted at a storage node may spoil
that KCL check. In the comparator with a 1 µV input differential, the
first extrapolation after the clock rose left about
1.05 pA of residual at three contacts, over twice their limits.
Refine until the static Jacobian times the omitted voltage motion
costs at most one tenth of the absolute current floor at every node.

At `rtol=1e-6` and `atol=1e-9`, BDF and trap now resolve the carry
crossing at 55.511 ps and the delivered charge at 2.08381 fC in 150 ps.
This tests consistency of two integrators with a shared device model.

### Stop just after a source corner

The [gate corner check](../bdf_quality/check.py) ends a BSIM4 gate
ramp one or 65,536 time ticks past 125 ps. With gate leakage off
and finite electrode resistances the internal gates cannot draw an
instantaneous displacement current through the contacts. The 1 fF
external capacitor alone gives ±13.33333 µA on the two ramp polarities.

On `92b92b5` the single-tick run failed with `E_SINGULAR`. The
algebraic jump calculation began its extrapolation at a tiny fraction
of the remaining time. Give its initial three linearizations at least
one tick each before refining further. No transient step crosses the
requested stop. The longer run failed with `E_STEP` because the defect
extrapolated rounded charges while Newton used corrected differences.
Predict both Q and x with the accepted increments and their low bits,
including the oldest interval and the trap current history's companion
charge estimates. With both fixes the initial current is within
0.03 fA of the capacitor prediction and the longer run within 1.5 pA,
including the contribution through finite contacts.

Run `python3 tests/bdf_quality/check.py out/mirch --compact` with
BSIM4 available to check both BDF and trap.

### Does the contact solve survive a different corner?

On `2a717b1`, a more accurate sum of opposing currents exposed a second
failure in the [two-bit adder](compact.py). At 27 °C the TT run reached
30 ps, then trap exhausted the representable timesteps. BDF finished.
Changing the temperature by a degree could change the outcome. To replay
the 96 combinations, use the [all-corner ASAP7 kit](../linear/README.md)
and run

```sh
MIRCH_THREADS=1 python3 tests/bdf/compact.py out/process/asap7-corners \
  --mirch out/mirch-models --ripple-sweep --jobs 4
```

The sweep varies TT, SS and FF, eight temperatures from −40 to 125 °C,
100 µΩ and 50 mΩ shunts, and 7.5 and 10 ps input ramps. It requires both
methods to compute 11₂ + 00₂ + 1 = 100₂ and agree within 2 fs on the
carry crossing and 0.5 aC on supply charge. A shared device model still
limits this comparison.

Trap failed 13 of 96 runs before `6795378`. Rounding the nearly equal
pin and internal voltages separately perturbed the contact drop on tiny
steps. Applying the contact equation to the same compensated increments
as the charge equation helped, but left one failure at SS and 0 °C.
Including the residual of the accepted contact voltage prevents that
error from accumulating. Both methods then completed all 96 cases with
the original absolute residual checks.

## When a sine needs a derivative

A loop of ideal voltage sources and capacitors can fix a capacitor
voltage. Its source current then depends on the source slope. A cut
containing only current sources and windings has the dual problem.
When passive networks have neither structure and the coupled inductance
has full rank, BDF and trap can omit repeated endpoint projections.
The test first contracts positive capacitances, then checks that ideal
voltage edges form a forest. Removing windings and current drives must
leave every node connected to ground. A junction with positive series
resistance isolates the internal storage. Only a positive depletion
capacitance allows this test to count the series contact as a return.
[Analytic controls](check.py) add each kind of constraint separately.

On Ronna 05 the 12-pulse rectifier used 513,651 factorizations against
4,755,879 at `afbe1b5`. At 2.9 ms the output changed by 0.61 µV to
214.879951 V. Tightening both tolerances tenfold on the old path gave
214.879902 V. ngspice Gear with a 5 ns step cap gave 214.8802 V.

### Current-excited tanks

On Ronna 04, SDIRK2 exhausted a million steps at 89.30 µs. BDF reached
150 µs but dropped order 22 times, with a late peak of 157.615 V. At
100× tighter tolerances BDF and trapezoidal gave 157.752 and 157.753 V.
The current-driven MOS tank path uses BDF with a smaller step controller
target at order five to limit phase drift. All acceptance and winding
guards still apply. The default now gives 157.763 V in 41,979 steps.
The test exchanges the kick and observation ends. Explicit trapezoidal at
default tolerances remains less accurate here (158.795 V).

### Turn-on between adjacent timestamps

A 100 fs gate rise starting at 100 µs can move a level 1 channel
from cutoff past the 10 pA absolute guard in one representable time
tick. At `afbe1b5` the `knee` case in [check.py](check.py) stopped with
`E_STEP`. With no body effect and unchanged drain polarity, the
interpolated overdrive is affine. The largest positive overdrive and
largest absolute drain voltage bound the channel current along this
chord by the saturation formula including channel length modulation.

On a single tick, BDF and trap also accept this guard if the bound
fits in 1% of each terminal's relative current budget after subtracting
the bound from its sum of current magnitudes. Newton, charge and
observation tests still apply. This argument covers the interpolating
chord and cannot certify arbitrary sub-tick motion. Run
`python3 tools/test.py bdf` to check −1.06 A at the supply for the 1 Ω
load and 60 mA channel, and retain the refusal without the load.

## Isolated secondary at clamp release and motor back EMF

For a converter with independent gate pulses, positive resistances,
level-1 channels and junction storage behind contacts, auto can also
select ordinary projected BDF with an immediate `.ic` release on coupled
windings or undelayed sinusoidal back EMF on a winding load. Junctions
alone can supply the electric storage in the latter case. The existing
full-rank and `rtol <= 1e-4` checks still apply. These extensions leave
the corrected fifth-order stencil off.

An absolute voltage clamp grounds the secondary during bias. After
release, sum KCL over the island. If its only remaining connection is
one resistor to ground, that current must be zero even during switching.
Translate the whole island before projecting the released state, retaining
private junction drops and the original clamp current. A capacitor across
the isolation barrier invalidates the argument.

Run `python3 tests/bdf/check.py out/mirch`. With 10 Ω across the load,
1 kΩ under the return and a 10 V clamp, expect 99.009901 mV on the
output capacitor. Adding 1 µF to ground holds the return initially at
9.900990 V and gives it a 1 ms decay. The test integrates the secondary
voltage against self and mutual flux. A separate pulse-driven leg uses
one full sinusoidal cycle to eliminate the back EMF from volt-second
balance.

On consolidated case 01.08 at `e0ede08`, all three time integrators
stalled by 204 ns. Automatic BDF now averages 24.09346 V over 150–200 µs.
Tightening both tolerances tenfold gives 24.09753 V, close to trap at
24.09721 V. Allow for several mV of integration error in the default
average. The 10 V clamp leaves only about 20 µV across that output.
For 01.06, nominal and tighter motor neutral averages agree within 0.2 µV
at 12.000059 V. For 07.01, the Zeta output average moved from 9.853344 V
to 9.853346 V and accepted intervals fell from 450,921 to 33,940.

## Smooth floating PWM with gate capacitance

A level-1 gate driver can prescribe a smooth voltage relative to the
moving source, including feedback through an RC compensator. Gate
overlap charge then draws a displacement current. On the four-cycle
buck in `check.py`, SDIRK2 at `e0ede08` collapsed its step trying to
interpolate the driver current after 0.65 ns. For a driver connected
only to insulated gates, SDIRK2 now checks an unsampled, unsensed
current using the gate charge and a separate conduction test. It keeps
the voltage tests and physical KCL at both stages. Auto can select projected BDF when
every driver reads a grounded pulse, the voltage laws are smooth and
stateless, each body is tied to its source and the circuit includes
a winding, positive load, capacitor and contacted junction storage.
Use a DC start and `rtol <= 1e-4`.

The measured voltage integral across 10 kΩ divided by 50 µs predicts
the change across 5 nF to within 10 µV. On consolidated 01.04 the
500–600 µs output average was 4.695984 V, moving 1.3 µV with tenfold
tighter tolerances. This startup average provides no evidence of a
stable periodic solution.

The continuous-knot BDF controller also accepts unloaded bridges
whose gate commands follow an acyclic chain of static laws from
DC, PWL and PULSE sources. The bridge test clips a rising reference
at 0.7 V after 4/7 of its ramp. The resulting area must be 5.857143 µV·s.
A capacitor across the high-side gate invalidates this selection.

In consolidated 01.11, nominal BDF gave 5.383856 and 7.957197 V
in the two output windows. Both moved less than 0.02 µV when
tightening both tolerances tenfold. SDIRK2 at `e0ede08` agreed within
9 µV and took 344,986 steps versus 187,788 now. The clock-driven LCL
bridge of 01.10 stays on SDIRK2. Attempting the same stencil on that
circuit with sine projection suppressed stalled Newton after 4.21 ns.

### Winding resistance in a floating secondary

A centre-tapped rectifier can have one resistor in series with each
secondary and still be connected to the rest of the network only by
inductors. The group obeys a homogeneous linear KCL on voltage and
current increments. Form those equations directly on tiny steps.
A rounded absolute current balance otherwise drives a fictitious
`L Δi/h` voltage. All terminal residuals still have to pass. A load,
source or MOS connection to the group rules out this substitution.

Run `python3 tests/bdf_quality/check.py out/mirch`. With 0.2 Ω per
secondary, `9b484b9` exhausted BDF time resolution at 115.001 ns and
trap at 59.25 ns. Both now reach 200 ns. Opposing secondary currents
give `io = i2 - i1`. Subtracting the coupled flux equations cancels
the primary contribution and predicts `v1 + v2 = -0.025 v(Lo)` on
the winding side of the contacts. The check enforces 10 fA and 1 nV
respectively. This does not test phase error on long ringing tails.

### Reverse saturation within a time tick

With zero junction storage, a diode approaching reverse saturation
has `Vj = n Vt log(1 + I/Is)`. Two secondary currents can exchange
conduction within a single representable time interval. Endpoints
from uniform backward Euler grids can disagree by volts while the
output capacitor hardly moves.

On a winding network with algebraic junction voltages, no MOS channel
and affine source segments, bisect locally when a trial junction moves
more than `4 mV / sqrt(n)` on an n-cell base grid, up to 16 bisections
per cell. Bound trial moves into forward bias and check the undamped
correction. Retry failed grids from the initial state. Compare complete
endpoints on refinement and keep the existing test for interior
excursions. Measurements requiring a missing interior sample can
still report `unresolved_jump`. The largest base grid has 131,072
cells. The work appears in the Newton and solve counts, outside the
accepted outer step count.

Run `python3 tests/bdf/check.py out/mirch`. At `9b484b9` BDF failed
at 2.96 µs and SDIRK2 at 7.11 µs. The centre-tapped check now reaches
8 µs with 2.62591 V on the load. The reverse winding current is −1 pA
and the two integrated winding currents account for the load resistor
and capacitor charge within 2 nC. Extending the 100 kHz drive to 200 µs
gave 43.100048 V on BDF and 43.100106 V on SDIRK2. Both reported
subnormal rows (`worst_backward_error = 1`) and millions of solves.
The short check does not validate individual commutations over the
full run. Adding 50 pF of depletion capacitance restores a fast
electrical mode and disables this local integration. The 200 µs
charged case still exceeds the default step limit.

### Ideal gate on an unshunted primary

Run `python3 tests/bdf/check.py out/mirch`. The Yocto V8-04 bridge
at `9cc8025` stopped with `E_STEP` at 0.5 ns. The floating driver
prescribes the gate overdrive exactly. In saturation the MOS1 square
law fixes primary current, so even tiny current errors produce large
voltage errors through L/h. BDF now starts a fresh history at cutoff
for these windings with junction charge. It keeps both words of the
prescribed current and removes the prescribed gate drop from the
Newton correction. When the transition falls inside one clock tick,
the local Euler solves include diode charge. Consecutive refinements
still have to agree on the entire endpoint and pass the excursion test.

In `charged_bridge` at 509 ns the overdrive is 1 V and falls at
2 V/ns. With no shunt and k = 0.99 the saturation law gives 5 A and
−20 GA/s. The two winding equations predict
Vp − k Vs = L(1 − k²) dIp/dt = −3980 V. The computed primary voltage
is −3976.788 V with 3.244 V on the secondary. This kilovolt transient
belongs to the idealized model. The shunt control changes primary
current, while k = 0.9 leaves the channel in triode at the same time.

The unchanged report reaches 0.54754133 V at 1 µs and 1.5524807 V
at 3 µs with auto and explicit BDF. Trap differs by 21.4 µV at 3 µs.
Only the winding check has an independent physical prediction.
Explicit SDIRK2 still stops at turn-on. Setting CJO to zero leaves
this new charged-junction path and can fail there too.

On the third turn-on, rounding from successive gate ramps can exceed
the error of one terminal subtraction. Switching back to the rounded
gate drop then produced a false winding spike on Linux ARM64 at
k = 0.9 and on trap at k = 0.99. Both the iterate and the prescribed
bias must lie in the well-conditioned region (0 < overdrive ≤ 2 Vds)
to keep using the ideal drive beyond that rounding bound. KVL is still
checked separately. The regression also tightens only atol to 1e−10,
which exposed the same failure on x86-64.

At k = 0.9 and 0.95, trap could still alternate between the two sides
of the winding voltage until the timestep reached a single clock tick.
For a prescribed quadratic current, the trapezoidal voltage recurrence
retains the previous voltage error with its sign flipped. When a short
step fails the projected defect test and three history points are
available, retry with BDF2. Its derivative is exact on quadratics. The
retry keeps the full predictor and must pass the same balance and error
tests. Accepted recoveries increment `stats.trap_restarts` and identify
BDF2 in `stats.dispatch`. Both weaker couplings reach 3 µs within 4 µV
of BDF and pass the 509 ns channel and winding checks above.

### Channel-length modulation on a bare primary

At `d643c49` the Zepto Z1-02 bridge (k = 0.95) failed at 500 ps
for λ = 0.001 V⁻¹. The output conductance λβu²/2 vanishes at cutoff
even with finite modulation. Use the same accurate gate drive when a
winding connects directly to an unshunted drain, or to the source with
only an unloaded gate driver across Vgs. Retain the (1 + λ |Vds|)
factor and the voltage derivative in the solve. A shunted modulated
bridge retains the old controller. Applying the restart indiscriminately
caused a time-resolution failure at 4.837 µs in the
[three-winding LLC](../consolidated/cases/llc_winding.cir).
Check both tolerances with
`python3 tests/consolidated/replay.py out/mirch --case 5`.

Run `python3 tests/bdf/check.py out/mirch`. At 509 ns the saturation
prediction becomes 5 A × (1 + λ (2.4 V − Vp)). BDF gives Vp = −17.7412 V
and 5.100706 A at λ = 0.001 V⁻¹. A PMOS with its source at the rail
and a negative gate pulse has the same channel law. The two output
voltages agree within 1 µV after 3 µs for λ = 0, 10⁻⁶ and 0.001 V⁻¹.
This tests the model symmetry, not the physical validity of such
large reverse excursions.

### Consecutive local steps on a driven primary

At `d643c49` the Zepto Z1-04 bridge with k = 0.70 could reject every
two-tick trial at the second turn-on. Restarting after each successful
one-tick refinement left only an Euler estimate of winding voltage.
Even after 20,000 accepted steps the last 64 were all 2.12 × 10⁻²² s.
Keep up to two preceding, consecutively refined endpoints **after**
the first commutation. This lets the next trial differentiate the
quadratic current with BDF2. The local refinement, unresolved event,
Newton and projected defect checks still apply. A rounded overdrive
just below zero can also correspond to a conducting gate on this tick.
A positive rounded overdrive on the preceding off tick is just as
dangerous. The exact driver determines both signs.

Run `python3 tests/bdf/check.py out/mirch`. Reversing the secondary
swaps the two bridge legs and must preserve the output voltage. BDF
gave 57.38321 mV at 3 µs with either orientation. Trap agreed within
0.22 µV and tightening BDF rtol to 10⁻⁶ moved the result by 26 nV.

A fresh trial below one tenth of its allowance can now propose up
to a doubling of h on unshunted pulse-driven converters. It must
still pass every check. At k = 0.70, `75d7b5a` needed 2,763 steps
with 277 rejections. The new controller took 1,932 with 345 rejections,
within the original 2,000-step limit. The k = 0.705 control took 1,941.
The regression allows some platform variation. A trial allowing
sixfold growth on shunted circuits too moved the isolated secondary
probe comparison by 3.6 µV, exceeding the existing 3 µV limit.
