# Switching with feedback

Run `python3 tools/test.py cli/switch` or
`out/mirch run tests/switch/oscillator.cir --explain`.

The [oscillator](oscillator.cir) starts discharged. Its 1 V source and
1 kΩ resistor charge 10 nF while a 1 MΩ leak remains. Above 0.7 V the
switch shunts the capacitor through 500 Ω. Below 0.5 V it releases.
Each mode has an exact solution. For shunt resistance R the equilibrium
voltage is A = R/(R + 1000) volts, with time constant τ = A × 10 µs
using the numeric value of A. Traversing u to v takes
τ log((u − A)/(v − A)). No external waveform supplies a timing hint.

On the implementation based on `e989348`, the first close, first release
and fifth close measured 12.051018, 14.679199 and 43.029674 µs. The
calculation predicts 12.051038, 14.679229 and 43.029784 µs. The test
also compares the integrated switch and source currents with the change
in stored charge. Removing the initial state and asking for DC yields
`E_SWITCH`. Each resistance would demand the opposite state.

The ramp test deliberately allows a first step beyond two independent
deadbands. The earlier crossing forces a retry while the later gate must
remain off. The W slope case instead uses an imposed capacitor voltage.
Its sensor current jumps even though the capacitor voltage is continuous.

The locator sees the inner SDIRK stage and endpoint. A narrow excursion
between both samples can escape detection. Tighten the step limit and
repeat when a decision depends on a short pulse. No derivatives of
discrete event times are computed.

## Ringing after the inductor current reaches zero

The 12 V buck in `check.py` starts with its switch closed. The catch
diode has 1 pF of depletion capacitance at zero bias and 2 ns of transit
time. Turn-off at 261 ns preserves the current in the 50 µH winding.
When it runs out, the winding and diode ring fast enough to make
linear interpolation of the switch voltage expensive. A refined run
that measures both the winding current and switch voltage finds a
33.22 V peak. Integrating the load and winding currents gives a second
estimate for the 22 µF capacitor voltage, 11.246022 V after 6 µs.

Run `python3 tests/switch/check.py out/mirch`. The output-only test
requires agreement to 1 µV within 40,000 accepted steps. On `7e7b02a`
it needed 64,449 steps. The SDIRK2 endpoint estimate uses changes in
stage curvature to measure the leading cubic error on a locally linear
trajectory. A separate bound on curvature guards against cancellation.
Each source corner or switch transition discards that history. Measured
states, gate controls and behavioral voltage sources keep the linear
interpolation test. Derived device measurements disable the estimate.

This is a local estimate. Long-lived ringing can accumulate phase error
and shift a later commutation. If a decision depends on the ringing,
measure the affected node and repeat at tighter tolerances.

## A gate that follows a moving source

The high-side gate in [prescribed.cir](prescribed.cir) moves with the
switch node. Its gate-to-source voltage depends only on time and an
independent triangular carrier. With no body effect or gate capacitance,
the level-1 channel at fixed Vgs has nonnegative differential conductance
in either direction. The solver checks this structure before treating
the driver as independent. It follows the inputs of every behavioral
voltage source to rule out feedback. Adding even a tiny voltage tap
from the bridge restores the feedback test.

Run `python3 tools/test.py cli/switch`. At 1 µs the gate is still at
12 V relative to the source. With x the high-side drop in volts, the
triode law and the 0.2 Ω path require
`5000 (10 x − x²/2) = (24 − x)/0.2`. The small root predicts
119.98799976 A. After commutation, summing KCL over the filter gives
`I(L1) − I(L2) = V(n) / 100000`. The test checks this approximately
−80 µA difference between two currents near 120 A.

On base `afbe1b5` the 5 µs run used 10,721 accepted steps. With the
prescribed gate drive, it uses 2,848 and gives 119.98799976 A before
and 119.94521380 A after commutation. SDIRK2 estimates endpoint error
on unmeasured states and on the conduction part of internal source
currents. At a zero crossing the high conductance of a switch can
amplify terminal voltage roundoff. For an unmeasured supply the local
current Jacobian sets the roundoff term in the conduction check.
Measured quantities retain interpolation checks. The feedback
and endpoint changes leave the nonlinear current chord test in place.

For a filter connected to the rest of the bridge only by windings and
resistive returns, Newton also balances the change in current across
that boundary. It retains low bits of the accepted winding currents and
shunt voltages. This avoids multiplying the rounding of a large current
by a weak return resistance. The original KCL checks still apply to
every node. This is a numerical test of an ideal model. A 24 V source
driving a 0.2 Ω DC path can start with an unusually large current.

## Small-signal sign

The [reference circuit](vswitch.cir) holds 1 V across a smooth VSWITCH.
Raising its control voltage lowers the resistance, so the signed current
into the positive pin of Vd must decrease. The midpoint conductance is
100 µS. Differentiating the cubic interpolation in log resistance gives
a source current slope of −1.5 log(10⁸) × 100 µS = −2.763102 mA/V.

Run `ngspice -b tests/switch/vswitch.ng` from the checkout. With ngspice
47 in `ltpsa` mode the nine DC points followed the cubic. The DC currents
at 0.499999 V and 0.500001 V imply −2.763102 mA/V, but that build
reported **+2.763102 mA** for a 1 V AC control. The local test checks
the derivative against a DC finite difference, reverses the control
span and drives the channel and control simultaneously. Mirch agreed
with the negative DC slope for the original orientation. This comparison
only concerns the compatibility-mode VSWITCH card in this circuit.

## A pulse shorter than an accepted step

The first locator in `955c903` checked for a sign change at the inner
stage and endpoint. A 1 MHz, 1 V sine driving a 0.999999 V threshold
at `rtol=1e-4 atol=1e-6` produced no event. In fact the positive lobe
lasts acos(0.999999)/(π × 10⁶) s, about **450 ps**. The test also
subtracts a 2 MHz sine so neither source peak is the control peak.

Mirch now fits a quadratic through the start and the two stage values.
A suspected maximum within one stage defect of the threshold requests
a shorter solve. The fitted waveform never sets the latch. The 1 MHz
case closes at 249.774921 ns and opens at 250.225079 ns. Moving the
threshold to exactly 1 V gives no closure. This remains a sampling test.
An excursion invisible in the stage data, or an overdrive comparable
to rounding of the control difference, can still change the result.

## Charge through an instantaneous event

`python3 tests/switch/check.py out/mirch` checks IF and SW edges, clamp
release, zero and finite RS, a redundant parallel capacitor, transit
recovery and multivariate BJT and JFET charge. A diode with TT alone
obeys TT dJ/dt + J = I(t). Its junction current J remains positive
after the terminal current reverses. Both the current sign and the
analytic voltage enter the check.

For each dynamic row of each arriving device, keep the controlling
voltage differences fixed, contract the ideal source trees and solve
KCL for their relative rates. Stamp every signed dQ/dV coefficient,
including nonreciprocal terms, on its original equation. Compare the
departing terminal charges against the entering ones individually, with
a rounding bound based on Q and the local derivatives. A private diode
voltage at RS=0 shares the external slope coordinates. At finite RS
the internal voltage has its own coordinate and the pad is free.
A locally rank-deficient charge law can require fewer constraints than
this construction and still produce a singular solve. No artificial
capacitance or leakage is added to resolve that case.

## Feedback buck with a charged catch diode

`python3 tests/diode/check.py out/mirch --buck` runs three periods of the
repository converter with an ideal comparator. On `32e3ff7e` the event
reported missing initial data. Preserving Q exposed a second error.
The accepted SDIRK stage current through an ideal junction in a
capacitive loop differs from the instantaneous current. At 43.02 ns
the next trial saw a persistent 6.3 µA correction even when the time
step approached zero. Reconstructing slopes resolves the discrepancy.
A dependent voltage connecting two otherwise separate C,V components
sets their relative common-mode slope. Its derivative is unnecessary
for the loop currents. This simplification is disallowed on a cycle.

| 40 pF catch diode | Output at 6 µs | Refined | Minimum diode current | Refined |
|---|---:|---:|---:|---:|
| Zero RS | 0.67560625 V | 0.67560577 V | −0.522410 A | −0.522424 A |
| 30 mΩ, TT 1 ns and breakdown | 0.66915884 V | 0.66915828 V | −2.625527 A | −2.625568 A |

Refinement halves rtol and reduces maxstep from 100 ns to 25 ns.
The two cards represent different diode physics. This is a numerical
convergence check, independent of the analytic charge tests above.

## Floating plates and junction contacts

The [doubler](doubler.cir) isolates both plates of 100 nF between
phases. At the last step to 10 µs the gate breakpoint and stop differ
by about 1.7 × 10⁻²¹ s. Adding the capacitor stamp can erase both 1 nS
switch returns. The wrong common voltage can even satisfy a conventional
backward error check. For linear RLC networks SDIRK2 groups the floating
C and V components and uses voltage differences when the companion
conductance threatens half the significand. The summed KCL for each
group excludes internal displacement currents. Both solves still get
an independent check against the original rows.

The same cancellation can occur in a resonant tank even when other
parts of the circuit contain diodes or Level 1 MOS devices. On a
resistively returned capacitor group away from those terminals, BDF,
trap and iterative SDIRK2 can now use the same coordinates. Each Newton
correction and each projected error test sums its own right hand side.
Only the linear SDIRK2 shortcut reuses the known endpoint drive.

In trapezoid history, set the group's total static current to zero
before adding charge. A previous KCL remainder otherwise alternates
sign at each step. In [Yotta 16](../yotta/README.md) this produced a
12 nV oscillation through the weak switch return at 17.33 µs, even a
single clock tick apart. Use the strongest resistive return as the
common coordinate so reversing a capacitor preserves the weak rows.
If restoring terminal voltages loses a nearly zero winding voltage,
solve once more for the unresolved rows and add the correction in
terminal coordinates. Check every original row again at the same limit.

The tank test in [check.py](check.py) reduces the Yotta CLLC and LLC
failures at `7e7b02a` to a single opening switch. Before opening,
the 10 µF capacitor holds 1 MΩ / (1 MΩ + 1 Ω) times 1 V. Afterwards
the winding sees the 0.5 V divider minus that voltage, with a 500 kΩ
series resistance. After 20 ps, one L/R time constant, predict
−0.18393935 V across the 10 µH winding. Capacitor motion contributes
less than 2 pV. The original BDF and trap runs failed Newton and SDIRK2
reported a nonfinite solution. The corrected values were −0.18393942 V,
−0.18393331 V and −0.18393917 V respectively. Reverse C and check
both plates and winding current with `python3 tools/test.py cli/switch`.
This test leaves nonlinear junctions on the gate. A junction on a plate
can carry its own displacement current and is excluded from the new basis.

A separate current drive puts 99.9 nC on 100 nF. With a 1 GΩ return on
one plate and 1 TΩ on the other, 0.999 V across the capacitor implies
about +0.998 mV and −0.998 V to ground. The test checks **both** plate
voltages with either orientation of C.

A behavioral switch can leave the same weak return without a winding.
In Yocto 45 at `9b484b9` all three integrators reported a singular
matrix just before the 10.2 ns clock edge. The 1 GΩ shunts were
present. Switching to plate differences fixed BDF and trap. In SDIRK2
the separate products of C/h with each plate motion still buried the
net static current, leaving a spurious 12 nV feedback defect as the
step shrank. For these networks, form the stored charge from the
difference of the compensated increments first. Check the same Newton
and endpoint balances. The original switched-capacitor MDAC now gives
0.19995929 V at 28 ns with all three integrators.

The two-switch reduction in [check.py](check.py) starts with a 1 pF
capacitor sampled from 0.6 V via two 100 Ω switches, with 1 GΩ from
each plate to ground. Both conductances ramp down linearly in 200 ps.
Summing KCL at release gives Va + Vb = 0. The difference equation gives
Va = 0.299999956135 V at release and 0.299999836135 V after 800 ps
of decay through 2 GΩ. Reverse the capacitor and check each plate to
1 nV with `python3 tests/switch/check.py out/mirch`. A purely behavioral
off conductance without a passive return is outside this screen.

The [synchronous buck](synchronous.cir) exercises a second precision
limit. At switch closure the correction to a 10 mΩ contact drop
can be smaller than one ulp of the 12 V rail. The local junction equation consumes the refined terminal
drop. Its internal junction voltage is already a difference.

With finite series resistance and junction storage, an internal branch
current can have a much larger SDIRK stage defect than the current seen
by the load. For an unsensed, unmeasured branch use the junction KCL
to separate conduction from displacement. Check the series drop,
[stored charge and conduction quadrature](../diode/README.md#internal-contact-current).
A single grounded supply can use the signed KCL sum. Explicit current
queries, sensor currents and ideal contacts keep their regular tests.
The test reverses the supply and both diodes and compares against a run
that explicitly samples both terminal currents during commutation.
Adding those probes can still cost many more steps. Request them when
the instantaneous current matters.

At a switch event, a network connected only through linear windings
can lose its common voltage when currents are held fixed. Internal
resistors, independent voltage sources, capacitors and junctions all
preserve their drops under a common shift. The private junction voltage
is itself a difference. It must stay fixed.
The event solve temporarily fixes one reference per island and checks
that no extra current is required. Differentiated island KCL and the
full coupled winding matrix recover the physical voltage. In the
series divider test the unloaded secondary initially has zero voltage,
so the primary contributes 1.5 mH and the 1 mH leakage coil gets 40%
of the applied voltage. Reversing the primary keeps this division.

For a level 1 MOS bridge with no channel storage, the current through
a reverse channel can fall to zero inside one representable time tick.
The switch node then becomes floating except for the inductor. Both BDF and
trapezoidal integration tighten the static KCL check on the shared
channel and winding node and try backward Euler substeps inside the tick. The same endpoint
agreement and interior excursion checks used for diode commutation
apply. The reduced bridge checks both zero residual current and zero
voltage across the coil after turn-off.

## Floating buses

A closed switch can feed another open switch. A short step can then
bury the common return of a flying capacitor in its companion conductance.
Screen the whole switch range when deciding whether to solve for plate
differences. Keep the actual resistances and check the original rows.

When windings are the only storage, the nodal balances hold at each
instant. At a switch, hold the winding currents and accumulate the net
current crossing a weakly returned bus before rounding its internal
flows together. During stepping solve in bus and difference coordinates.
Reapply absolute voltage constraints after a large excursion so the
rounded difference at the old common voltage does not survive the step.

The [independent calculation](../quetta/switched.py) gives 0.647235770 V
for the flying capacitor buck, and 0.209421336 A RMS for the series
inverter. Both ideal circuits place over 500 kV across off-state paths.
The shorter inverter test changes the resistances and checks cancellation
between the two reference currents after commutation.

### Adjacent pulse knots on a dual active bridge

Run `python3 tools/test.py cli/switch`. On `9b484b9` the reduced
Yocto 50 bridge exhausted 30,000 trapezoidal steps at 9.99186 µs
and SDIRK2 failed the state test between adjacent timestamps near
30 µs. The switch controls have 20 ns between threshold crossings
even where the pulse *corners* coincide. Both corners remain scheduled.

The two 100 V bridges oppose each other for 2.5 µs. Ignoring losses,
magnetizing current and dead time, the 25 µH coil current then swings
by 20 A. A 10 A plateau over 75% of each half cycle predicts 750 W.
The fourth period still contains a decaying current offset. All three
integrators deliver about 743.52 W, with a 10 mW agreement check.
This checks switched power, without establishing steady state.

The SDIRK2 stage enforces the series current constraint on increments
during short steps even with linear storage. Trapezoidal integration
keeps the previous current out of static diode contact and junction
equations. A junction with stored charge retains its displacement term.

## Switched windings with a weak neutral return

In the two-winding check at the end of `check.py`, a 1 GΩ neutral
return carries about −102 nA. Rounding either 20 A current by one ulp
can move the inferred neutral voltage by 3.55 µV. This error survives
a shorter step. For an isolated neutral with a fixed resistive return,
SDIRK2 now balances the changes in winding and return currents. It
retains the usual absolute residual and interpolation tests. This works
on both linear segments and those with a conducting device elsewhere.

The reference falls through the switch threshold at 12.803607 µs.
Ignoring the leak gives a series RL circuit with 3.2 mH, stepping from
1.1 Ω to 12 Ω. Its predicted current at 20 µs is 20.403406 A. The test
checks this separately from KCL including the leak. Run
`python3 tests/switch/check.py out/mirch`.

On `9b484b9`, Yocto 53 stalled at 19.966572 µs on the neutral-voltage
test. The 4 ms three-phase run now gives 257.019087 V RMS line-to-line
on AB and 7.526222 A RMS in phase A. Tightening both tolerances fivefold
moved these by less than 1 µV and 1 µA. The 325.85 V six-step control
uses a different drive pattern and cannot predict the PWM result.

### High-side MOS1 turn-on without switching capacitance

The Yocto 17 reduction in `python3 tools/test.py cli/switch` drives
a floating gate at 1 V/ns through a 1 V threshold, with 12 V on
the drain and 10 µH on the source. On `9b484b9` a synchronous buck
using that stage exhausted the time grid at 1 ns. Test a pulse and
a reversed PWL voltage source on the reduced circuit. A mirrored
PMOS stage checks the opposite polarity.

For time τ above threshold, overdrive is rτ and saturation current
is β(rτ)²(1 + λ(12 − Vx))/2. Initially the load is at zero and
Vx = L dI/dt. Write A = Lβr² and B = 1 + 12λ. The first two terms
give Vx = ABτ − 1.5λA²Bτ². At 1 as this predicts **5.59958 mV**,
within 10 nV of both BDF and trapezoidal results. With a 50 pF
capacitor on the same node the initial voltage instead grows as τ³.
These tiny times test the ideal equations. A real MOSFET stores charge.

When the winding terminal has no explicit capacitor and a PULSE or
PWL source imposes Vgs, evaluate the small difference from Vto before
rounding the terminal voltages. Use this only for forward operation
near threshold on Level 1 channels without body effect or overlap
storage, and require agreement with the solved Vgs to rounding error.
Check the latest Newton correction even at tiny channel currents.
Trap also splits its history at cutoff so a crossing step cannot
carry a stale winding voltage into the next interval.

Replaying the full buck to 200 µs gives 5.434882 V with BDF and
5.434879 V with trap. Shooting after a 120 µs BDF warmup closes
in two iterations, with a mean of 5.999775 V over 2 µs. Explicit
SDIRK2 startup still fails its state test at 1 ns. Setting λ to
zero removes the channel output conductance in saturation. On this
variant of the reduced circuit, BDF still exhausts the grid near
threshold and trap fails Newton at the transition to triode.

### Directly shunted switches

For scheduled switches in a passive winding network with a contacted
diode and a positive capacitor across every switch, auto can use BDF
even with explicit initial energy. The capacitor preserves the switch
voltage at each event. The subsequent on-resistance discharge can be
much faster than the drive. The check compares the initial 100 ps decay
and the released winding current against a parallel RLC calculation.

Yocto 52 adds 1 nF across a 50 mΩ switch in a photovoltaic converter.
SDIRK2 needed 1,169,156 steps for 4 ms with an increased budget. Its
last 2 ms averaged 29.49819601 V. Auto took 96,337 BDF steps and gave
29.49819667 V. Trap gave 29.49823700 V. The unshunted circuit retains
its original selection.

### Active-clamp event projection

On `9cc8025`, Yocto V8-09 reached 205 µs before a BDF switch
projection failed its initialization checks. The DC bias succeeded.
The event solve holds capacitor voltages and winding currents. A
0.1 fA rounding error while adding a capacitor slope current to the
other flows can move a 1 MΩ return by 100 pV. Include those currents
in the compensated KCL sum and keep the residual and update tests.

Run `python3 tests/switch/check.py out/mirch`. The reduced check
moves the sole return from 0 V to 1 mV with a 1 nA injection and
checks the first nanosecond of capacitor charging. The original BDF
run reaches 300 µs in 953,458 steps and averages 8.13736 V over
200–300 µs. In a replay with energy probes, capacitors and windings
lost 694.064 µJ, accounting for the load and losses exceeding the
input in that window. This is a startup transient. Trap still fails
its defect test and SDIRK2 exceeds a million steps.

### Winding currents through a moving resistive link

In Yocto V8-11, the two ends of a series resistor between windings
slew through zero. Enforcing every KCL row on increments preserved
an old 218 fA imbalance as the voltage roundoff budget shrank.
On short steps, enforce only the sum over each group of resistors on
increments. Internal flows cancel in this sum. Correct local resistor
drops with the absolute residuals, keeping the ordinary acceptance
checks on every node.

On `9cc8025`, the reduced 4 mΩ link in `python3 tests/switch/check.py
out/mirch` stalled SDIRK2 at 1.09584 ns. A common-mode shift cannot
change the 150 mV / 54 mΩ series current. Adding a 150 mV differential
ramp over 100 ps increases it by 3.71 nA. The check covers both cases
across three methods. The original SDIRK2 run took 691,637 steps,
averaging 450.44010 W delivered over 30–50 µs. BDF and trap agreed
within 30 µW. The 454.10 W control uses a later window, 150–200 µs.

### Opening the neutral during a winding transient

Run `python3 tests/switch/check.py out/mirch`. In the Yocto V8-03
reduction both 10 µH coils have 10 mΩ terminations. Mutual inductance is
9.9 µH. The mean current starts at 0.6 A and sees 19.9 µH regardless of
the switch position. The half-difference starts at 0.4 A and sees
0.1 µH in series with 10 mΩ plus twice the neutral resistance. Opening
the switch at 4 µs changes that resistance from about 1 mΩ to 500 GΩ.
The resulting 0.1 as decay predicts a 247.51336 GV peak and 24.75134 nV s
of area. Mirch gives 247.51333 GV and 24.75133 nV s. These are ideal
circuit values. Real switch capacitance and breakdown would dominate.

At `9cc8025` the original relay failed the backward check. Grouping
voltages across a coil couples the tiny load update to the full neutral
excursion. Keep separate buses on opposite sides of a winding, recover
the neutral voltage from the held currents at the relay edge, and balance
the changes in winding and shunt currents between events.

For prescribed relays in a winding-only network, SDIRK2 can subdivide
one clock tick inside an affine drive segment. Each substep retains
the stage and endpoint checks. A resolved interior excursion outside
the endpoint range blocks this recovery. A threshold arrival inside
one tick remains uncertain. The test checks the integrated voltage,
the first decay constant, both winding currents and this crossing limit.

The original 10 µs run now measures 5.84015181 V, 3.11170473 mV
and 3.84052650 V on auto. With 1 GΩ leakage the first sample moves by
13 nV. Tightening both tolerances fivefold on the 1 TΩ case moves
the last sample by 2.35 µV. Near a winding-current zero the absolute
tolerance can demand more than 4,096 subdivisions of a single tick.
Allow up to 65,536, keeping the original error tests. Explicit BDF and
trap still stall on the 1 TΩ case.

Zepto Z1-03 adds 1 mΩ in the relay return on `d643c49`. This nearly
doubles the closed shunt resistance and lowers the predicted peak to
228.48363 GV. The SDIRK2 run stalled one tick after opening. Sum KCL
over the resistive return and replace the row at the shared winding
terminal. Replacing the first row in netlist order fails if the return
node comes first. The test checks both orders, the divider voltage on
the return and the two decay modes. The 1 TΩ run gives 228.48359 GV
and 22.84836 nV s. Explicit BDF and trap still fail the first step at
this edge on both the grounded and series-return circuits.

Increasing the return to 250 mΩ leaves only 1.02 nA difference between
two 0.6 A windings at the edge. On `10b1f5d` this produced 392.73 V
against the predicted 510.16 V. The 1 nV floor at the closed shunt
can hide the entire difference. Check the net winding current as well
and refresh summed KCL for every correction. This gives 509.91 V and
also resolves a step storm with 200 mΩ. With 500 GΩ after opening,
1 pA of error still corresponds to 0.5 V. Tighten both tolerances
before relying on small peaks.

### Reverse-biased junction at a switch edge

Zepto Z1-09 on `d643c49` stalled a totem-pole rectifier at 410.0108 µs.
At 200 V, rounding the diode terminal voltage before subtracting the
held junction drop makes the inferred current through 50 mΩ change
in steps of 0.57 pA. This exceeds the Newton update floor of 0.1 pA.
Keep the subtraction error until the series drop is known.

The `blocked` case in `python3 tests/switch/check.py out/mirch` switches a
100 µA return from 50 mΩ to 18.75 mΩ. The held junction voltage drives
the 3.125 µV return change through a total of 68.75 mΩ. Including reverse
leakage predicts −45.4560 µA at the edge, then −16.7204 µA after 194 fs
using the depletion capacitance at −200 V. SDIRK2 gives −45.4560 and
−16.7204 µA. The original 2 ms transient reaches 259.95376 V peak on
SDIRK2 and 259.95384 V on automatic BDF. Method agreement on that deck
does not validate the diode model at this reverse voltage.
