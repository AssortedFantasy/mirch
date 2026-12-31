# Magnetic windings

```sh
python3 tools/test.py -j3 magnetics
out/mirch inspect tests/magnetics/three.cir K13
out/mirch run tests/magnetics/three.cir
```

## A clocked source and fixed windings

The six-winding check compares `V=1e5*time` to an equivalent linear
ramp. Coupling reaches 0.99999 and the largest turns ratio is 500.
After the relay closed at 55 ns, subtraction of absolute flux linkages
could leave Newton unable to resolve a winding voltage. SDIRK2 now
applies the fixed inductance matrix to current increments even when
a behavioral source requires a fresh stamp at each stage. Both SDIRK2
and BDF reproduce 31.112 nWb of primary flux linkage at 75 ns from
the integrated voltage and independently from all six currents.

## Near zero current

Even when the AC inductance rounds to L0, its derivative with respect
to Lsat is `tanh²(i/Isat)`. A 1 nA bias at Isat = 1 A gives 10⁻¹⁸.
For small currents evaluate `z − tanh(z)` starting at the cubic term,
then difference the powers before weighting the transient adjoint.
A 2 nV step through 1 Ω into a 1 H winding with Lsat = 0.2 H takes
about 0.693 s to reach 1 nA. Integrating the leading quadratic correction
to the differential inductance predicts a time derivative of
4.36142 × 10⁻¹⁹ s/A with respect to Isat. The [check](check.py)
finds 4.36061 × 10⁻¹⁹ s/A. A direct subtraction gave a negative slope.

## Deep saturation

For a 1 H coil with Isat = 1 A driven through 1 Ω, a step from 20 to
20.1 V takes 11.145066 attoseconds to reach 20.05 A. Integrate
`dt/di = sech²(i)/(20.1 − i)` from 20 to 20.05 A. A 0.001 attosecond
linear ramp adds at most its duration. Both absolute fluxes round to
1 Wb-turn. Differencing them gave `E_STEP` with BDF at `23a2f1d`.
[The regression](check.py) checks both polarities and all three
integrators. Differencing the exponential tails using `expm1` gives
11.14556 attoseconds on the positive ramp. Differentiating the same
integral gives a crossing sensitivity of 11.1451 as/H with respect
to L0 and 446.415 as/A with respect to Isat. The SDIRK2 adjoint
gives 11.1408 as/H and 446.245 as/A. Use partials of the flux
increment in both stages. Multiplying each absolute flux partial
by the inverse step before subtraction can lose the full derivative.

A second pulse drives a 10 µH, 1 A coil through 1 Ω to 10 A. Check
the integrated voltage against 10 µWb-turn × tanh(10). Adding 100 mΩ
in the winding and a 5 pF junction across it gives a fast damped mode.
Subtract the resistive drop before [detecting ringing](../bdf/README.md).
BDF then reaches the expected 9.09091 A plateau.

### Why can the peak exceed 10 A?

The charged reverse junction can also drive the coil. Let y be the
magnitude of the reverse junction voltage and v the coil terminal voltage.
The junction has 100 mΩ series resistance. During the 10 V plateau, KCL
and the two storage laws give an independent two-state problem. In SI
units, using `ds = dt / Linc(i)`,

```text
v     = (10 − i + 10 y) / 11
di/ds = v − 0.1 i
dy/ds = Linc(i) [(v − y)/0.1 − Ireverse(y)] / C(y)
C(y)  = 5e−12 / sqrt(1 + y)
```

The initial 10 ns ramp supplies at most 0.1 µWb-turn, far below the
flux at 4.5 A. Before the current reaches 4.5 A the junction stays
between the rails. At either rail the junction current drives y inward.
On the plateau `di/ds` stays positive up to 4.5 A. Start at that current
and try both limiting y values. Until the first peak the trajectories
cannot cross in the (i,y) plane. A fourth-order Runge–Kutta calculation
gives **14.401787 A** from either limit, with under 0.1 µA spread after
step refinement. The three DAE methods agree within 1 mA. This checks
the declared ideal equations. It gives no evidence that a real winding
or junction obeys them on such short time scales.

## Coupled linear windings

The [three-winding deck](three.cir) fixes the branch currents at 2, −1
and 0.5 A. Its inductance matrix in mH is

```text
 1       1     −0.75
 1       4      1.5
−0.75    1.5    9
```

The linkage vector is (0.625, −1.25, 1.5) mWb-turn. The stored
magnetic energy is ½ iᵀLi = **1.625 mJ**. The [stamp test](check.cpp)
checks each entry of the negative flux Jacobian, the linkage and the
energy for both signs of the current. It exercises ordinary assembly,
alternating output buffers, the compiled sparse matrix and the transpose
product. Declaration order cannot change whether a K term is applied.

## Why pairwise checks fail

Suppose three 1 H windings have k₁₂ = k₁₃ = 0.8, with k₂₃ omitted.
Currents (1, −0.8, −0.8) A would store −0.14 J. Each pair alone passes
the magnitude test. The [validator](../../src/magnetics.cpp) factors
the complete normalized matrix with missing pairs set to zero. It
eliminates the largest remaining diagonal and tests the entire remaining
block for zero at a null pivot. The working precision is long double.
It treats pivots up to half a binary64 epsilon as numerically zero,
allowing residual entries of one epsilon. This accepts 0.6 and 0.8 at
the semidefinite boundary. The calculation leaves the declared
coefficients intact.

At DC each ideal winding is a short. With prescribed currents, a singular
inductance matrix additionally requires the solved terminal voltages to be
in its range. For two equal, perfectly coupled windings with positive
polarity this requires equal voltage. Driving just one through a resistor
from a nonzero DC voltage with both currents prescribed zero fails that
test. A continuous ramp from zero can start consistently.

AC without DC bias can bypass the DC check for ideal loops. Place a 1 V
source across each winding of a perfectly coupled 1 mH and 2 mH pair at
100 Hz. The voltage ratio is impossible. Rounding √2 in the matrix once
produced a plausible solver status with **2.64 × 10¹⁵ A** in the primary.
The solver now propagates terminal incidences through the energy
factorization. Dependent null rows after contracting ideal voltage sources
mean a zero-flux current could circulate without changing KCL. The solver
returns `E_SINGULAR` even if the excitation satisfies the voltage ratio.
The check also finds loops shared by two separate transformers and
includes behavioral voltage sources. It leaves sensed branches uncontracted.
For equal 1 mH windings, driving one with 10 V and the other with
`10+10*i(V1)` V forces the first source current to zero. Starting at zero
current, the second winding then carries 50 mA at 5 µs.

## Why the corner solve needs both windings

In the [ramp test](check.py), a 1,000 A/s change of primary current slope
drives 1 mH and 4 mH windings with k = −0.5. The open secondary sees
a −1 V jump. With a resistive load its voltage must instead be continuous.
Its slope change cancels the mutual voltage. This leaves an instantaneous
primary inductance of 1 − 1²/4 = 0.75 mH. The [corner solver](../../src/corner.cpp)
keeps the coupled current slopes as unknowns, including the loaded winding
inside a resistive island. The same equations recover algebraic voltages
during projection.

A perfectly coupled group can still leave the circuit singular.
Native K assumes constant reciprocal linear inductances.
Saturation, remanence, frequency-dependent loss and insulation lie outside
this model.

## Isolated AC windings

The [isolated secondary](isolated.cir) has a 100 Ω load and no ground bond.
At 10 kHz the load sees **0.892107 V**. The second command keeps this value
and exits 1 because the absolute voltage has no shared reference.

```sh
out/mirch run tests/magnetics/isolated.cir
out/mirch run tests/magnetics/isolated.cir --ask 'absolute v(s) mag'
```

In an ordinary linear AC solve, connect each R, L, C and independent V
across its pins. A magnetic K transfers no net charge. Independent current
sources can span components if their binary64 AC amplitudes balance exactly
on each. The [solver](../../src/ac.cpp) checks this with the same exact sum
as [partition refinement](../../src/quotient_refine.hpp). Within each
floating component, adding a common voltage leaves every branch equation
unchanged and summing KCL gives zero. Replace one redundant complex row by
a local voltage origin, reported in `stats.ac_references`. The solver
[checks the omitted balances](../../src/ac_linear.cpp) against original
stamps and sources after combining all drives. Only probes spanning
different references get `undefined_reference`. Other singularities can
still fail. This reduction excludes controlled sources, transmission lines,
cascades and nonlinear devices. It leaves any required DC bias solve intact.

### What changes when the board adds capacitance?

At 1 MHz, [check.py](check.py) compares a 1 V source and 10 Ω series
resistance against two coupled 1 mH impedances with k = 0.99. The first
four rows follow by eliminating the secondary with its load impedance Z.
Writing s = jω, the primary sees sL − (sM)²/(Z + sL).

| Secondary wiring | Differential magnitude |
|---|---:|
| Isolated, or one deliberate reference at either lead | 0.594897 V |
| 1 nF from s to ground | 0.594897 V |
| 1 nF from s and 3 nF from r to ground | 0.710738 V |
| 1 nF from s to ground with r bonded to ground | 0.734016 V |
| 1 nF from s to primary p and 3 nF from r to ground | 0.301594 V |

A lone capacitor carries no net AC current. Two to ground add 0.75 nF
in series across the load. A bond would expose the full 1 nF. Moving the
first plate to p instead creates a path driven by the difference between
primary and secondary voltages. The last check solves that two-port
admittance directly. These values illustrate wiring choices only.

At revision `bd828ca` the isolated deck failed on a pivot. Adding 46 µF
from s to t, 53 pF from t to r and 89 pF from s to a dangling node instead
returned a spurious absolute **0 V** with backward error below 10⁻¹⁴ in
a development build. The regression checks both the valid differential
and the withheld absolute reading.

## Sampling a coupled link inside long steps

For the [4 Gb/s backplane](../../bench/line/backplane.md) the interesting
times are the receiver strobes and the worst overshoot. They can fall
inside a smooth step. The [six-stage Radau IIA solver](../../src/passive.cpp)
uses the collocation polynomial there. Force SDIRK2 with `--generic`.

Automatic `radau6` selection covers 24–2048 unknowns in DC-started
passive RLC networks with mutual inductance and grounded DC, PWL or PULSE
voltage sources, positive pin first. The sources must have no capacitors
directly attached. Ask for single-ended voltage samples or extrema on
nodes with capacitance to ground. Current, crossing and waveform trace
requests retain the general trajectory. The sparse factor is six times
the circuit dimension. Powers of two in seconds allow exact factor reuse.
A second factor handles shortened steps at source corners. A rejected
trial leaves state and measurements unchanged. If the block solve or its
endpoint checks cannot resolve the step, Mirch discards the trajectory
and tries the ordinary transient from the beginning.

### Why the block matrix stays sparse

Write the MNA equations as `Q dx/dt + G x = b`, with constant charge
and flux derivatives Q. On normalized step time u from zero to one,
expand `dx/du = Σ yₖ Pₖ(2u−1)` for k = 0…5. Its integral uses adjacent
Legendre polynomials only. For k > 0 the integral of the kth term is
`yₖ (Pₖ₊₁ − Pₖ₋₁)/(4k+2)`. For k = 0 it is `u y₀`. At the six right
Radau nodes, `P₆ = P₅`. Matching the resulting coefficients gives a
block tridiagonal system for all six vectors. The endpoint increment
is y₀ and the arriving physical slope is `Σ yₖ / h`. Restamp the
rounded endpoint and test KCL against absolute terminal flows. Also
check the branch voltage equations. For extrema, subdivide the derivative
in Bernstein form, rejecting monotone intervals and bounding the remaining
chord error by curvature before stopping.

### A local error check from stored energy

Between waveform breakpoints b is affine. In exact arithmetic the
collocation residual polynomial is exactly `G y₅ a(u)`, where
`a = (P₆ − P₅)/22`. Subtracting `a y₅` from the interpolant leaves a
residual `−Q y₅ a′ / h`. Reverse the sign of the inductor and algebraic
branch equations so Q is positive semidefinite and the symmetric part
of G is dissipative. Write `‖v‖² = vᵀ Q v` for twice the stored energy.
Multiplying the error equation by the error vector bounds the growth of
its energy norm by `‖y₅‖ |a′|` per unit u. Include the changes at the
initial and evaluation times. Since `|a| ≤ 2/22` and
`∫ |a′| ≤ √(∫ a′²) = 12/22`, the local energy error at any time is at
most `‖y₅‖`. A shunt capacitor C at the probe turns that into the voltage
bound `‖y₅‖/√C`. The implementation upper-bounds mutual energy with
`2 M i j ≤ |M| (i²+j²)`. It also tests the highest-order term against
each unknown and each R and C drop separately. This local truncation
check does not certify accumulated error or floating-point arithmetic.

The [ringing test](check.py) uses four equal-current winding pairs with
k from −0.98 to 0.6. Each pair reduces to a 1 Ω, (1+k) nH, 1 pF series
circuit. Integrate its analytical step response over the input ramp
and solve for extrema from the phase of the remaining sinusoid. The
500 ps step ceiling spans many cycles on the fastest pair. The test
requires retries and checks the samples and clipped extrema to 0.1 µV.

### Winding commutation below one time tick

A bare diode at the dotted secondary can lose its forward current faster
than the spacing of adjacent time stamps. With no parallel capacitance,
`Vd = n Vt log(1 + Id / Is)` changes abruptly near `Id = -Is`. In
`rectifier_commutation`, the reverse excursion passes −100 V inside one
tick. A crossing measurement reports `uncertain_crossing`. By 6 µs the
primary switch node should have settled to 18 V and the secondary should
carry the 10 nA reverse saturation current. Check the next 4 µs against
the analytic discharge of 47 µF through 3.3 Ω with that leakage.

BDF, trap and SDIRK2 can subdivide this tick in local time with backward
Euler. The dispatch note records its use. Each refinement solves for
increments including mutual flux. Accept only after the endpoint and
interior excursion checks pass, then restart the multistep history.
This recovery covers fixed RLC networks with piecewise affine drives,
continuous switches and storage-free diodes. It does not model the
winding's stray capacitance or a real diode's reverse recovery.

The tighter coupling cases check both flux integrals and the voltage
between the series windings during turn-off. Trapezoidal integration
carries the previous flow on storage rows. At a winding terminal with
no charge, KCL already specifies zero flow. Carrying even a few fA of
residual into the next step produced false voltage spikes proportional
to L/h. Reversing the primary and its coupling sign while reordering
the declarations must preserve the output and both flux balances.

### A resistor as the secondary reference

The `secondary_return` check in [check.py](check.py) starts with an
unreferenced secondary. Adding a single 1 MΩ resistor fixes the reference
at zero volts. Summing all terminal currents on the secondary cancels
internal flows and displacements. Mutual flux induces voltage without
transferring charge across this cut. Keep the resistor and its sensor
but use local ground on the other devices. A second return or an
external capacitor invalidates this argument.

With two 100 kΩ returns the reference must move by half the output
voltage with opposite sign. A floating capacitor can still swamp
the two returns in a short step. Solve for plate differences and
summed KCL, retaining the original balance check. A level 1 MOS with
no overlap capacitors contributes no storage. The junction model's
charge acts on a private voltage and its terminal currents cancel.

A 1 A/µs primary ramp induces 1 V through the 4 µH secondary into
47 µF and 10 Ω. The damped step response at 10 µs is 0.252597292 V
with one return and 0.252597203 V with two. At `afbe1b5` the single
return case failed with `E_SINGULAR`. Run `python3 tools/test.py magnetics`
to check both voltages within 4 µV across BDF, trap and SDIRK2, preserve
the resistor current and reject the floating case.

### Series resistance inside a floating secondary

A diode bridge sees the voltage across two series windings and their
contact. A small winding update can lose significant digits when
restoring terminal voltages from differences. At `d643c49`, Zepto Z1-05
failed the original row check even with a 100 Ω contact. Apply one
correction to the failing rows only, using the existing factors. Sum
KCL for the correction only if it was summed for the factorization.
Recheck every original row at the same 10⁻¹⁰ limit.

Run `python3 tools/test.py magnetics`. In `split_secondary` the series
currents at 1 µs were −0.840883 A for 2 mΩ and −0.0923304 A for 100 Ω.
Subtract the contact volt-seconds from the total and compare with
2 × 100 µH × (0.99 Ip + 1.9801 Is). Both discrepancies were below
1 pWb. This tests flux and the contact drop in the ideal winding model.

### Very different turns counts at switch opening

In Zepto Z1-17, a switch with a 100 Ω snubber opens at 40.155 µs.
On the 1:500 transformer with k = 0.99999, the secondary voltage falls
through zero while the self and mutual flux rates are still near
17 GV each, with opposite signs. At `d643c49` a BDF step shrank to
6.78 × 10⁻²¹ s and the residual at the second winding was still
2.46 µV. On a stalled Newton iteration, recompute these flux changes
from both words of the current increments, including the BDF history.
Trapezoidal integration keeps its previous flow. Neither test changes
the Newton limits.

Run `python3 tools/test.py magnetics`. In `snubber_transient` each
switch state and affine supply segment has a closed-form current
trajectory with two decaying exponentials. One picosecond after
opening, the predicted currents are 4.36422679 A and 5.20699065 mA.
BDF differed by less than 0.32 µA and 0.64 nA, trapezoidal by less
than 16 µA and 34 nA. The test also reverses coupling to −0.999999 and
samples after 100 fs. The ideal switch model omits winding capacitance,
so this checks the equations at short times without predicting a
physical switch's bandwidth.

### Switch and rectifier without a shunt capacitance

Run `python3 tests/magnetics/check.py out/mirch-models`. Two Zepto cases
failed at adjacent timestamps on `d643c49`.

* In Z2-04 the floating gate source fixes the square-law overdrive.
  After the catch diode reaches reverse saturation, the winding voltage
  rises at L β (dVgs/dt)² = 10¹⁷ V/s. At 60 as past threshold it should
  reach 6 V. SDIRK2 removes the known quadratic term from the flux
  difference and differentiates it exactly. BDF and trap keep the same
  gate constraint through the knee. The three estimates of V(out) at
  15 µs agree within 2 µV. The lift covers an ideal Level 1 follower,
  one uncoupled winding and a bare diode. Gate overlap, body effect
  and channel-length modulation remain outside this case.
* In Z1-18 a sinusoidal transformer secondary feeds a series-contact
  diode with zero stored charge. Near reverse saturation SDIRK2 refines
  the approach within a tick, with backward Euler for the finest cells.
  The local chord of a SIN voltage must satisfy an absolute curvature
  bound. Driven shooting records the accepted stages and replays their
  tangents with local durations. The `commutation_steps` count excludes
  rejected refinements. This replay covers orbit closure only. Periodic
  AC and noise still require a conventional stage grid.

The rectifier mean is 5.95976116 V. The mean secondary current cancels
the load current of 11.9195223 mA, and both winding voltages integrate
to zero within 10 nV of mean voltage. After 40 µs, a separate BDF
transient gives 5.68981352 V, within 30 nV of the orbit start. Neither
test resolves the physical switching time within one clock increment.

### Zepto Z1-10 · Push-pull turn-off

Run `python3 tests/magnetics/check.py out/mirch`. With no snubber,
overlap, channel-length modulation or breakdown, the gate can impose
the entire primary current. At 9.03595 µs the channel law gives 3.125 A
and −125 GA/s. Eliminate both secondary rates using the sum of their
oriented voltages. The remaining primary voltage is
(100 µH × (1 − 2 × 0.995² / 1.998) × (−125 GA/s) = −112299.80 V).
The check allows 10 mV on that difference. This ideal switch can
produce megavolt peaks. Extrapolating them to hardware would require
a different device and parasitic model.

At `d643c49` the 200 µs deck spent 20,000 steps near the first
threshold at 1.004 µs. Restoring the two-word absolute winding
current balance also matters on turn-off. A frozen mismatch would
produce a spurious voltage proportional to L/h on the next tick.
Near reverse saturation we recover the small diode current above
−Is before forming the correction. The local subdivisions still
check interior excursions as well as endpoint agreement.

Auto and BDF reach 43.94115 V with the default budget. The 20,000-step
cap remains too small. The short regression checks both auto and trap
through the opposite drive. Explicit trap still fails later on the
long deck and SDIRK2 can stall at the initial threshold.
