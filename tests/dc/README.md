# DC operating points

Run `python3 tests/dc/check.py out/mirch` after building. The tests cover both
input rails on a 1,024-stage level-1 chain, a conflicting drive, a floating
drain, stiff resistors, and prescribed capacitor and inductor states.

[Starting a carry chain](channel-seed.md) explains the compact-model
Newton guess and compares all 256 starts of a 4×4 multiplier.

## Which equilibrium?

```sh
out/mirch run tests/dc/latch.cir
out/mirch run tests/dc/latch.cir lo=1.8 step=-.01
out/mirch run tests/dc/latch.cir lo=.9
python3 tests/dc/sweep.py out/mirch
```

The [latch](latch.cir) has two matched inverters and a 1 kΩ input drive.
At 0.9 V symmetry gives one solution with both nodes at 0.9 V. Another
has `qb = 1.8 V` and `q < 0.45 V`. Its only channel current obeys
`(0.9 − q) / 1000 = 0.001 q (1.35 − q/2) (1 + 0.04 q)` in amperes.
Reflect about half supply to get the third equilibrium. With 10 mV steps
the ascending path ends at 0.4165196372 V, the descending path at
1.3834803628 V and a single cold point at 0.9 V. At `e989348` only
independent `.op` requests were available. The test checks both KCL rows
against the transistor equations across 181 points in each direction.

### Following a fold

Direct warm Newton stalled at 1.49 V on the ascending latch path in
the first experiment. The recovered q is 1.6645837371 V. On a convergence
failure Mirch now tries up to two midpoint drives on the axis that
changed, retrying the target from each solved midpoint. At a new row
this follows the outer source from the previous row's first solution.

When a branch disappears, smaller drive steps alone cannot reach the
new equilibrium. At the requested drive add temporary damping
`G (x − anchor)` to each node balance. Start at 1 mS and move the
anchor after each converged trial. A failed trial quadruples G. Every
fourth success, try the original equations with no damping. Only an
unshunted solution at the requested drive can enter the series.

The infinity norm of the temporary currents estimates the remaining
imbalance. For one growing mode with slope −a, implicit relaxation
amplifies its residual by `r = G / (G − a)`. When the norm grows, use
`G_next = max(G/2, 2 G (1 − 1/r))` to target at most twofold growth
in that model. Otherwise halve G. Several modes can defeat this
estimate. Bound the work at 128 relaxation attempts with 20 Newton
iterations per trial, including the periodic releases. The initial
warm solve and retries from solved midpoints normally allow 100 iterations.
[Balanced MOS stacks](#an-off-transmission-gate-driving-an-inverter)
can take longer. The short trial limits stay fixed.
The added damping supplies no switching time or stability evidence.

[The cubic regression](sweep.py) sets `x³ − x = Vin`. Its turning
points occur at `x = ±1/√3`, with `|Vin| = 2/(3√3) ≈ 0.38490018 V`.
Sweep through zero between ±0.384901 V. The endpoints have unique
roots, while zero has three. Both directions failed at the last drive
on `23a2f1d`. Both now finish and the middle sample stays at −1 V on
the way up and +1 V on the way down. A quadratic with no real solution
still reports a failed point. Moving the cubic endpoint very close
to the fold can exhaust the retry budget.

For a six-transistor Schmitt trigger, use an [all-corners ASAP7
project](../../docs/pdk.md#run-one-design-at-several-corners).

```sh
python3 tests/dc/schmitt.py out/mirch out/fins
```

The check varies feedback strength and repeats both directions at
5, 10, 20, 50 and 100 mV steps. At 5 mV the first inverted sample on
the way up was 435, 460 and 480 mV for two, four and eight feedback
fins at TT. In reverse it was 260, 240 and 220 mV respectively. The
check requires opposite outputs throughout the sampled 300–400 mV
window and agreement within 10 nV at matching drives on each path.
At `23a2f1d` 15 of these 30 sweeps completed. All 30 now finish.
On the original 15 the Newton count fell from 14,630 to 8,045. A
separate 24-case FreePDK45 check with the same topology still passed
but used 10,023 Newton iterations, up from 8,836. These are solver
work counts. A shared device model error could pass both comparisons.

A coarse step can skip a branch even when every Newton solve converges.
In the same topology a 250 mV grid reached a different equilibrium
than a 5 mV grid. Check both sweep directions and refine the grid near
the transition. To claim a switching threshold for a given input slew,
drive that ramp in a transient.

### Returning to zero in a behavioral sweep

In [sweep.py](sweep.py), a 1 kΩ lead drives the behavioral current
`1u*(exp(v(x)/.026)-1)`. The drive voltage rises strictly with x and
equals zero only at x = 0 V. At `d643c49` the reverse sweep from
1 V failed at zero. The exponential rounded to one while its slope
remained nonzero, so every Newton step removed a constant fraction
of the remaining voltage and the relative update never settled.

After repeated small corrections, Mirch can try zero for shrinking
sub-picovolt nodes and sub-100 fA branch currents. This trial skips
conditional laws. It checks that the individual Jacobian entries
are unchanged and that all affected equations vanish. The full solve must still pass the usual
residual and update tests. Both sweep directions now give exactly
0 V. An earlier trial without the Jacobian check switched a 1 aV
quadratic to its other root at zero. The test keeps that nodeset
and a cubic with a singular zero root. These checks cannot prove
branch uniqueness for arbitrary behavioral laws.

## Two-source characteristic curves

In a DC sweep, `ddt` contributes zero and `idt` retains its initial
value at every point. At `f659a73` a compiled plan could retain a pointer
to a temporary bias circuit after the first point. A 1 kΩ load with a
parallel `25p*ddt(v(out))` current source could crash or give 0 V on
every row of a 0 to 1 mA sweep. The sweep now owns the stationary
equations until the last point. [The check](sweep.py) expects 0, 0.5
and 1 V and tests a two-source grid through a transmission line.

```sh
out/mirch run tests/dc/family.cir
python3 tests/dc/sweep.py out/mirch
# Optional cross-check with the pinned ngspice build
python3 tests/dc/sweep.py out/mirch out/references/bin/ngspice-47
```

At `47fcc29`, [this tied-gate pair](family.cir) stopped at the second
source with `E_SYNTAX`. Its 200 Ω resistor lets one transistor drive the
other backwards. For gate voltage g, shared source s and drain d, set
`Q(x) = max(g − 0.45 − x, 0)²`. Then
`I(d,s) = 0.0005 (Q(s) − Q(d)) (1 + 0.04 |d − s|)` in amperes.
Bisect `s = 200 (I(d,s) + I(1.2,s))` between 0 and 1.2 V.
At g = 1.2 V and d = 0 V the test drain carries −33.03725 µA.

All 175 points used 174 warm starts. The largest source error against
bisection was 0.24 pV or less, and both channel currents agreed within
0.14 fA. The test also solves all 175 independent `.op` cases in reverse
order. Against ngspice 47 the largest current difference was 12.3 fA
or less. Its Level 1 includes junction leakage absent from these channel
equations. Silicon behavior remains untested.

The solver checks every physical Jacobian and residual while retaining
the linear solver and any compiled plan across the grid. The plan reloads
both source values before each solve. Compared with rebuilding each point, the
175-point family needed 245 factorizations instead of 415 for the same
489 Newton iterations. The [behavioral source tests](sweep.py) check
both extremes. With 45 settings and a fixed gain, one factor suffices.
Replacing the gain with a quadratic response changes the derivatives, and
the run used 50 factorizations for 135 iterations. A changing device
bias can still require new work at every point.

For an end-to-end comparison, pass [the timing script](../../bench/verify/dc_grid.py)
a baseline that rebuilds at each point and a candidate that reuses the plan, built with the same options.

```sh
python3 bench/verify/dc_grid.py out/before-cache out/mirch --repeat 9
```

The script substitutes two compiled EKV transistors. It includes deck
generation, a fresh process, JSON decoding and a source-node KCL check.
Median elapsed times from nine alternating pairs on one shared Linux host
were 13.86 → 4.63 ms for one grid, 150.93 → 34.25 ms for 13 grids changing
the reference bias, and 26.28 → 7.54 ms for two grids adding a 10 kΩ
leak. Every measured value matched exactly. No solve failed, the worst
imbalance was 4.0 fA and the peak child RSS across both builds was
18,112 KiB. These times include warm file caches. The EKV check tests
numerical agreement and KCL. A shared device-law error could pass both.

A second case adds a series offset to the latch above. Sweep the drive
from 0 to 1.6 V at offsets of 0, 0.3, 0.6 and 0.9 V. Every row ends
high. Continuing down the first column retains q = 0.4165196372 V at
the final row start, where a cold solve finds the 0.9 V saddle.
The [grid contract](../../docs/native.md#dc-source-sweeps) matters
even when every point converges.

## Large common modes and linear voltage swings

A 2 V cap on every node update used to make a 1 kV divider tap
unreachable in 100 iterations. Newton now bounds MOS terminal voltage
*differences*, including the internal nodes of compact models. Diodes
and bipolar transistors retain their junction limits. The step still has
one damping factor for the whole circuit.

The correction across each free diode must also meet the voltage equation
tolerance. At −350 V a relative update of 1e−10 could leave 35 nV
uncorrected. A reverse-biased diode across half of a symmetric divider checks
that the last correction survives.

A floating diode terminal can start far from its reference. If a free
diode starts beyond the first forward step, shift entire voltage-source
trees together to try zero bias across a spanning forest of junctions.
If loops defeat that guess, start the voltages at zero. Only the guess
changes. An ideal source forcing an unrepresentable diode current
still gives a device error.

The tests invert the diode equation for a prescribed current, then
split the feed resistance and add an independent 4,096 V divider.
They shift an antiparallel pair by up to 1,500 V and check its load
current, floating source offset and return current. An independent
square-law MOS check moves all three active terminals by about 1 kV.

## When the drop is right and both terminals are wrong

The [shunt](shunt.cir) carries almost 1 A through 1 mΩ. Each end leaks
through 1 TΩ to ground. Symmetry puts the terminals at
±1 A × 1 mΩ / (2 + 1 mΩ / 1 TΩ), almost exactly ±500 µV. Will the
positive terminal exceed 490 µV?

```sh
out/mirch run tests/dc/shunt.cir
python3 bench/verify/dc_returns.py out/mirch
```

The original public build (`5691704`) passed its backward error check
at 1.08e−17. It got the 1 mV drop right but gave +488.28125 and
−511.71875 µV. The positive terminal appeared below threshold.
The revised solve recovers both
terminals to within 1 fV. This also changes a transient initialized from
the same DC bias. For a 1 Ω shunt made of a thousand 1 mΩ sections,
the original calculation even put both ends below ground.

Only the currents crossing the boundary of the pair can set the common
voltage. Summing completed node balances can lose the leakage next to
1 A. Mirch keeps a separate sum of external currents from the original
terminal flows and checks it in addition to each node balance. For the
Newton step, use one common voltage and differences within the group.
Writing the change of variables as `x = T y`, the new system uses
`Tᵀ J T` assembled before combining duplicate matrix entries. A root
row becomes the sum of the group's rows. The right hand side uses the
external sum directly. The transformation is invertible and keeps every
device. The low part of each restored node update survives in the wider
[DC voltages](#small-voltage-drops-on-high-rails).

This path covers the unshunted DC equations for R, C, L, K, V, I, E,
G, F, H, behavioral sources, ordinary diodes, Level 1 MOS, BSIM4
and OSDI MOS cards. A behavioral source contributes its output flow
once, including when the positive terminal is grounded. The solver
uses individual device stamps for the cut. At `d643c49`, replacing
a 1 nS G source by the equivalent B source in parallel with 1 GΩ
left 201 pA of imbalance. A 1 µA load now gives −500 V at the return
and −1 pV across the 1 µΩ wire. A controlled source can also be the
only return, so a failed solve can trigger screening even without
a large resistor ratio.

Compact devices contribute each terminal current before summing tied
pins. Generic OSDI N devices remain outside the cut transformation.
A nonzero current drive also
enables compensated node sums without grouping. With a voltage-controlled
current source this also captures low parts of [linear branch currents](../differential/README.md#what-if-even-one-drain-stalls)
and checks the full correction even on a linear network. A resistor range
greater than 2²⁶ triggers a search for weak returns. Groups stop at
fixed voltage references, resistors no stronger than a direct return
and bridges over 2²⁶ times a neighboring wire's resistance. The first
Jacobian must also show a common response below about √ε of the
internal conductance scale.
These are conditioning heuristics. A circuit with several nested
conductance scales can still hide a weak return.

The [independent check](../../bench/verify/dc_returns.py) solves rational
nodal equations for 60 drive and divider changes and 24 pairs of shunts
with a leakage bridge. A first attempt merging both shunts into one
group missed nine cases. Splitting at weak bridges passed all 84, versus
2 before the change. Every node must agree within 0.1 pV or 1e−10
relative, whichever is larger. The cases informed the algorithm.

A separate draw used two to five shunts with unequal returns, leakage
links, positive and negative excitations and shuffled card order.
Before examining these circuits the revised solver passed 100/100
versus 1/100 on the original build. Try another seed or change the
generator to include several nested levels of coupling.

```sh
python3 bench/verify/dc_returns.py out/mirch --seed 714818
```

The optional [compact check](contacts.py) biases a transistor drain
at 350 mV to measure its current. Replace the clamp by a current
source supplying the drain plus a 1 TΩ return. Circulating ±1 A
through a 10 µΩ shunt should shift the other terminal by ∓10 µV
while preserving 350 mV at the drain. At `23a2f1d` both BSIM4 and
CMG 111 could lose the pivot. With the compact currents included in
the cut, both voltages agree within 2 pV. This checks the circuit
balance using the same device law for calibration and for the test.

```sh
python3 tests/dc/contacts.py out/mirch --osdi out/models/bsimcmg.osdi
```

## Small voltage drops on high rails

For a direct `.op` on R, C, L, independent sources, E, G, Level 1 MOS,
bipolar transistors, ordinary and
[thermal diodes](../ac/README.md#weak-returns-and-near-shorts),
[BSIM4](../../models/bsim4/README.md#evidence-and-failure-cases) and
[BSIM-CMG](../../models/osdi/README.md), `op-refined` reports the use
of wider node voltages. The accumulator uses binary128 on compilers
with `__float128` and falls back to `long double` elsewhere. The
tightest regression cases require binary128. Beyond the weak returns
above, this happens when a linear solve or a small Newton update still
leaves excess physical imbalance. The solver subtracts the nodes before rounding a drop
to binary64 for device evaluation and for the probe. Jacobians, branch
currents and linear solves stay in binary64. The original physical checks
still apply. A failed refinement remains a failed solve.

Request **`v(in,b)` directly**. In the 1,024 V regression a 4 fA load
through 2 Ω requires 8 fV. With a 64-bit significand the spacing just below
1,024 V is 55.51 aV. That gives 7.993606 fV and leaves 3.20 aA of
imbalance. Binary128 recovers 8 fV. Both voltages round to 1,024 V in JSON.
Subtracting those loses the entire drop and implies 4 fA imbalance.

An absolute 1 fA or 1 pV floor can exceed the entire input. At the
unshunted DC solution Mirch also checks driven KCL rows against the
sum of their absolute terminal currents and independent voltage sources
against their nonzero imposed offsets, both to √ε relative (about 1.49e−8).
The tests include a 400 aA drive, a 100 aV offset on a 48 V rail and
a 100 aA signal between two opposing 1 A loads. Even binary128 cannot
resolve the same offset on a 10²² V rail. Mirch reports a failed solve.

A resistive contact between nodes within √ε of their largest absolute
bias can lose half the significand to subtraction. Such a contact
gets an additional √ε relative KCL check at both ends when the
devices and caller support wide refinement. On a sweep, include
the preceding bias in this screen to catch a stale supply current
at zero. This extra check stops at ε × 1 fA to avoid chasing
cancellation noise on an unloaded wire. The original physical and
prescribed-drive checks still apply. A 0.7 V source feeding 10 PΩ through 10 µΩ and a
zero-volt ammeter should supply 70 aA. At `23a2f1d` the source and
ammeter agreed but the resistor reported zero. The revised check
recovers 70 aA and the 7 × 10⁻²² V drop.

Wider node differences still feed binary64 compact models. In the
[mixed switching fabric](../../bench/unfamiliar/05_mixed_rc_fabric/fabric_coupled.cir)
the drain sits about 8 nV above ground, while its bias relative to the source
is close to −0.8 V. Rounding that bias can move the current more than the
extra relative check allows. After a wide correction, that extra check
allows up to two machine epsilons times the local sum of absolute compact
derivatives times bias magnitude, capped at 10⁻⁵ of the absolute current
sum. Wire conductance contributes nothing to the allowance. The physical
and prescribed-drive checks stay unchanged. [contacts.py](contacts.py)
checks the supply current against the rail drop and repeats this with a
BSIM4 package where the return current is independently observable.

An open bipolar emitter can draw zero current even as the base
and collector exchange 10 fA. In the 400 V cascode at `9b484b9`,
separately rounded reverse junction currents left 2.465 × 10⁻³¹ A at
the internal emitter of a 0.2 Ω contact. After wide refinement the
[bipolar evaluator](../../src/bipolar.cpp) now retains both reverse
junction currents through the terminal sums. It uses the same
exponential and cubic laws. The derivatives and base-charge factor
remain binary64. No residual threshold changes.

For a 12 V base, let r and f be the collector and emitter junction
currents divided by IS. With BR = 1, BF = 30 and no Early effect,
an open emitter requires f = 30r/31. Inverting the cubic tail gives
VBE = −89.67232427 mV. The cascode now agrees and draws 10.32258065 fA
from its high rail. [The DC tests](check.py) replace the off MOSFET with
a known load, reverse the polarity, and cross the exponential-to-cubic
join by varying BF. They resolve ±10⁻²¹ A but reject an imposed 10⁻³¹ A
that the contact drop cannot represent accurately. Very weak junctions
can still leave an unresolved pivot, for example at BF = 30, IS = 10⁻¹⁷ A.
Transient stamps still use binary64. In a stationary 1 ns BDF run of the
cascode, VBE drifted by 138 nV at defaults and 30 pV at `rtol=1e-10`.
The drift did not decrease monotonically with tighter tolerances.

These local checks give no general forward-error guarantee. A weak
current in a node with many large currents can still evade detection.

The `bias` command preserves the extra voltage bits when re-evaluating
each device. A temporary shunt stage can also refine its initial guess.
The next solve starts from the rounded voltages. CMG receives source-relative electrical voltages. Explicit 107
contact drops retain their own reference.

A 10 µΩ extracted resistor near 0.7 V has an 11.1 pA current grid in
binary64 and a 5.42 fA grid even with a 64-bit significand. In the
10 pA test a 64-bit significand leaves 1.765 fA of imbalance. Binary128
recovers the required 0.1 fV. An extracted ASAP7 NAND, full adder and
flip-flop reproduced this failure at private interconnect nodes.

If the DC solve needed refinement, the solver re-evaluates the
binary64 projection at time zero, including for the temporary voltage
sources in a clamped `.ic` or `.prebias` start. Its KCL limit is `0.5 (0.001 atol + rtol Σ|I|)` in amperes
with no charge allowance. Each voltage equation must meet `atol`. The
10 pA test with two parallel 20 µΩ contacts accepts startup at
1 µV but rejects it at 1 pV with `E_RESIDUAL`. A single 10 µΩ link
can retain its branch current and now passes at 1 pV, measuring
10 pA and 0.1 fV. Both require the original unshunted DC checks.

The same check applies to `init=given` and switch events. Include
capacitor slope currents in KCL and test held winding currents against
`0.001 atol`. At `9b484b9` a 6 V capacitor feeding a 1 MΩ load through
a closed 50 mΩ switch failed initialization with a 2.92 fA imbalance.
With zero initial winding current, the divider predicts
6 × 10⁶ / (10⁶ + 0.05) = 5.999999700000015 V. The
[DC checks](check.py) now recover that voltage for both polarities
and reject the rounded state at `atol=1e-12 rtol=1e-12`. For the
original four-switch buck converter, BDF, trap and SDIRK2 measured
5.88635440 to 5.88635451 V over 1.5 to 2 ms. Removing the initial
conditions changed the average to 5.890825 V over the same window.

### Compensated channel currents at startup

On `e0ede08`, a 48 V supply feeding 4.8 TΩ through a 48 kS level 1
MOSFET delivered 10 pA at DC. The 0.208 fV channel drop vanished when
both nodes rounded to 48 V. The resulting imbalance exceeded the 5 pA
startup limit. BDF and trap now retry a failed projection with the
second voltage word already used by their channel and charge updates.
They check all rows again and report ±10 pA for the two polarities
at time zero and 1 ns. Other device currents still use the rounded
stamp. Ordinary voltage samples still have binary64 resolution.
SDIRK2 retains its startup refusal for this example.

Automatic selection can use BDF for LC networks with smooth insulated
gate drives depending only on ground-referenced voltage sources.
Each gate must be unloaded and referenced to its own source. With
no body effect or overlap capacitance, eliminating each such leaf
leaves a monotone channel with prescribed gate overdrive. The same
capacitor-loop and winding-cut checks as for passive networks apply
even with every channel off. This rules out derivative jumps from
the source slopes and avoids repeated sinusoidal projection. Adding
a gate capacitor invalidates the test.

Run `python3 tests/dc/check.py out/mirch-models` to check both polarities,
the loaded gate and a clamped 10 V divider. A 20 mΩ return in the
divider left a 20.85 fA DC residual before refinement. The capacitor
now starts at 20.0199599 µV and discharges through 2 Ω. The rounded
state is still rejected when the transient budget is 1.5 fA.

## Compact supply contacts during a transient

A 10 µΩ contact can still be carrying current when the two node
voltages round to the same binary64 value. During a DC-started
transient on RLC, independent sources and MOS cards including BSIM4
or OSDI MOS, a contact of at most 1 mΩ between a prescribed rail
and a free net can retain its own branch current. The ordinary
transient contact screen can also select larger resistors at tight
tolerances. The method keeps both nodes and the full equation
`Vp − Vn = R I`. Newton also applies it to increments to avoid
reinjecting the rounding error each step. Request `v(p,n)` directly
to read the signed product, including across a series 0 V ammeter.

In a passive circuit the transient contact screen applies to links
between free storage nodes and from a prescribed rail to either end
of a capacitor. On `39c8f5a` the [coupled ramp](../bdf_quality/check.py)
failed through a 100 µΩ supply feed. The one-ULP current change
already exceeded the KCL budget. Now BDF, trap and SDIRK2 recover
1.4 fC to within 0.005 aC at both 100 µΩ and 1 µΩ. Run
`python3 tests/bdf_quality/check.py out/mirch` to check contact polarity,
peak current and the partial charge two picoseconds after the ramp.

The [compact check](contacts.py) adds a 20 pA pulse to a 70 aA
resistive load and checks the return through a 10 µΩ feed, including
after the pulse. At `23a2f1d` the resistor could read zero while the
sensor still carried current. SDIRK2, BDF and trap now agree with
both plateau currents within 20 ppm on the synthetic BSIM4 and CMG
gates. These bounds apply to the two samples in that experiment.
Faster edges can draw additional displacement current.

A cycle through selected contacts, voltage sources or inductors
keeps the original nodal formulation. Correct total current alone
would not determine how parallel contacts divide it. Internal mesh
links, arbitrary differences spanning multiple contacts, delayed
lines, prebias and explicit initial states remain outside this
compact supply treatment.

## Does a floating driver need to traverse the whole supply?

The [contact tests](check.py) put a Level 1 transistor on a 48 V rail.
A 450 nA drain current crosses a 1 µΩ lead. Binary64 absolute voltages
there have a 7.11 nA current grid, too coarse to balance the drain.
The wider solve recovers the 450 fV drop and supplies the same channel
bias to small-signal AC. Tests also swap drain and source, reverse
polarities, move the circuit to −1,024 V and repeat the contact check
on a bipolar collector with a known base current.

If a transistor's free terminal starts at zero, the two-volt step limit
can make a perfectly ordinary bias unreachable within 100 iterations.
After a failed solve, Mirch tries another starting point before applying
temporary shunts. Preserve ideal source and short-circuit constraints.
Join remaining trees along resistors, taking the lowest resistance first.
Assume zero current on the chosen wires only to construct the guess.
Then solve the original equations. This guess can still fail when two
strong sources compete, and the fallback does not establish uniqueness.

A different case needs no new guess. A Level 1 switch across a 1,200 V
divider can sit in cutoff for the whole step. With zero body effect,
both ends' overdrives are affine along the update. If both stay nonpositive
there is no channel current. If one stays nonpositive while the other is
fixed, channel current varies at most linearly through channel-length
modulation. These channels no longer limit the step. All original balance
and update checks still apply.

## Skipping Newton on a CMOS chain

At an unloaded gate, if a conducting transistor has one known channel
terminal, try setting the other to the same voltage. Propagate through
resistors too. Every accepted device is either off or has zero channel
drop. The transconductances vanish. Every free node has a positive
conductance path to a fixed potential, so the reduced Jacobian is a
grounded resistive Laplacian with no nullspace. A final device evaluation
must show exactly zero imbalance. The graph proof requires grounded
independent sources, level 1 with no body effect, and no unresolved node.
It proves a locally isolated solution. Other operating points can exist.

Both 1,024-stage tests use zero Newton steps. At the midpoint of a
symmetric inverter both devices conduct and the proof fails. The ordinary
solver then recovers 0.9 V. A disconnected drain still fails as singular.
A 1 V source driving 1 µΩ then 10 GΩ to ground now recovers a 0.1 fV
drop on the first resistor. With 1e−26 Ω then 10 GΩ that drop disappears
even in binary128. The solver rejects the remaining physical imbalance
despite the small matrix residual.

See the [32 pV differential and five-drain tests](../differential/README.md#can-a-small-dc-residual-hide-the-whole-signal)
for a failure that survives a small residual and a trial-step change
that preserves the original Newton acceptance limits.

### A floating stack can still have a determined output

A NAND with both inputs low has a high output. Its internal series nMOS
node has no unique DC voltage in the ideal level-1 model. Any value
keeping both devices strictly off gives the same zero terminal currents.
To identify these free nodes, try the highest known potential for such an nMOS
stack, or the lowest for a pMOS stack. Each free node must touch at least
two channels of one polarity, drive no gate and have no other DC load.
Check strict cutoff on every incident channel, structural grounding
through the potential channel paths, and **zero** imbalance on every
original equation. The conducting paths still give a nonsingular reduced
Jacobian on all remaining nodes. This proves a local family of equilibria.
It cannot establish global uniqueness or choose an initial charge.

Method `op-cutoff` lists these nodes in `stats.dc_floating`. Probes that
depend on a free voltage have status `undetermined_dc` without a value.
The witness is private to the proof. It cannot seed a transient, small
signal analysis, sensitivity or device bias readout. Supply a physical
leakage path or initial charge where that freedom matters.

For ordinary transient startup, once the same cutoff proof succeeds,
Mirch can solve the [initial charge equations](../stack_start/README.md)
for these free nodes. It never uses the DC witness as the initial voltage.

Run `python3 tests/dc/stacks.py out/mirch` for all 256 input pairs on
the [4×4 Wallace multiplier](../../bench/logic/adder.py) with its loads
and without prescribed capacitor voltages. At `e989348` all 256 gave
`E_SINGULAR`. All now give the independently predicted eight product
bits (0 or 1.8 V) and 0 A supply current with zero Newton solves.
A complementary NOR test adds a 1 TΩ return and checks that the
formerly unknown midpoint becomes measurable. These are ideal level-1
devices with zero subthreshold conduction.

## Recovering bias after a failed shunt step

The six-stage chain with a 100 Ω supply wire and body effect reproduces
a failure of the ordinary Newton path at `ddd5f11`. At the transition from
1 mS to 10 µS of temporary conductance to ground per node, the correction
on the second inverter failed the linear backward error check by nearly
ten orders of magnitude. The unloaded circuit has an alternating 1.2 V
and 0 V solution with zero supply current. The test checks every output
and the supply, so it would catch leakage through a leftover shunt.

After a failed nonlinear solve the solver tries 1 mS, 10 µS, 100 nS, 1 nS
and zero. For a failed reduction it restores the last converged point and
splits the interval into four steps with equal ratios. Toward zero it
halves the last conductance. Eight subdivisions in total bound the work.
Each attempt retains the same physical residual and linear solve tests.
The original unshunted Jacobian must still be solvable, including at a
zero-current solution. Multiple operating points can exist. A continuation
path gives no guarantee about which one a power-up sequence will reach.
See [compact-model cases](../../models/mixed/README.md) for larger failures.

When the temporary shunts and isolated-input ramp both stall, the
solver can ramp independent current and voltage sources together. Each
intermediate point penalizes motion from the last accepted trial by
g × (v − v_previous), with g = 1 mS × (1 − fraction)⁴. Failed trials
halve the increment. The final trial uses the original sources and no
penalty. If 32 attempts fail or the increment drops below 1e−6,
retry the isolated-input algorithm with **all** grounded voltage
sources, including shared supplies. Keep current drives and floating
reference drops fixed. This second ramp uses up to 32 steps without a
shunt, so a weak keeper need not compete against a temporary load.

For an unresolved diode loop, retry at full supply. Start the public
pins at a common forward bias (smallest junction step from zero). Up to
24 implicit relaxation trials use an initial 100 µS conductance to the
last accepted trial, multiplying by four after failure and halving after
success. Each success triggers an immediate test without any damping.
With MOS contacts this pass can repeat once. After four tiny Newton
corrections that still miss KCL on wide voltages, the retry takes half
a step and checks the original residual and full correction again.
This recovered a 3.7 fA gate residual against a 1 fA limit in a combined
BSIM4 build. The first, undamped pass alone sufficed in the earlier
build. The retry keeps the same acceptance limits.
The counts in `stats.dc_supply_steps` and `stats.dc_relaxations` describe
attempted stages. None of these numerical steps has physical timing.

The [compact DC check](compact.py) covers a 0.5 V to 0.8 V level
shifter in both polarities and a footed domino gate with both data
switches off. The keeper holds the dynamic node near 0.7 V. Include
the optional FreePDK45 loop with the following command.

```sh
python3 tests/dc/compact.py out/process/asap7-corners --free45 out/process/free45
```

The ideal −1000 V/V amplifier in the bandgap example
failed to converge on `23a2f1d`. Its solution is a warning for
designers. With 1.8 V supply, the amplifier forces −4.19433 V onto
the gate and supply current exceeds 3 A. The 1.2 kΩ resistor carries
3.4391 µA, matching the current computed directly from the 8 fA
diode's Shockley law. Passing the equations says nothing about whether
a physical amplifier could produce this voltage or whether the MOS
model is accurate so far outside the intended range.

The [eight-transistor unity-gain amplifier](../stack_start/ota.cir)
failed at the first 1 mS shunt on `47fcc29`, with 242.995 µA residual
at the tail. The fallback returns 0.989979687105 V for a 0.99 V input.
ngspice 47 gives 0.989979687099 V with reltol=1e−8, abstol=1e−16 and
vntol=1e−11. Explicitly set every W and L when comparing. The simulators'
default dimensions can differ. The [regression](../stack_start/check.py)
independently evaluates the level-1 current equations at all six biases
and checks branch balance below 1 pA for five reference-current and load
combinations. The tail transistor can leave saturation, invalidating an
ideal mirror assumption. Run `python3 tests/stack_start/check.py out/mirch`.

## Exploratory process timing

Run the following with the paths to the three executables.

```sh
python3 tests/dc/compare.py out/mirch /path/to/ngspice-47 /path/to/Xyce-7.10.0
```

The trial times a fresh Python process through generation, simulation and
decoding all 1,024 voltages. Scoring happens afterward against alternating
1.8 V and 0 V rails, with a 1 µV limit per node. Three rotating runs of
the solver at 57ec9bf, GCC 13.3 with the default Makefile flags, gave
the following warm filesystem observations. Each entry uses a new
simulator process. Peak child RSS in KiB is the largest OS high water
mark, which can include memory inherited from the worker before exec.

| Engine | Wall time per trial (ms) | Worst rail error (V) | Peak child RSS (KiB) |
| --- | --- | --- | --- |
| Mirch | 27.359, 27.369, 27.857 | 0 | 13,824 |
| ngspice 47 KLU | 181.116, 181.253, 179.050 | 1.21e-17 or less | 17,884 |
| Xyce 7.10.0 serial | 182.334, 188.972, 180.719 | 2.79e-8 or less | 73,984 |

No failures occurred. The references include small junction currents and
shunts (`is=1e-30`, `gmin=1e-20`). The Mirch model omits both. Only the
rail decision is compared. This probe uses one setting per engine and
different native output mechanisms, so it establishes neither a tuned
speed comparison nor a transient or leakage prediction.

## When a weak CMG stack jitters at equilibrium

Run `python3 tests/dc/compact.py out/process/asap7-corners` with the
pinned CMG 107 module and the ASAP7 all-corners library. The four-device
off stack reproduces the update stalls observed on `23a2f1d`.
The largest residual can be a contact's auxiliary voltage constraint
(`ddrop` or `sdrop`). The stack's intrinsic drain and source currents
can change by just tens of zeptoamperes between iterations, enough for
a sub-picosiemens path to move by hundreds of nanovolts.

After two balanced iterations, the solver watches five or more consecutive
full corrections within 1 µV. Every voltage still above its ordinary
update limit must have changed correction sign. The final exceptions are
limited to drain/source stacks and resistive connections in CMG 107
and PSP networks with independent sources and capacitors. The projected change
due to these voltages must stay within 10 aA per intrinsic current row
(sum of absolute Jacobian contributions) and per affected resistor.
A CMG 107 stack tap driving another gate must additionally show inward
corrections at two voltages separated by at most the ordinary update
limit on **each** unsettled node. The current bounds include the gate
derivatives. Newton probes nearby voltages only on balanced trials.
Body, PSP gate, contact drop, source and branch updates retain their ordinary
checks. All KCL, drive and Jacobian checks remain in force. An actual
floating node still fails. `stats.dc_stack_update_V` records the largest
accepted unshunted exception in volts. It is **not** a forward error
bound. Use a voltage clamp or a tighter device model before relying on
a microvolt difference at these nodes.

The TT pass gate at 0 °C and 0.763 V stalled on `fb42859`. In the
reduced clamp test the gate settles near 4.631116 mV. Clamping it
2 nV below and above this point gives +0.293 aA and −0.306 aA.
Opposing corrections in a coupled circuit cannot prove a unique root.

At −40 °C and 0.7 V the top tap settled at 39.71963 mV. Replacing
every tap by a voltage clamp removes the weak unknowns. Forcing just
the top tap 2 µV below or above that result changed its clamp current
from +0.208 aA to −0.198 aA. The test checks the sign at all three taps
at −40, 25 and 125 °C and excludes an added high-gain sense amplifier
from the exception. The clamp check uses the same device model and tests
a local current reversal, without proving uniqueness or silicon accuracy.

### An off transmission gate driving an inverter

The [compact-model check](compact.py) also connects three or five off
transmission gates in series to an inverter. At `f2f8c27` both FF cases
failed DC bias. The five-stage case could pass the residual test three
times in a row. [Holding settled voltages](../differential/README.md#can-a-small-dc-residual-hide-the-whole-signal)
then froze the output and contact drops while the input gate moved.
The next current imbalance exceeded 10 fA on the first such trial,
breaking the sequence of balanced checks. After a trial loses balance,
Mirch keeps the coupled corrections together for the rest of that Newton
solve. The gate and branch updates must still pass their usual checks.

At 0.8 V and 27 °C the five-stage gate settled at 309.819721 mV and
the output at 799.086553 mV. Clamping the gate 2 µV below and above
that bias while leaving all earlier taps free gave +64.80 and −64.72 aA
at the clamp. As expected for an inverter, the output moved up and down
by about 69 nV. Reversing the input settled without a stack exception.
A four-stage variant at 0.75 V still failed at 27 °C on `ef28727`. It
needed 168 iterations for the gate, load and contacts to settle together.
Near the 100-iteration limit, an ordinary unshunted MOS solve can now
continue to 400 if eight successive residual checks passed and every
voltage correction is below 1 µV. The extra work gives the coupled
corrections more chances to settle under the same acceptance tests.
Initial-condition constraints and event projections remain excluded.

The four-stage gate settled at 386.839 mV and the output at 734.755 mV.
Clamping the gate 2 µV either side produced +78.51 and −78.55 aA and
opposite output changes of about 948 nV. Passing a local clamp check
does not establish a unique bias or a correct power-up state.

```sh
python3 tests/dc/compact.py out/process/asap7-corners --mirch out/mirch-models --pass-grid
```

The optional grid covers two to seven stages, three corners, five
temperatures, four supplies and changes to the driver and inverter
widths. Solves increased from 439 to 444 of 444. Among the previously
solved cases no measured voltage moved by more than 18 nV. The longest
successful startup grew from 2,183 to 3,563 iterations across all
attempts. On a separate 1,439-case sweep through nine stages, failures
fell from 20 to three. One remaining example uses nine stages, FF,
−40 °C, 0.85 V, three driver fins and eight load fins. A secant trial
applied earlier recovered all five original failures but broke 13
previously solved cases on that second sweep.

### Resolving a tiny current on a moving wire

Split the bottom tap into two 0.21 Ω wires in series. The midpoint
has no load, so the two measured currents must agree, even if both
are below the absolute KCL tolerance. At `0d0c0a0` this circuit failed
at −40 °C in all three SRAM corners. At the slow corner, the Newton
update above the wire can exceed 100 nV while its drop is only 0.17 fV.

The [compact-model test](compact.py) checks that the wire currents
agree within √ε times their absolute sum. When only this relative check
fails on an otherwise settled CMG 107 circuit, Mirch can try a correction
with the intrinsic drain and source voltages held fixed. This preserves
the local contact Jacobian and lets the wires settle at that bias.
The next iteration must still solve the full Jacobian and pass the
original residual, update and wire checks. A failed wire check blocks
acceptance even when the stack has changed direction repeatedly.

The slow-corner result was 0.8201 fA. In the original extracted SRAM
flip-flop, the same fix allowed the transient to run. At 25 °C and
0.7 V this slow corner had **no** 0.35 V crossing in 300 ps. A separate
ngspice 47 run with the same compact model also stayed above 0.57 V.
At the typical corner Mirch reported a falling edge at 179.447 ps
and ngspice at 179.448 ps. Agreement on these inputs cannot validate
the model or establish a timing margin.

### PSP with external stack taps

The [reference shift experiment](../../bench/pdk/translated.py) also
checks a four-input NAND at all five SG13G2 corners. With all four
NMOS transistors off, the three taps can jitter by a few nanovolts.
PSP exposes these drain and source nodes directly. Require its private
coordinates to settle normally and apply the 10 aA check to every terminal
and private row. At TT, −40 °C the top tap was 34.924402 mV. Moving its
clamp by ±2 µV with the other taps fixed required about ∓14.6 aA.
An extra dependent source reading the taps blocks this exception.

## A switch riding on a 48 V bus

[The optional compact-model checks](contacts.py) put identical transmission
gates on +48 V and −48 V references. The two domains share a coupling
capacitor. At DC that capacitor is open. Both switches should select the
same local 70 mV input and neither reference should carry DC current.
Run `python3 tests/dc/contacts.py out/mirch --osdi "$OSDI"` with BSIM4
and a trusted CMG 111 module.

For RLC networks with MOS devices and independent sources, a single ideal
voltage source to ground gives a local reference. Seed free voltage trees
there and use the same reference for temporary shunts. Local model
quantities such as contact drops retain their own zero. Explicit initial
conditions, nodesets and components with other ground paths retain the
ordinary initialization. A published solution must still satisfy the
original equations without those shunts.

### When two taps move together

An alternating 01010 input on a five-device nMOS pulldown leaves
two conducting channels between off devices. In the fast SRAM corner
at 25 °C, the lower channel sat near 48.58 mV with only 1.86 nV
between its ends. Treating each end as moving alone overestimated the
current change and stalled Newton at `c1eb933`.

For a CMG intrinsic drain or source current row i and its other end j,
the projected current budget uses
`|(Jii + Jij) ΔVi| + |Jij (ΔVj − ΔVi)|` when both ends still move.
This charges the common motion and the differential change separately.
Only private contacts on a single device can pair. Its actual intrinsic
KCL residual must also stay within 10 aA. The test clamps one end of
each pair at ±2 µV from the solution and requires a current sign reversal
while the other end remains free.

### A wire with no weaker resistor

Replace both 0.21 Ω segments with 10 µΩ and sweep VDD from 0.65 V
to 0.75 V. At `7e8bd12` the off-stack operating point failed, yet
adding a completely disconnected 1 GΩ resistor made it work. The
resistor ratio had determined whether Mirch looked for weak returns.
Here a transistor provides that return.

After an unresolved MOS bias, Mirch can also screen the Jacobian
for weak contact groups when all the resistances are similar. It
balances the group's external currents and solves for a common voltage
and differential corrections. Successful screening carries into the
next sweep point, starting at the previous bias. The test checks both
wire currents and repeats each point with the disconnected resistor.

The [ASAP7 cell generator](../../examples/asap7/cells.py) provides
adder, flip-flop, mux and NAND decks. Take their extracted views at
all four threshold flavors and three corners. Replace the transient
by an operating point measuring supply current and run at 0.6, 0.7
and 0.8 V and −40, 0, 25, 80 and 125 °C. All 720 solved. On one
host the same experiment at `c1eb933` cost 3.14 s for two workers
launching single-thread processes. Unconditional group screening
cost 4.65 s, so ordinary successful solves skip this retry.

## When a temporary shunt stops helping

A cross-coupled level shifter can lose the equilibrium followed by a
decreasing shunt. Subdividing the same interval eight times still failed
on a CMG 111 example with a 560 mV input and 700 mV supply. After the
first failed interval, try up to eight moving-anchor steps from the
ordinary initial guess. Every fourth successful step tries the original
unshunted equations. If neither release works, continue subdivision from
the previous static solution. The relaxation can add work on difficult
MOS circuits where it does not help.

```sh
python3 tests/dc/contacts.py out/mirch --osdi "$OSDI" --feedback-grid
```

The optional grid spans two synthetic transistor models, four input
voltages, one to six parallel pull-downs, three temperatures, four
reference offsets and both polarities. At `0d0c0a0` 82 of 768 cases
failed, all CMG 111. With local reference initialization and this retry
all 768 solved. Exchanging the two inputs exchanges the outputs. From
500 to 700 mV each selected output also came within 10 mV of its rail.

At 380 mV the output polarity is ambiguous. With three parallel BSIM4
pull-downs at −40 °C, opposite `.nodeset` hints give 700 mV and 174.5 mV
on the same output. Even changing an initial guess can change the root.
Use [prebias](../prebias/README.md) or a transient to investigate which
state a specific startup selects.

### Releasing a stalled bias at full supply

The [compact check](compact.py) includes a 0.5 V to 0.95 V level shifter
with unequal pull-down strengths. Run it with the ASAP7 all-corners kit.

```sh
python3 tests/dc/compact.py out/process/asap7-corners --mirch out/mirch-models
```

At zero input the inverter enables the four-fin pull-down on q, while
the eight-fin one on qb is off. At `f2f8c27` the FF solve stalled at a
2.986054 µS temporary shunt. If a MOS shunt reduction fails to converge
and the source ramps also fail, retry the [moving anchor](#following-a-fold)
from the **last converged shunted point**. This includes a failed reduction
to zero. The same 128-trial bound and unshunted acceptance tests apply.
At 27 °C this takes about 5,400 Newton iterations including failed starts.
The result is q = 62.44 nV, qb = 0.94999772 V with 0.468 nA drawn from
the high rail. Clamping q 100 µV above and below its solution reverses
the clamp current with qb fixed.

Retrying earlier can change a previously solved root. With 0.42 V and
0.7 V rails, two fins on the q pull-down and −40 °C, an early retry
moved q from 619.45 mV to below 1 nV. Keeping this retry last preserves
the cold result. A low q hint still finds the other root. Neither result
predicts the state reached by a specific switching history.
