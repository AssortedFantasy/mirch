# Directed inverter networks

`--feed` attempts a matrix-free transient solve. A result with
`stats.method = "feed-rk4"` used the scalar path. Adding `--batch --reuse`
can also select `feed-replay`. See the [sizing tables](../../bench/feed/README.md).
Run `python3 tests/feed/check.py out/mirch` to check the solver and its guards.
The [cell comparison](../../bench/cell/README.md) also exercises both input
directions across widths, output loads and stage counts.

## Electrical contract

Recognize acyclic forests of complementary inverters with any fanout and
arbitrary node names or device order. Each output has exactly one level 1
NMOS to ground, one level 1 PMOS to a common ideal positive DC supply, and
one or more positive capacitors to ground. Each pair shares a gate and ties
each bulk to its source. Declared Cgs and Cgd must vanish. Positive
threshold magnitudes must sum to less than Vdd. All primary inputs are
ground-referenced DC or monotone PWL within the rails, starting at a rail.
Use operating-point initialization. Feedback, coupling, gate charge, PULSE
or a second edge all reject this optimization.

Voltage samples and crossings against a fixed reference in either polarity
use monotone cubic Hermite arcs. For a supply current sample, evaluate the
PMOS law on those arcs. For MIN and MAX, clip each step to the window and
check both ends, its midpoint and turns bracketed by the current derivative
on each half. The derivative sums contributions from all gates. Several
turns in one half can escape this test. Events with two moving pins still
use linear interpolation between accepted samples. Requesting a trace
uses a separate, general MNA run without the feed strategy.

Windowed supply charge uses a monotone cubic between cumulative RK
integrals with the supply currents as endpoint derivatives. Adjacent windows
recover the original total. This preserves the integration error of the
underlying grid, especially when a transistor changes region during a step.

### Checking a supply pulse

Run `python3 tests/feed/check.py out/mirch`. On the 50 fF inverter there,
the 200–400 ps ramp makes both devices conduct. An independent scalar
check used the drop d from the rail, starting at zero, with
`50 fF d′ = In(input, 1.8−d) − Ip(1.8−input, d)`. With a 1 fs RK4 grid
integrating −Ip over 310–370 ps gives −176.486363 aC. The largest draw
is 5.71080742 µA at 323.481 ps. At revision `d643c49` replay gave
−176.423826 aC and 5.70532861 µA. With the same grid the dense measurements
give −176.487808 aC and 5.71080734 µA. Capping the step at 0.5 ps gives
−176.486367 aC. The test also checks the exact cubic charge during a
falling drive with the PMOS in saturation.

## Why a directed graph helps

With zero gate current and charge, the fanout cannot affect its driver.
Rail-valued input fixes the unique DC output at the opposite rail. One
topological pass initializes the full network. The remaining ODE per gate
is `C dy/dt = Ip(Vdd-u,Vdd-y) - In(u,y)`, for input u and output y. Both
currents use the piecewise level 1 equations with their own W/L, KP, VTO
and lambda. The supply probe integrates minus the sum of Ip. An ideal
input's current is zero.

At y = 0 the vector field points inward or vanishes. The same holds at
y = Vdd. No device reverses in this box. At fixed y the right-hand side
is nonincreasing in u. Starting at equilibrium with a monotone input, the
output is therefore monotone in the opposite direction. Apply the scalar
comparison principle to the solution and its positive time translate,
then induct over gates. Each output has at most one arrival of either
direction. We invert the accepted Hermite arc containing that level, with
slopes limited to keep the interpolant monotone. The numerical timing
error still depends on integration and interpolation errors.

## Step selection and the quiet limit

The fourth-order Runge–Kutta update advances all voltages and supply
charge on one grid, with no matrix, Jacobian or Newton iteration. Define
`g = KP (W/L) (Vdd - |VTO|) (1 + lambda Vdd)` for each device. This
bounds its inward current divided by distance to its conducting rail.
Use at most `0.8 min(C/g)` across all devices, limit a primary input
step to Vdd/16, and multiply both caps by
`min(1,(rtol/0.001)^(1/4))`. Respect maxstep and all source corners.
Stage excursions outside the rails invalidate this path. These are step
heuristics. They provide no a priori error guarantee. Refine with smaller
maxstep and rtol, especially near a change of MOS region. The fastest
node limits every active step, so severe stiffness can erase the gain.

During constant drive, let m be the minimum of 1e-12 Vdd, 0.01 atol and
one quarter of the smallest threshold magnitude. Every gate must be
within m of its target rail, with the opposing device cut off throughout
the box of possible predecessor voltages. This box stays invariant and
each node can only move nearer its target. Until the next input change,
holding the current voltages fixed then costs at most m per node and at
most m times the sum of high-target capacitances in omitted supply charge.
The bound applies to the tail from the computed state. It excludes previous
discretization error and subsequent propagation.

A test with an input ramp lasting 1 attosecond into 1 mF exposes a tempting broken version of
this rule. The input finishes before the output can move by a representable
amount. Checking only distance to the nearest rail would skip the entire
discharge. Checking cutoff at the target rail gives the expected half-voltage
arrival at about 1.813 s, independent of the million-second stop time.

### When can a crossing reach the rail?

For a grounded load, let d be its distance to either rail. The
conductance bound g above gives `d′ ≥ −g d / C` at every instant, even
with a moving gate. Thus after any positive distance d₀, the distance
stays at least `d₀ exp(−g Δt / C)` over each finite interval. A node
that starts on a rail has no arrival there until it first leaves, and
after leaving it cannot return in finite time.

A voltage sample may round to the rail or use the certified terminal
approximation. Neither is evidence of an arrival. For example, both
loads in this comparison must report `no_crossing_in_window`.

```sh
out/mirch compare examples/cell/chain.cir --vary C6.c 10f 40f \
    --ask 'rail v(x6) rise=1 level=1.8' --minimize rail 1ps
```

The same proof applies with a fixed reference and either voltage polarity.
Two loaded outputs cannot first arrive at opposite rails simultaneously.
A driven PWL pin **can** arrive at a prescribed rail. The source knots
determine that event against a fixed reference. A moving reference can
also create real differential crossings, so only provably impossible
extrema are excluded there.

Against a fixed reference the solver marks a possible load event inside
`max(m, 2e−14 Vdd)` of the rail as `uncertain_crossing` to account for
quiet tails and roundoff. The sensitivity tape keeps the status. The
sizing table declines an ambiguous query because its empty entries
denote known missing events. Ask the scalar or replay solver for details.

## Reusing a gate trajectory

For one ideal PWL input with a single rail-to-rail transition, round the
physical cap `0.8 min(C/g)` down to a power of two in seconds. Then multiply
by the tolerance factor, apply maxstep and subdivide the ramp uniformly.
Rounding after applying rtol once produced identical 199-step runs for
three successively tighter tolerances on the six-stage example at Mp6.w=3u.
All three runs placed t50 above 1.16892894 ns. Refinement now exposes
the variation and converges to about 1.168928852 ns, below that limit.

For a fixed drive and stop, `stats.feed_ramps` gives the number of uniform
ramp intervals. `stats.feed_step` gives the subsequent step in seconds,
clipped to the remaining horizon, or zero if none was taken. These two
values can stay unchanged if maxstep already limits the computation or
rtol remains above 0.001. A change in atol alone can affect the quiet
tail without refining the switching edge. Reduce both maxstep and rtol
and check the grid before counting a run as independent refinement.

A child consumes all four parent RK stages, including the distinct midpoints.
Cache entries compare the actual ramp, rail, grid, step controls as embodied
in that grid, connectivity, effective transistor parameters and load. A
changed parent forces its descendants to recompute. Topological order
also allows independent siblings to survive a middle-stage edit.

The CLI retains four schedules per thread with up to 32,768 active RK
records each. A library caller can use [FeedCache](../../src/feed_tape.hpp)
to choose a memory budget. `feed_tape` captures the physical pin and
predecessor map plus accepted internal stages for sensitivity studies.
The time caps remain heuristics. The exact key protects against stale
values and does not certify the integration error.

### A terminal bound

After cutoff of the opposing channel, let d be distance to the target
rail and u the overdrive of the conducting channel. Overdrive can only
increase. In the triode region, I/d is at least βu/2. In saturation I/d
is at least βu²/(2Vdd). The latter lower bound thus applies throughout.
With β = KP W/L the remaining distance after time h is at most
`d exp(-h β u²/(2 Vdd C))` from the computed state. This justifies
substituting the final rail within the quiet margin. Remaining charge from
Vdd is C times the remaining rise or zero for a falling node.

A leaf can stop computing once this bound holds and all requested events
are resolved. If another query needs the intermediate waveform, the solver
keeps evaluating the same equations. The first certificate still sets the
final rail and total charge. [Regression tests](check.cpp) compare every
old result bit for bit after adding probes, changing order and limiting
cache space. The table solver checks each lane separately, including when
one output remains in transition at the end of the run.

### A ranking trap

On the six-stage example, change only Mn6 from 1034 to 1085 nm. Coarse
scalar RK4 makes both rising delay and energy look smaller. The references
with maxstep 0.2 ps, rtol 1e-6 and atol 1e-7 instead give approximately
124.74087 → 124.74473 ps and 98.97232 → 98.97740 fJ. Every point passes
the original absolute budgets. A shared replay grid gets the direction
right for this pair. Changes across a grid boundary can still swamp the
difference. For close decisions, explicitly set maxstep below the fastest
case's cap and refine the difference itself.
