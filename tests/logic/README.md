# When can I capture this bus?

A single transition of an 8 × 8 Wallace multiplier gives seven midpoint
arrivals on product bit 14. At 400 ps after launch that bit reads 1.327 V.
It is above the 0.9 V midpoint but below the 1.44 V high threshold.
The right answer depends on the question.

* The **last fall** through 0.9 V is at +623.570 ps.
* The **final low interval** below 0.36 V begins at +632.614 ps.
* With **20 ps setup and 20 ps hold**, bit 14 by itself permits sampling
  at +207.30…210.32, +325.15…353.88, +445.30…534.70 and +652.61…3170 ps.
* The **whole 16-bit product** permits only the last interval. A second
  corner with PMOS KP reduced by 5% pushes the opening to +669.745 ps.
  Requiring 5 mV additional voltage margin at both corners moves it
  to +669.868 ps. The limiting transition belongs to bit 14 at the
  weaker PMOS corner. The observation window sets the 3170 ps end.

These estimates use the synthetic [logic benchmark](../../bench/logic/README.md),
inputs (255,255) → (255,191), and a launch midpoint of 52.390 ns.
The separate RK4 reference placed the two full-word openings at +652.62
and +669.752 ps. The 5 mV allowance is a design choice. Model and numerical
uncertainty can exceed it. Refine before depending on a narrow aperture.

## Try it without predicting an edge count

The [C++ demonstration](wallace.cpp) asks for the product voltages, then
asks retrospective questions on their accepted arcs. Its input has **no**
measurement directives. Run from the project root with Bash.

```bash
make
PYTHONPATH=bench/logic python3 - <<'PY' >out/unranked.cir
from adder import case_id
c = case_id("mul8-shuffle")
print(*c.core(), f".tran to={c.stop}p init=given maxstep=1000p rtol=.01 atol=.0001",
      ".end", sep="\n")
PY
make out/logic-wallace
out/logic-wallace out/unranked.cir
```

The C++ interfaces under [src/logic](../../src/logic.cpp) are experimental.
They separate signal selection from the question asked of the signal.

* `capture` retains the raw cubic arcs for selected voltage nodes. Other
  nodes may still supply compressed drives to downstream gates.
* `Window::push` accepts consecutive spans online or after a run. Counts,
  first and last arrivals and the longest terminal interval of validity
  need constant memory. A callback can collect the entire pulse history.
  The arrival record separates the native solver span from the root
  bracket of its interpolant. Neither bounds physical timing error.
* `Window::suffix(hold)` asks when a non-strict predicate last became
  true and stayed true through the window end. It distinguishes an
  already-valid input, a measured entry, a short interval, a terminal
  violation and missing coverage.
* `Window::aperture(allowance)` checks the entire selected interval and
  reports the worst voltage and time. Equality within the allowance gives
  a boundary result. `combine` forms a weighted sum on the common refinement
  of two time grids, useful for moving thresholds such as Vout − 0.8 Vdd.
* `legal_samples` finds each **strictly** valid interval, shrinking it
  by setup on the left and hold on the right. A threshold touch splits
  the interval. `intersect` preserves the signal and corner responsible
  for each bound. Missing trace coverage is distinct from a fully observed
  waveform with no legal sample.

## Solver and timing checks

```bash
make out/mirch out/check-logic
out/check-logic
python3 tests/logic/check.py out/mirch
python3 tests/logic/race.py out/mirch
out/mirch --logic --race tx,ty tests/logic/race.cir
```

`stats.method = "logic-radau"` identifies this path. The ordinary
`--logic` request permits fallback. `--logic --race tx,ty` compares two
named crossings. If their gap fits within the sum of their local voltage
tolerances divided by their individual absolute slopes, the solver tightens
both upstream cones by 128× and reruns. Up to two such refinements are
allowed. The [regression](race.cir) offsets two six-stage paths until a
40 fF output trails a 10 fF output by about 1 fs. An earlier loose solve
reversed that ordering despite good individual times. This sensitivity
heuristic can miss ordering errors. Check important rankings against
successively tighter controls and a design-specific margin.

### Which crossing did we refine?

The [checked version](race.mi) adds `TX`, the input crossing, ahead of
`tx`, the corresponding output. Only the two outputs form a close race.

```sh
out/mirch --logic --race tx,ty tests/logic/race.mi
out/mirch --generic tests/logic/race.mi step.rtol=1e-9 step.maxstep=.25ps step.atol=.1nV
```

Subtract `tx` from `ty`. We measured +0.9893 fs with race refinement
and +0.9995 fs with the tighter general solve. Looking up `tx` as `TX`
instead gave −0.08156 fs for the output difference. That request refined
neither output. The choice of a name had reversed the apparent winner.

`--race` now follows the case-sensitive rules of a checked file and
ignores ASCII case in a native file. This applies separately to each
request in a mixed stream. Invalid names, repeated measurements and
non-crossing probes give `E_MEASURE` before any solve. A valid request
on a circuit outside the solver's scope can still fail with `E_RACE`.

### Electrical scope

* Level 1 NMOS and PMOS channels with signed threshold, W/L, KP,
  channel-length modulation, reversal and body bias. Cgs and Cgd must
  vanish. Grounded DC, PWL and PULSE voltage sources can drive gates.
  Fixed source and drain rails must be DC.
* Resistors, explicit grounded loads on every dynamic node and optional
  mutual capacitors. Use `init=given` with consistent capacitor voltages,
  or the ordinary DC operating-point solve. Explicitly initialize isolated
  stack nodes. Inconsistent or unsupported initial data requires fallback.
* Single-ended voltage samples, min/max and ordinal rise/fall queries,
  and signed source charge over arbitrary windows. Samples and extrema
  use cubic Hermite interpolation. Adjacent spans share endpoint values.
  The [arrival convention](../meter/README.md) counts a touch once on
  approach. Direction changes inside a cubic are considered.
* The more restrictive `logic_auto` predicate checks complementary stacks,
  common anchored bulks, in-rail inputs, interior crossing levels and
  feed-forward controls. Additional device families, mixed control and
  conduction within a group, and near-rail crossings fall outside that
  automatic subset.

### How the work is divided

Source/drain paths, resistors and mutual capacitors connect dynamic nodes
into groups. Insulated gates and body inputs transmit voltage in one
direction. Between groups the dependency graph must be acyclic. Each group
has at most eight dynamic nodes and 48 total local terminals. Inside a
group, the solver retains the physical channel equations and capacitor
matrix, including off-diagonal charge terms. Its two-stage Radau IIA
step is implicit, third order and L-stable. Factoring the stage Jacobian
by blocks leaves one small local linear solve per Newton correction.

Each group advances on its own grid. A local defect estimate controls
voltage and rail charge. Changing a charge window leaves the trajectory
unchanged, because a quadratic interpolant of the three stage currents
integrates directly over each clipped interval. The step limit counts
accepted **local** intervals across groups and race refinements.
`maxstep` limits numerical steps. The solver may traverse an exact
equilibrium or an enclosed quiet tail in one interval.

A constant drive with zero residual has a constant solution, including
any balanced DC current. For diagonal capacitance, a second test encloses
quiet nodes in boxes around common centres. Every link between different
centres must be off throughout the box and the external gate arc. Each
remaining channel moves charge from the higher to the lower potential.
At the box boundary these currents point inward or vanish. Moreover,
the sum of Cᵢ |vᵢ − centreᵢ| can only decrease, by at least the absolute
charge transferred to fixed rails. This bounds omitted tail charge from
the computed starting state. The box radius is at most 10⁻¹⁴ of the local
swing and 1% of the absolute and local tolerances.

Downstream drives can drop redundant breakpoints when the Bernstein
coefficients of the difference from each original cubic bound the
interpolation error. A replay key compares terminal-indexed dynamics,
initial states, drive identities and observation policies by exact
equality within one transient. These safeguards address local errors.
Long paths, tiny glitches, nearly tangent thresholds, coupling and
sensitive races can still amplify earlier integration errors.

## Reopen a circuit and change a load

A script can introduce new voltage and charge measurements after the first
solve and test an actual design edit in the same process.

```bash
out/mirch --logic --stream --reuse <<'DECK'
base tests/logic/race.cir
charge - --ask "q i(Vdd) integral"
larger - Cx6.c=11f
inspect - Cx6.c=11f --ask "sample v(x3) at=1170p"
DECK
python3 tests/logic/session.py out/mirch
```

The first run integrates twelve components. The charge request reuses
their accepted voltages and current histories. Changing the final load
recomputes that one inverter. Inspecting an intermediate node on the
edited path again takes zero integration steps. Each request applies
its edits to the original file snapshot. These four cases demonstrate
reuse only. Use explicit race refinement for the close timing question.

The session keeps one candidate per local group, with a 128 MiB retention
budget per worker thread. Each entry stores raw arcs for new measurements,
compressed arcs for downstream groups and the source-current stages for
arbitrary new integration windows. New measurements use the same routines
and accumulation order as a fresh solve. Before replay the solver rebuilds
the partition, verifies device equations, capacitance inverse, initial
state, step controls and every incoming drive identity. A changed input or
recomputed component receives a new identity. This invalidates all of its
actual downstream uses. An exact alias of the same compressed waveform
can still share a drive. The cache checks other candidate slots as well,
so enabling an equivalent producer earlier in the evaluation order can
reuse its twin. A record that cannot fit is abandoned while its solve
continues.

`logic_computed` and `logic_reused` count component solutions, including
sharing within a run. `steps` counts new intervals only. Cached intervals
still consume the original logical step allowance, so a previously warm
session cannot turn a cold resource-limit failure into success.
Operating-point initialization still runs when selected. A solver decline
or exception clears provisional history. The crossover depends on how
much of the circuit changes and how large the retained waveforms are.

## How much of the chip contributes?

On the multiplier above, probing only `v(p0)` at the end of window 16
requires two NAND components. Asking for total supply charge also requires
every group that can conduct current into that supply. Every retained
component in turn needs all its gate drivers. These dependencies are
traversed backwards in topological order. `logic_pruned` counts omitted
groups separately from replayed solutions. An added probe can reactivate
any previously skipped path.

Before pruning, the solver checks the **whole** circuit. This path requires
the static CMOS restrictions, `init=given`, positive explicit grounded
capacitance and a consistent voltage on every dynamic node, no mutual
capacitors, zero body-effect coefficient and bounded numerical scale.
Every clamp fixes one unique node voltage and its current follows from KCL.
These constraints uniquely determine startup. The MOS channel current
points inward at either rail face and is locally Lipschitz on the resulting
compact invariant voltage box. Every omitted group therefore has a unique
continuing solution. No unobserved gate path can feed the retained groups,
and no omitted channel can supply a requested branch current. Failed
eligibility checks disable this optimization. Time histories of retained
groups still cover the original complete transient.
