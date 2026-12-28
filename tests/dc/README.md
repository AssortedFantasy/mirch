# DC operating points

Run `python3 tests/dc/check.py out/mirch` after building. The tests cover both
input rails on a 1,024-stage level-1 chain, a conflicting drive, a floating
drain, stiff resistors, and prescribed capacitor and inductor states.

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

Continuing through the fold is harder. Direct warm Newton stalled at
1.49 V on the ascending path in the first experiment. On a convergence
failure, try up to 32 implicit relaxation steps at the requested drive.
Each adds diagonal damping `G (x − anchor)` to the node balances.
Start from the preceding bias with G = 1 mS. Move the anchor to each
converged trial and reduce G by a factor of 0.6. A failed trial raises
G fourfold without changing the anchor. Every fourth accepted trial,
remove the damping completely and test the original Newton problem.
The example recovered 1.6645837371 V on q at 1.49 V drive. The added
damping only guides branch selection. It supplies no switching time,
stability or uniqueness evidence. Report an unresolved failure and the
preceding points if the physical solve still fails.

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
G, ordinary diodes and Level 1 MOS. A nonzero current drive also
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
sum of their absolute terminal currents and a floating voltage source
against its nonzero imposed offset, both to √ε relative (about 1.49e−8).
The tests include a 400 aA drive, a 100 aV offset on a 48 V rail and
a 100 aA signal between two opposing 1 A loads. Even binary128 cannot
resolve the same offset on a 10²² V rail. Mirch reports a failed solve.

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

An adaptive transient must still start at binary64 voltages. If the DC
solve needed refinement, the solver re-evaluates the rounded state at
time zero. Its KCL limit is `0.5 (0.001 atol + rtol Σ|I|)` in amperes
with no charge allowance. Each voltage equation must meet `atol`. The
10 pA test accepts startup at 1 µV but rejects it at 1 pV with
`E_RESIDUAL`. The original unshunted DC solve must pass its own checks
in both cases.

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
For measured DC only, try the highest known potential for such an nMOS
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
