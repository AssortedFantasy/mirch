# DC operating points

Run `python3 tests/dc/check.py out/mirch` after building. The tests cover both
input rails on a 1,024-stage level-1 chain, a conflicting drive, a floating
drain, stiff resistors, and prescribed capacitor and inductor states.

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

## Small voltage drops on high rails

For a direct `.op` on R, C, L, independent sources, E, G, ordinary and
[thermal diodes](../ac/README.md#weak-returns-and-near-shorts),
[BSIM4](../../models/bsim4/README.md#evidence-and-failure-cases) and
[BSIM-CMG](../../models/osdi/README.md), `op-refined` reports a retry
with wider node voltages. The accumulator uses binary128 on compilers
with `__float128` and falls back to `long double` elsewhere. The
tightest regression cases require binary128. This
happens when a linear solve or a small Newton update still leaves excess
physical imbalance. The solver subtracts the nodes before rounding a drop
to binary64 for device evaluation and for the probe. Jacobians, branch
currents and linear solves stay in binary64. The original physical checks
still apply. A failed refinement remains a failed solve.

Request **`v(in,b)` directly**. In the 1,024 V regression a 4 fA load
through 2 Ω requires 8 fV. With a 64-bit significand the spacing just below
1,024 V is 55.51 aV. That gives 7.993606 fV and leaves 3.20 aA of
imbalance. Binary128 recovers 8 fV. Both voltages round to 1,024 V in JSON.
Subtracting those loses the entire drop and implies 4 fA imbalance.

The spacing calculation bounds rounding of this single known drop.
It gives no general forward-error guarantee. Residuals within tolerance
can pass without refinement. The `bias` command preserves the extra
voltage bits when re-evaluating each device. A temporary shunt stage can
also refine its initial guess. The next solve starts from the rounded
voltages. CMG receives source-relative electrical voltages. Explicit 107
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
