# Find which quiet node crossed first

```sh
python3 tests/disturb/bank.py out/bank --count 1024
out/mirch --disturb 0.6 --watch out/bank.watch out/bank.cir
out/mirch --disturb 0.6 --watch out/bank.watch out/bank.cir Cin.c=3f
```

Provide an absolute voltage threshold and a whitespace-separated list of
node names expected to stay on their initial side. Put `--disturb` first.
The example watches all 2,048 outputs of 1,024 unequal, coupled CMOS pairs.
A sample at the end of either run would miss the recovered pulse.
For a node falling from 1 V to 0.88 V, `initial_v` is 1, `extremum_v`
is 0.88 and `peak` is 0.12. Use 0.89 as `threshold_v` to detect a drop
of 110 mV. A threshold of 0.11 would register as `clear`.
For [checked experiments](../frontend/README.md#two-launches-one-observation),
specify a level with voltage units. Watch names preserve case. A terminal
alias and its underlying net count as one physical node. Use primitive
measurements for any additional observations. For example, a thermal
diode's junction rise `v(@Dhot[dt])` is measured in kelvin. Use an electrical
node in the watch list, which compares voltages.

- A `crossing` reports the earliest node, `time` in seconds, its largest
  excursion toward the opposite state over the whole run (`peak` in volts),
  `peak_time` and the first `return_time` if it returns. Exact ties use watch
  order. Peaks are relative to each node's initial voltage.
- A `clear` result reports the largest directed excursion among the watches.
  Overshoot away from the threshold cannot trigger a false logic change.
  An initial value equal to the threshold is an error. Failed solves and
  unstable classifications exit nonzero. Ordinary deck measurements retain
  their own statuses.
- `--no-cut` disables spatial approximation. `--generic` also disables the
  exact equilibrium reduction and uses the full implicit transient solver.
  Neither option is required for detection.

## What if a source current jumps?

[The mirror check](check.py) drives 1 pF at 1 V/ns. Its 1 mA capacitor
current ends at 1 ns. A mirror with gain −2 should then supply zero,
down from 2 mA. On `d381c6c`, watching the input and asking for the mirror
current at 1.000000001 ns gave about **1.997 mA** on the refined grid.
Both grids had connected the limits with a short ramp. Replay with
`python3 tests/disturb/check.py out/mirch`.

With a 1 kΩ resistor at the output, the [linear projection](../current/README.md)
now resolves the output rising to 2 V at time zero and returning at 1 ns.
Both the drive and the mirror read zero immediately after the return.

Adding a diode clamp puts the circuit outside that linear solve.
When the solver cannot resolve the jump, the current sample gets
`unresolved_jump` and a crossing through the gap gets `uncertain_crossing`.
An unrelated watch still reports its result. A watch on the jumping mirror
output itself stops with `E_UNRESOLVED`. For a known instantaneous jump,
a watch checks both limits at the same time, even at time zero.

## What lets us stop tracing a path?

[Equilibrium reduction](../../src/disturb_domain.cpp) starts at grounded
ideal voltage sources. A resistor-connected region can stay exactly fixed
when it has at least one conducting path to one common rail, all remaining
channels are off at that rail and all controlling voltages have been
established upstream. All static currents then vanish. An insulated gate
can drive a moving drain without receiving any current. Feedback capacitance
removes that shortcut. Propagate uncertainty in both directions across every
capacitor and forward through every gate. The remaining proven nodes
(`fixed_watches` for the monitored subset) contribute zero disturbance.
An unresolved gate cycle, conflicting pulls, unknown device dependency or
specified transient initial conditions cannot justify this reduction.
When a reduction changes node numbers, refresh compiled device connections
including private states and branch currents. Remap magnetic links by
device index too. An idle resistor ahead of a transformer used to shift
its coupling to the next winding and hide a 0.632 V excursion.
The ramped-capacitor case in
[check.py](check.py) catches a false crossing caused by a stale connection.
At 1 µs the load reaches 5/24 V. After another 1 µs it is still below 0.6 V.

[Spatial reduction](../../src/disturb_tail.cpp) can go further when even a
small capacitance connects the whole circuit. It applies to a narrower
family with prescribed sources, individually shunted nodes, grounded
capacitances, optional mutual capacitances and an acyclic graph of insulated
level 1 gates. Fixed `cgs` and `cgd` overlaps enter the same capacitance
matrix as explicit capacitors, including both directions of gate feedback.
Sources and bulks of the MOS devices must be tied to fixed
rails. It requires a proved DC anchor for each local node. No requested
ordinary measurement may depend on the reduction.

Let `D_i` be total capacitance at node i, `C_ij` its coupling to another
free node, and `A_i` the maximum absolute displacement from DC. A shunt's
current is monotone in drain potential. For a fixed gate it opposes any
displacement from its equilibrium. Integrate KCL from the last zero of
the displacement to a peak. A neighbor's net change is at most twice its
peak displacement. Thus, for a node without a moving input,

```text
A_i <= sum_j (2 C_ij / D_i) A_j
rho = max_i sum_j (2 C_ij / D_i)
```

At a driven node the shunt still opposes excursions outside the supply
range. Allow one full source range S to reach a rail, and another S for
capacitors tied to moving sources. If rho is below one, every node stays
within U = 2 S / (1 − rho) of its start. At distance d capacitive hops from
the drives this falls to U rho^d. Treat followers with mutual capacitance as
additional drives, and keep entire gate-connected families together. Cut a
link by fixing its remote end, preserving the local diagonal capacitance.

Why can a tiny disturbance outside the cut not grow on its way back?
Subtract the full and cut differential equations. The same last-zero
argument bounds the maximum voltage errors E, with an extra term for
gate errors. Over duration T the resulting nonnegative comparison matrix is

```text
B_ij = 2 C_ij / D_i + T sum_M |gm_M|_max / D_i
```

The sum includes devices at drain i controlled by gate j. The level 1
slope is bounded by beta times the maximum absolute drain-source voltage
times (1 + lambda times that voltage), including reversal. Capacitive
overshoot is included using U. Construct positive weights w at least one
in gate order and check **every** row of B w < w. A maximum of E_i / w_i
inside the retained network could then only be zero or smaller than the
maximum at the omitted boundary. Omitted pure followers obey the same
forward gate bound. This gives the reported `spatial_bound_volts` of
max(w) U rho^d for unweighted time.

Strong capacitive feedback can defeat this test. For finite simulation time,
try measuring the errors as `max_t 2^(-k t/T) |e(t)|`. Both endpoints of a
charge difference are still bounded by their maxima because the earlier
endpoint receives at most unit weight. The gate term instead accumulates over

```text
integral_0^t 2^(-k(t-s)/T) ds <= T / (k ln 2) < 1.5 T / k.
```

For positive integer k replace T in B by 1.5 T / k. Retry with increasing
k, then bisect the interval to reduce the cost. Accept only an independently
checked strict contraction. **Pay back the entire 2^k factor** in the
voltage bound and retain more distant nodes as required. The reported
`time_weight_exponent` is zero when ordinary time works. Increasing k can
make the required radius larger than the bank. If a check fails or the
event and peak cannot be separated within the bound, use the uncut network.
`bounded_watches` counts suppressed probes covered by this approximation.

A feedback capacitor at every site defeats the radius rule. Try a second
comparison using the same contraction and only actual changing inputs as
starting points. Let Z be maximum absolute displacement multiplied by
the time discount and divided by w. The same last-zero inequality holds
for displacements from DC as for errors between solutions. An input node
starts with Z at most U / w. Every other node satisfies

```text
Z_i <= r_i max_{j influencing i} Z_j
r_i = (B w)_i / w_i < 1.
```

A positive maximum must trace back to an input because a cycle would
strictly attenuate it. Process the largest remaining upper bound first,
propagating along both directions of each coupling capacitor and from gate
to drain. Once the frontier multiplied by max(w) and 2^k fits the budget,
all remaining nodes do too. As before, retain whole gate families and
check the error on the retained side with the same B. A slightly larger
k sometimes shrinks the retained set by reducing near-unit row gains.
The field `spatial_method` distinguishes `radius` and `paths`. In the
latter case `coupling_hops` counts capacitors on the limiting frontier path.

The spatial estimate applies to continuous model equations. **Time
integration, threshold interpolation and floating-point errors remain
separate.** A numerically refined all-clear is not a proof against
arbitrary intersample behavior.

## Resolving the remaining dynamics

[The explicit solver](../../src/disturb_flow.cpp) eliminates grounded ideal
voltage drives, factors the constant positive definite charge matrix once per
grid and advances the remaining resistor, capacitor and insulated MOS network
by embedded Bogacki–Shampine 3(2). Moving local supply rails are allowed. Source
corners terminate steps. Monitor embedded errors and Hermite midpoints. The
detector tightens relative tolerance to at most 1e−4 before refinement unless
`--generic` is requested. Compare at least two grids for numerical watches,
reducing both tolerances fourfold and limiting the new step to at most half
the prior maximum and 1/256 of the run. Near-threshold ambiguity, changed
winners or moving peaks prompt further refinement. A persistent disagreement
returns `E_UNRESOLVED`. Unsupported or unsuccessful explicit solves use SDIRK2.

A failed spatial cut or explicit solve gives the next attempt a fresh
`maxsteps` budget. Refinement grids within one attempt share that budget.
The reported work includes discarded attempts. In the Zepto Z2-06
[regression](check.py) a 10 fs pole delays both half-height crossings
by 10 fs on 1 ps ramps. At `d643c49` the explicit solver spent all 2,000
steps and SDIRK2 failed at time zero. The retry recovers 2.51 ps and
6.51 ps, while a 16-step limit still stops the implicit solve.

[Seven input lines](reversal.cir) exposed a false all-clear on two grids.
A transistor started conducting during the final 83 fs of a ramp as its
drain-source voltage vanished. All embedded stages saw zero current. The
solver now subdivides at gate-source and gate-drain threshold changes and
checks interior Hermite control points. Both paths recover the 69 nV pulse.
Run `python3 tests/disturb/check.py out/mirch` to replay this alongside a
finite-ramp analytic test, one-way gates, weak and strong feedback, a
moving supply and singular and malformed variants.

## How far the bound reaches

In build `471d6be` with the weighted reduction from `b215076` (GCC 13.3,
default Makefile), five fresh scripts per mode generated the full input and
watch list, ran the simulator, consumed the JSON and exited. The 1.2 V
fixture varies loads and widths, connects adjacent cells by 0.1 fF and
injects one 5 ps ramp through 6 fF. The line and mesh each have 2,052
unknowns and use the same integrator and tolerances in both modes.

| Layout | Retained unknowns | Spatial bound | Automatic median ms [range] | Uncut median ms [range] |
|---|---:|---:|---:|---:|
| 1 × 1,024 | 54 | 38.75 pV | 36.56 [35.78, 37.78] | 237.94 [237.12, 242.68] |
| 32 × 32 | 938 | 38.10 pV | 126.62 [125.66, 130.21] | 344.53 [343.86, 346.10] |

Both modes agreed at output precision on node, time, re-entry and peak.
For the line, a409 crossed at 84.4662 ps, peaked at 0.670580 V excursion
and returned at 99.1827 ps. This comparison isolates pruning. The same
time solver on both sides cannot establish absolute accuracy. On the uncut
line, signals hundreds of hops away entered subnormal range. Extended-
precision derivative retries reported 35,495 affected rows and worst raw
componentwise error 1. The allowance is restricted to rows scaled below
1e−300, at most half a binary64 subnormal quantum per derivative. Peak
child RSS reached 19,456 KiB in all four modes, including launcher effects.

```sh
python3 tests/disturb/scale.py out/mirch --repeat 5 --report out/line.json
python3 tests/disturb/scale.py out/mirch --repeat 5 --columns 32 --report out/mesh.json
```


A follow-up on build `a1a55b3` with `0204510` put a 1 aF feedback capacitor
from each receiver to the next primary. The radius rule retained the entire
line. The path rule bounded 1,968 of 2,048 watches at 38.11 pV and retained
84 of 2,052 unknowns. Five alternating fresh runs gave 49.00 ms [45.94,
64.43] versus 336.60 ms [331.88, 425.64] uncut. Both had peak child RSS
19,712 KiB. They agreed at output precision on a409 crossing at 84.4666 ps,
returning at 99.1717 ps and reaching a 0.670517 V excursion at 85 ps.

```sh
python3 tests/disturb/scale.py out/mirch --repeat 5 --feedback .001 --report out/paths.json
```
