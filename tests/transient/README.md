# Generic transient solver

Run the standalone checks from the repository root with a C++20 compiler.

```bash
make out/check-transient out/mirch
out/check-transient
python3 tests/transient/check.py out/mirch
```

The [charge BDF solver](../bdf/README.md) uses multistep history and can
be selected automatically for driven CMOS, power and analog circuits. Append
`tran.method=sdirk2` to force the general solver described below.

A point measurement of a grounded voltage source current or power
retains the ampere interpolation check on the requested bracket. Outside
those brackets the source can sum junction KCL through the series
contact and check conduction and charge separately. Continuous reductions
and feedback sensors still require interpolation on every step.
The reverse diode in `point_current` checks both quantities against
the differential junction capacitance and the known drive slope.

The solver advances terminal charge and flux from the last accepted state.
For `F + Q' = 0`, set `g = 1 − 1/√2`. A step of length h solves

- `F₁ + (Q₁ − Q₀)/(g h) = 0` at fraction g
- `F₂ + [Q₂ − Q₀ − (1−g)/g (Q₁ − Q₀)]/(g h) = 0` at the endpoint

Both stages have Jacobian `dF + dQ/(g h)`. Linear circuits use one stamp
for both solves in increments, allowing factor reuse. The solver stamps the
rounded endpoint again to check KCL against actual terminal currents. Nonlinear circuits
reevaluate the balances and require both a small residual and a small
Newton update. The endpoint evaluation supplies the next initial tangent.
The first two corrections in each stage can use the same factorization,
then each further correction uses a fresh Jacobian. Every attempted step
starts with the accepted state and its own step size on the diagonal.
Rejected trials cannot reach the meter. The regression
forces the first attempt to fail on RC and diode circuits, then replays
the successful retry in isolation and compares every unknown exactly.

## Capacitors on voltage drivers

An ideal voltage driver can have a precisely known voltage and a
difficult branch current. Each lost bit of a voltage increment can drive
a spurious current proportional to C/h. At `d643c49` cutting the step
could exhaust the clock on a buffered ramp and stall Newton on a sine
buffer. [The tests](check.py) check the tap against its single RC pole
and the buffer current against load current plus C times the imposed
slope. For linear SDIRK2 corrections the dependent voltage constraint
uses increments and the absolute KVL check remains in force. In BDF and
trap a chain of stateless behavioral laws driven by prescribed voltage
differences can itself prescribe a voltage. Its KCL sets branch current
and cannot regenerate the sensed voltage.

A sole grounded SIN voltage can supply a constant local reference at
its offset, including with phase and damping. Fixed capacitors can cross
that reference. Power uses the restored terminal voltage. The one-pole
SDIRK2 drive correction uses the known derivative even without feedback.
For 1 mV at 1 kHz on 1 MV through 1 Ω into 1 nF, the current supplied
at the first crest is 39.48 fA. The test checks both source orientations.

An unmeasured behavioral driver feeding a coupling capacitor has a
displacement current from stage charge differences. SDIRK2 checks
charge and conduction separately, retaining ampere interpolation for
sampled and sensed currents. Run
`python3 tests/transient/compact_feedback.py out/mirch-models` for a
100 MHz modulated gate with a 10 nF blocking capacitor. The RF crest is
analytic. The loaded mean comparison uses a refined BDF solve with the
same BSIM4 model and does not validate the device physics.

## Predicting the next trial

For a smooth arc expect the interpolation defect to scale with h². If
the last step had normalized error e and proposed growth g, compare
the next measured error against e g². Target 0.9 less this prediction
miss, retaining the original 0.85² target whenever it is larger. Reset
after retries, forced probes, discontinuities and held intervals. Each
new trial still has to satisfy every acceptance test.

In [the ramp test](check.py) a 1 mA/ns drive into 1 pF gives
`v = (t/ns)² / 2`. Its maximum chord error is `(h/ns)² / 8`. Covering
1 ns to 1 µV requires at least 354 steps. The predictor used 373 steps,
down from 416 with the fixed safety factor. On the 16 decks below it reduced
accepted steps by a median 8.1%. Total rejections rose from 2,401 to
2,500. This trades some interpolation margin for less work. In
`differential/reference.cir` the error in the 120 ns sample increased
from 6.44 nV to 8.64 nV within a 10 nV absolute budget.

```bash
for deck in tests/{transient,differential,diode,charge}/*.cir bench/unfamiliar/03*/*.cir; do
    grep -qi '^[.]tran ' "$deck" || continue
    out/mirch --generic --profile "$deck" tran.method=sdirk2
done
```

## Micro-ohm links between capacitive nodes

On a 1 V rail a single binary64 spacing across 1 µΩ is 222 pA. On
a quiet plateau the charging current can be smaller. For a DC start
with fixed storage, Mirch can solve a short resistor's current directly
between two capacitive nodes or from a supply to a capacitive node.
A supply link to a transistor terminal can carry a small conduction
or junction current even without an explicit capacitor there. The
same current representation applies to these links and to switches.
A switch uses its lower resistance for screening. The solver and
drop probes follow its actual latched resistance through each event.
A floating voltage source fixes only a difference. Its terminals can
still carry displacement current. A loop of strong contacts or ideal DC
constraints needs an independent loop balance and stays on the nodal path.

Estimate the current scale from eight times machine epsilon times
the largest independent voltage drive (at least 1 V), divided by R.
For differential transconductors, use the regenerative test's 64-epsilon
roundoff estimate on each of two high-side terminals. Compare with the
absolute current tolerance. This is a representation heuristic. It
cannot predict the peak of an active circuit. The resistor retains
its value. Both stages impose `ΔVp − ΔVn = R ΔI` and the solver checks
the absolute voltage constraint alongside endpoint KCL. The extra branch
appears in full traces. Read `i(Rwire)` or `v(p,n)` directly for this
contact, since subtracting two rounded trace columns can still give zero.
This path applies to ordinary and `--generic` sampled transients.
Stage-charge and sensitivity runs keep their original branch layout.

The [two-capacitor test](check.py) checks both orientations against the
two real poles. At revision `e989348` the 1 µΩ case failed KCL near
2.007 ns. At 10⁻¹⁶ Ω the 500 ps drop is about 9.18 × 10⁻²⁰ V.
The original [rounding refusal](../dc/README.md) still applies when a
contact cannot be represented in the chosen coordinates.

On `d643c49` the Zepto Z3-13 MOS1 and BJT supply links stalled near
5 pA residual current. At 100 V and 1 mΩ, one binary64 spacing is
14.2 pA. The [transistor test](check.py) checks charge balance over
10 ns and reverses each contact. For Zepto Z3-08 a 10 µΩ switch
feeding a [BSIM4 inverter](compact_feedback.py) stalled on the same
rounding floor. Run `python3 tests/transient/compact_feedback.py out/mirch-models`
after `make models`. The [switched RC test](../switch/check.py) independently
checks a finite charge transient one time constant after closure and
the voltage and leakage current after opening.

## Profile a transient

```sh
out/mirch run --generic --profile tests/transient/ring.cir
out/mirch --generic --profile examples/cell/chain.cir
python3 tools/test.py profile
```

Use the first command for a text summary and the second for JSON. With
`--profile`, choose a transient without transmission lines. The flag
implies `--generic`. Append `tran.method=bdf` or `tran.method=sdirk2` to
time a specific integrator.
A solved case reports four parts of `stats.seconds` in `stats.profile`.

- `initial_seconds` covers DC bias, given initial conditions or prebias.
- `device_seconds` and `device_evaluations` cover whole device plan calls
  including derivative assembly. A single call can stamp many devices.
- `linear_seconds` and `linear_calls` cover SDIRK stage solves or BDF
  Newton, defect and mixed slope solves, including factorization, reuse
  and checks inside the linear solver.
- `other_seconds` is the remainder, including input, model setup, step
  control, measurements and any trace writes. Output formatting and host
  work fall outside the case timer.

Device and linear counts include discarded trials. Initialization and
passive corner projections have separate work outside these counts. Timers
perturb small solves. Omit `--profile` when benchmarking throughput.

`accepted` and `rejected` count the test with the largest scaled error
per trial. Ties go to the first test. For BDF, `projected` includes the
state, projected charge, channel and feedback bounds. `current` denotes
a dominant current observation. For SDIRK2 the order is state interpolation,
differential drops, feedback, MOS body-effect kink, nonlinear KCL chord
and crossing slope. `zero` means no positive error. Crossing refinement
only enters the maximum on rejection. A dominant test on an accepted
step can coexist with a tighter source corner or maximum step.

The accepted counts sum to `stats.steps`. Add `newton_retries`,
`other_solve_retries` (device, linear or nonfinite failures) and
`probe_retries` (shorter step to a charge probe or [clipped window](../corner/README.md#clipped-windows))
to the rejected counts to recover
`stats.rejected`. A failed case keeps its ordinary diagnostic.

### Follow a rejected step

```sh
out/mirch --newton-log run --json tests/bdf_quality/coincident_write.cir \
    tran.method=bdf 2>out/trials.log
sed -n 's/^trial //p' out/trials.log | jq 'select(.reason=="E_NEWTON")'
```

Use a BSIM4 build for this example. It should now reach 3.16 ns without
a Newton failure. On `7cf6229` the shared-bulk access transistor stalled
when the wordline and bitline rose together. The first BDF failure had a
0.84 pA residual against a 0.14 pA Newton limit. By the last tick the
residual was 72 nA. The [junction correction](../../models/bsim4/README.md)
also works on the [one-transistor reduction](../../models/bsim4/recharge.cir).

`--newton-log` implies `--profile`. It streams one JSON object prefixed
with `trial ` to stderr for each rejection and the first accepted retry.
Other diagnostics can share stderr. Keep logs local if node names or
operating points are sensitive. Compare records with the same case and
accepted time `t` to see how the candidate `end` changed. Times are in
seconds. `ticks` counts representable advances from `t` to `end`.
`retry` starts at zero. A repeated endpoint can mean a storage retry.
`reason` gives the solver error, controlling defect test, event, or
`accepted`. The ordinary result on stdout determines success.

For an exhausted Newton iteration, `row` identifies the worst scaled
balance on the last check. Compare the absolute `residual` to both
`newton_limit` and any active `kcl_limit`. The former includes the
base `roundoff` term. `update` is the largest scaled correction across
all unknowns (limit 0.1). `stage` is 1 or 2 for SDIRK2 and 0 otherwise.
`accepted_x` and `trial_x` are the row's unknowns. The corresponding
`_q` fields are stored device charges before adding linear storage.
`differential` marks use of the charge Jacobian integral. `flow` is
the static term and `dynamic` includes storage, history and any stage
forcing. Electrical balance uses A for nodes and V for constraints.

## Predicting curvature on compact-model circuits

The initial tangent can miss a small but costly amount of nonlinear
current. For the last accepted increment d, save two KCL vectors

```
eF = G₀ d − (F₁ − F₀)    with the independent excitation held fixed
eQ = C₀ d − (Q₁ − Q₀)
```

Both differences are quadratic in time to leading order for smooth
motion. If r is the new step divided by the previous step, add
`r² (eF + eQ/(g h))` times g² to the first stage's initial right hand
side. The second stage starts from the first and needs only the
remaining factor 1 − g². If the tangent changes during the first stage,
discard the second prediction. Reevaluate the full compact laws and
correct every extrapolation at least once. Keep every ordinary test
on Newton updates, balances at the rounded state and interpolation.
The predictor can change Newton's trajectory and the accepted time grid.

Start this trial after a third correction would already cost a fresh
factorization. Restrict it to BSIM4 or OSDI transients with the ordinary
device plan, relative tolerance below 0.01, no algebraic projection and
no explicit time dependence in storage. Require 0.5 ≤ r ≤ 1.5 and the
previous maximum absolute node increment between the absolute tolerance
and 10 mV. Drop history after an excitation corner, a rejected step, a
step using differential charge or a small first correction on the first
stage. These cutoffs aim to save work. A charge law can change slope
over just [half a microvolt](../../bench/compiler_jit/README.md).
The [mixed-model regression](../../models/mixed/check.py) drives through
that boundary in both source orientations and compares integrated
stage charge with the difference of independently sampled gate charges.
See the [paired edit script](../../models/mixed/README.md#predicting-the-next-nonlinear-correction)
for costs and a case where prediction added work.

## Predicting quiet compact devices

The [connected multiplier](../../bench/pdk/MULTIPLIER.md) moves even its
quiet transistors by small amounts. A four-worker diagnostic run saw
exact hits on only 0.78% of CMG requests during the 4×4 trial. Can the
solver save model calls while keeping physical acceptance tests?

When the first SDIRK update is already too large for convergence,
the next correction can use a [local predictor](../../src/compact_team.hpp)
for BSIM4, CMG 107, CMG 111 and PSP103VA, including mixed worker teams.
[BDF](../bdf/README.md#predicting-quiet-devices) uses the same device code.
Start with physical current F, charge Q and derivatives G, C at bias x.
Keep tied pins distinct until assembly. Include every private unknown.

The ordinary tangent radius is `r = min(10 µV, sqrt(100 µV × atol))`.
A larger radius alone can erase the savings. On the ASAP7 8-bit
adder at standard controls, widening from 1 to 10 µV raised BDF
device evaluations from 5,418 to 6,436.

For a proposed displacement u parallel to the preceding displacement d,
write `u = t d`. The term `t² [F(x−d) − F(x) + G(x)d]` restores the
directional curvature omitted by the tangent, exactly for a quadratic.
The same construction applies to Q. Remember x, F and Q from the base
of the preceding predictor request, even if that request itself needed
the full law. Allow one physical verification between requests.
No previous Jacobian is stored.

Use the projection coefficient only for `0 < t ≤ 4`, with
`max|u| × max|u − t d| ≤ r²` to limit the missing mixed term.
For BSIM4 with private contacts, divide r by eight when history
is available. This reduces extra Newton passes on stiff networks.
The outer motion limit is `cbrt(25 mV × r²)` using the original r,
a nominal cubic remainder scale. Limit the preceding displacement
to twice that. These rules control work only. See the
[paired trials](../../models/bsim4/workers.md#directional-prediction).

SDIRK never checks convergence on a predicted stamp. The next iteration
always stamps physical F, Q, G and C, including when the computed update
is zero. Short-step differential charge and explicitly time-dependent storage
retain ordinary evaluations. BSIM4 also uses the full device law if the
intrinsic source and drain reverse, where dQ/dV can jump. A failed stamp
or a different G or C buffer on retry disables prediction. A prediction never
seeds another prediction or populates the exact module cache.
When nonzero, `stats.profile.osdi_predictions` and
`stats.profile.bsim_predictions` count individual predicted device stamps.
These counts are distinct from whole-plan calls and can include points
that would have hit the cache. The trajectory and grid
can change within the existing tests. They have no global error bound.

Use the [multiplier replay](../../bench/pdk/MULTIPLIER.md#replay) with
`--controls trial --emit "$run/decks"`, then add `--generic --profile`
to each emitted deck invocation. Compare against `e989348`. Change B
from 15 to 9, then use width 3 with the default operands. The
[plan test](../../models/osdi/plan_test.cpp) also checks physical stamps
bit for bit after a prediction, a stale-buffer retry and in-place writes.

Single paired runs on one allowed logical CPU, shared Linux x86-64,
include deck generation through JSON consumption. For 4×4 B=9 and 3×3
the runs used stdin and profiling. The B=15 runs used the benchmark
driver at different host loads. The measured times cannot establish
a general speedup. Peak child RSS including the launcher was 24 MiB.

| Trial | Wall s before → after | CPU s before → after | Steps | Rejected | Worst bit Δ fs | Max voltage Δ µV | Rail Δ aC |
|---|---|---|---|---|---:|---:|---:|
| 4×4 B=15 | 30.26 → 43.62 | 30.14 → 30.89 | 7,369 → 7,368 | 103 → 97 | 0.026 | 0.225 | 0.00029 |
| 4×4 B=9 | 23.07 → 16.33 | 22.86 → 16.27 | 3,904 → 3,904 | 98 → 93 | 0.007 | 0.264 | 0.00008 |
| 3×3 B=7 | 12.49 → 8.27 | 12.49 → 8.27 | 4,495 → 4,495 | 60 → 60 | 0.017 | 1.031 | 0.00217 |

A second 4×4 B=15 pair ran back to back with similar host load, in
reverse build order. Per-case wall time was 27.92 → 22.26 s and CPU
time was 27.92 → 22.26 s. Counts and measurements matched the first
pair exactly. Use per-case CPU deltas when the Python process inherits
prior child usage across an exec.

The electrical differences in the table are rounded up. In the last two rows
2,004,399 and 951,976 device stamps respectively used tangents. All
three final products and all three initial products matched integer
multiplication. The [inverter startup check](../../bench/pdk/inverter_start.py)
also passed against ngspice Gear at both caps.

## Source and storage increments

For a PWL or PULSE voltage source, both stages impose the change in
voltage from the slope on the complete source segment. Correcting an
absolute voltage rounded to the nearest double can perturb a capacitor
current by order `C ulp(V)/h`. Shrinking the step magnifies this effect.
The solver also checks KVL at the rounded state to catch accumulated
drift. The [opposing ramp test](check.py) drives two 200 pF capacitors
at ±1 V/ns and recovers a 1 pA rail leakage beneath two 0.2 A currents.
After a nonzero nonlinear endpoint predictor, perform another correction
to include channel currents first appearing beyond cutoff.

In a circuit with nonlinear terminal storage the ordinary device plan
keeps constant C, L and level 1 gate overlap charges separate. Compute
`Qnonlinear(x + dx) − Qnonlinear(x)` first, then add `C ΔV` and `−L ΔI`
from the same increments used by Newton. This avoids losing junction
charge changes when a large coupling capacitor shares the row. Both
stages retain the full Jacobian. The endpoint KCL check uses the same
charge increments and the meter's current interpolation allowance still
uses total terminal charge. Cancellation between two nonlinear devices
can still limit the attainable precision. Explicitly time-dependent
storage and the direct compiled path retain their full charge stamps.

## Floating differential amplifiers

A 100 nV signal can sit on a 48 V supply. Multiplying one ulp of that
supply by a gain of 10⁷ produces about 71 nV of apparent output motion.
On `0d0c0a0` the `high_side` ramp in [check.py](check.py) exhausted
time resolution at 1.00024 µs. The signal should cross 0.5 V at 2.234472 µs.

In linear SDIRK2 stages, a floating differential E or G control activates
a compensated sum for the accepted state. Include its low part in the
next static residual using the linear Jacobian. Iterated linear solves
carry a separate remainder for each trial. Direct solves can correct
cancellation in the voltage constraint itself with one backsolve through
the same factor. When an iterated endpoint has an algebraic KCL remainder
above roundoff, project those rows through the saved factor separately.
A correction to a storage row smaller than one ulp of a moving reference
could otherwise cancel a large voltage error on a weak return. Apply
the ordinary Newton update budget to that projection. Recheck compensated
KVL and the usual rounded endpoint current balance. The test moves the
supply between 0 and 400 V and exchanges the voltage amplifier for a
transconductor and load.

This correction excludes projected and nonlinear stages. Individual
samples still have double precision. Subtracting two plotted traces can
lose a small differential signal. Extreme transconductance can amplify
the input rounding enough to fail the endpoint current check.

## Series voltage sources and displacement current

A voltage offset or a zero-volt current sensor in series with a driver
carries the same current up to sign. For nonlinear storage the voltage
source error test and stage conduction check use the outer terminals
of each untapped chain of independent voltage sources. The two KCL
terms at an internal node must both belong to the chain. A third
connection stops the walk. Every branch retains its own KVL equation,
current, Newton checks and reported sign.

[The series test](../stage_charge/check.py) drives a 1 pF depletion
junction through a 100 mV offset and a reversed sensor. On `e989348`
it exhausted 1,000 steps 145 ps into the 2 ns ramp. With all voltages
[prescribed](../bdf/README.md#measuring-capacitance-on-a-voltage-ramp),
the ordinary run now takes 44 steps. Its integrated charge differs from
the analytic −188.194302 fC by 0.00072 fC and its midpoint current by
5.5 ppm. Stage quadrature retains the raw charge increments and recovers
that integral to 1 part in 10¹². Its midpoint current differs by about
0.013%. Check point samples independently under refinement.

## Static transistor bias

Both stages can make the same algebraic correction when they start
from a rounded DC solution. A last-bit difference in this correction
can push the stage ratio just outside the decay interval. The transistor
feedback test accepts equal increments within terminal roundoff on the
initial step for a transistor without intrinsic charge, provided both
fit inside the absolute tolerance. Applying this at later steps disrupted
the [injection-locked divider](../quetta/README.md) on orbit restart. The state, chord and KCL tests
still apply. The [static check](check.py) compares four parallel BJTs
with an area-scaled DC device, including a collector load and a periodic
drive on an unrelated node.

## DC bias and BSIM4 latch feedback

Run `python3 tests/transient/compact_feedback.py out/mirch-bsim4`.
The 4.8.3 fixtures enable both gate sections, the body network and the
drain/source contacts. For a DC-started feedback circuit with fixed
passives and constant drive, the same state solves both SDIRK stages.
The [bias check](../../src/bias_hold.hpp) verifies the rounded initial
residual and the drive on each initial segment. SDIRK still emits samples
at the requested step cap and every source corner. Once any drive changes
the shortcut is disabled for the rest of the run. Given states, prebias,
shooting and sensitivity replays retain their original stepping.

Fixed-bias NPN, PNP and diode junctions, including stored charge and
internal series resistance, are eligible in a compact MOS network.
Their current depends on bias and their charge stays constant until
the first drive moves. The same reasoning covers fixed windings,
JFETs, static charge and flux laws, controlled sources and stateless
voltage readouts. A behavioral source reading time rules out the
hold even if it only monitors a node. This eligibility is specific to the DC
hold. The trapezoidal current projection still requires its original
MOS and fixed RC topology.

On `f659a73` a 10 µA bias and a 1 ns delay before a supply ramp in a
PNP and BSIM4 reference let BDF take 10,000 steps in just 0.832 ps.
The [mixed bias check](compact_feedback.py) verifies the unchanged
gate voltage across a redundant knot and the −10 µA supply current.
It then checks the response after a 10 kΩ resistor drives each
junction at 18 mV/ns. For a fixed 0.5 pF junction, negligible leakage
and total series resistance R, the load current after time t on the
ramp is `C × slope × (1 − exp(−t / (R C)))`. With R = 10 kΩ,
the load voltage after 1 ns is 1.685768 mV. The test also covers an
extra 0.1 Ω inside the diode and a simple diode without depletion charge.

After a 1 ns hold a triangular 100 fA current pulse creates a differential
of about 66 pV at 1.005 ns. Interchanging the drive terminals reverses the
final bit. The 100 mV decision takes until about 3.675 ns with either
polarity, within 1 ps across 5 ps and 1 ps caps. This deterministic test
uses far less than an electron of integrated charge. It exercises numerical
regeneration and says nothing about mismatch or noise in a physical latch.

The feedback graph uses external connections. Its curvature test uses
the intrinsic gate-to-drain and gate-to-source drops because the channel
responds to those voltages. A correction across a series contact can
persist even as the step shrinks. For unobserved source currents, sum
the terminal and internal KCL rows when estimating the charge scale.
Series currents cancel and the charges behind the contacts remain.
Keep each row separate in Newton and the endpoint residual checks.
A 10 ps write to the synthetic 6T cell took 18,818 steps on `23a2f1d`
and 11,887 here. The differential crosses 100 mV at 123.104 ps with
both relative tolerances, 10⁻⁵ and 10⁻⁶.

An insulated gate charged through a resistor exposes a limit of grouping.
Two DC bias solves predict −1.907746 fC at the gate source, including
the midgate charge. An early trial recovered that integral but missed
the current 100 as into a ramp by 147 pA against the refined original
test. Sampled and sensed branch currents therefore retain their external
interpolation test. The regression checks agreement within 20 pA at
that point and 10⁻²⁰ C on the integral.

### Behavioral gate drivers

A grounded behavioral voltage source can also supply displacement
current through BSIM4 contacts. For an unmeasured and unsensed branch
SDIRK2 includes the charge behind those contacts in the local current
allowance. In fixed RC networks with BSIM4 and smooth behavioral voltage
sources, it estimates endpoint error on unobserved variables from
[successive stage defects](../../src/step_curvature.hpp). Both pins of
a voltage measurement retain their full interpolation tests. The
regeneration guard, static current chord tests and Newton equations
are unchanged. Current probes, lifted contact resistors, switches,
guarded laws and `ddt` exclude this endpoint estimate. An earlier
unrestricted trial missed a 100 µΩ contact drop by 0.021% at one
time constant in [the independent RC test](compact_feedback.py).

The same script drives a loaded gate and a 10 ns RC filter from an
ideal 10 MHz sine using `idt`. The filter starts at the sine offset,
so the response includes a decaying exponential. At 79 ns the exact
answer is 116.223356 mV. The run took 1,786 steps and gave
116.224112 mV. Tightening both tolerances tenfold gave 116.223373 mV.
A separate current query checks against the low-frequency gate charge
derivative plus the filter current.

Ronna case 15 reached one million steps at 1.744 µs on `afbe1b5`.
Including contact charge alone completed 3 µs in 333,690 steps.
With endpoint control it took 185,570 steps. At 2.9 µs the control
voltage was 394.984595 mV, changing by 1.1 nV on tenfold refinement.
For a separate ngspice 42 Gear check, replace the VCO correction
`4meg*idt(v(vctrl)-0.6)` by the voltage on a 1 F capacitor starting
at zero, driven with `4meg*(v(vctrl)-0.6)` A. At 10 ps maximum step
and `reltol=1e-6` this gave 394.984598 mV. Halving the filter
resistance gave 397.647143 mV in Mirch and 397.647146 mV in ngspice.
Both engines reset source and drain conductance to 1,000 S. These
comparisons check a transient sample and do not establish phase lock.

## Quiet algebraic feedback at startup

An algebraic control can still move by more than the feedback guard's
increment limit at a converged DC point. The first SDIRK stages then
make almost identical corrections regardless of step size. For nonlinear
transient bias with a moving G, E, F or H control, take one more Newton
correction before sampling t = 0. Repeat the DC residual and update
checks. Keep the previous converged bias if either fails. This leaves
given states, shunted solves and wide-voltage refinement alone.

[The regression](check.py) drives a Shockley diode and a parallel
1 µS dependent current source with their predicted combined current
at 550, 610 and 730 mV. There is no energy storage. On `e989348`,
the 550 mV case failed after 32 retries with scaled error 24 at time
zero. The corrected initial and final voltages agree with the predicted
bias to within 1 fV. This does not bound feedback error for an arbitrary
ill-conditioned circuit.

## A fast contact after a slope change

A 9 × 10⁻²² F capacitor from a 1 V/ns ramp to a grounded 10 kΩ load
gives a continuous response of 9 nV × (1 − exp(−t / 9 as)), starting
at the ramp corner. Both stage values approach the same 9 nV for long
steps. At 10 nV absolute tolerance their scaled interpolation error
stays near 1.31. On `e989348`, starting at 1 ns exhausted 32 retries
before reaching the contact timescale. After eight rejected trials
at a corner, cut the step at least fourfold on further error retries.
Keep the existing jump test, time resolution limit, and every acceptance
test. [The regression](check.py) checks both polarities and two absolute
tolerances. A resolved endpoint does not imply an exact peak. With
10 nV tolerance the coarse grid overshoots by about 1.7 nV.

Delay this ramp until 1 s and the next representable instant is
222 as away. The interpolation test still fails at that spacing.
Expect `E_TIME_RESOLUTION`. When subdivision runs out of retries or
timestamps, the diagnostic reports the dominant test, scaled error
and attempted step width. A state failure also names the unknown.

## Short supply links in compact circuits

Run `python3 tests/transient/contacts.py out/process/asap7-corners`
with the optional all-corner kit. A 100 µΩ rail link joins the same
two-branch KCL chain as its source. Account for the same displacement
charge throughout that chain, in either orientation. Any tap ends the
chain. Solve the CMG 107 internal contact-drop law on increments so a
sub-ulp change in an absolute terminal bias cannot inject a fictitious
current. Test the model's absolute residual on every candidate.

On `0d0c0a0` the eight-bit launch stalled one time ulp after repeated
step reductions at 20 ps. With the corrections the 7 mV input at
20.1 ps gives 1.43 aC returned to the supply and a 1.66 nV rail rise.
The regression compares both orientations with an ideal sensor. The
full 250 ps run gave a 138.51006 ps carry delay at both 2e-6 / 2e-9
and 1e-6 / 1e-9 relative / absolute controls. Agreement under refinement
tests the numerical trajectory. The kit still needs separate validation.

Add `--regeneration` to the contacts check for a 1 µV StrongARM
input in both orientations at 1e-7 / 1e-10 controls. A long sequence
of small increments can accumulate contact-drop drift. Include the
accepted residual in the incremental law. A private contact can also
pass Newton's subtraction estimate and still violate endpoint KCL.
Check that limit in the final stage while another correction or retry
is still possible. Recheck it independently at the rounded endpoint.
The 110 ps output difference was 67.3823 mV in magnitude and reversed
with the inputs. Hardware offset and noise remain separate model
questions.

A finite contact also has its own charging transient. For a sampled
current, power or drop across the contact, keep ordinary current
interpolation. A sampled current integral may use the terminal-charge
allowance, capped at one quarter of the feedback slope scale
(`0.2 sqrt(rtol)`) times local current. This is a step-selection
heuristic. It gives no global bound for a nearly cancelling integral.

The [independent RC test](compact_feedback.py) uses a 100 µΩ contact
and a 1 fF load. At one time constant into a falling 0.1 V/ps ramp,
the source current should be 100 µA × (1−exp(−1)). The ordinary
sample and the integral through 30 time constants agree with the
analytic values within 2 and 9 ppm respectively. Before distinguishing
a finite contact from an ideal source, the wire-current integral missed
by 18%. The test measures one signal per run so a different probe cannot
accidentally tighten the step size.

## Displacement current near a breakpoint

Two distinct knots can be just one representable time apart. Dividing a
rounded difference of nearly equal charges by the step width can lose
an entire displacement current. The same thing happens at time zero,
where a step can be many orders of magnitude longer than one clock tick
and still move the voltage by less than one unit in its last place.

For time-independent storage, test a differential estimate if
`h ≤ √ε t` or if `64 ε |Q| / (g h)` could reach the absolute current
allowance on any node. Use the accepted charge after separating fixed
storage where available. The screen decides when to try the estimate.
It cannot bound roundoff when several large charges cancel in the same row.

A compact model near zero bias can also subtract much larger internal
charges than its reported Q. When Newton stalls and every node moved
by at most √ε times the larger of its absolute bias and 1 V, retry
both stages once with the short-step charge checks enabled before
quartering h. This retry still requires both endpoint tangents, the
sampled-charge comparison below, convergence and rounded KCL. The
displacement test alone never authorizes a different charge increment.
For a circuit with feedback controls, also try this check on the first
error rejection at each accepted point. Rounding the charge change
to zero can look like excessive curvature on a quiescent gate.

Run `python3 tests/transient/quiet.py "$solver" "$design"` using the
[TT cell setup](../../examples/asap7/README.md). With both inputs held
high, a single 2 fF loaded AND2x2 on `6090cf5` failed at 1.48 ps with
`E_STEP`. The retry completes 50 ps in 206 accepted steps. Check all
four truth-table rows for rail agreement and less than 2 nV of drift.

On a TT ASAP7 RVT INVx1 with separate 50 ps ramps to 0.7 V on input
and supply and 2 fF grounded load, the first 100 accepted steps reached
1.55 × 10⁻²¹ s on `cbc5735`. The retry reaches 18.39 ps. The fixture
uses 25 °C, a 1 ps cap, rtol 5 × 10⁻⁵ and atol 10⁻⁷ V. Tying the
input directly to the supply preserves the electrical drive and lets
the original solver pass startup. With the change, both arrangements
give 3.88612 mV at 50 ps and agree within 0.12 nV.

- Connect rows and columns of the charge Jacobian, including structural
  zeros. Decide together for each connected component. An unrelated
  capacitor can still traverse its entire voltage range on a short step.
- Apply the charge Jacobian at both ends to the stage displacement and
  take the average. Screen each contributing change at
  `∛ε max(1, |x|)` in SI units, with an exception for
  [common-mode translation](#a-floating-die-between-coupled-windings).
  This reflects the cubic error of trapezoidal integration on smooth
  charge. For SDIRK2 the two directional derivatives must agree
  within the smaller of 1 ppm and `√(0.001 rtol)` times the
  sum of absolute terms.
- Compare the average with the sampled charge difference within 64 ε
  times the charge operand scale. Include individual BSIM4 and CMG 107
  terminal charges in this check to account for subtraction. CMG 107
  evaluates internal potentials on a thermal voltage scale even near
  zero terminal bias. For its rows include the sum of absolute device
  capacitances times kT/q as a charge scale estimate. This only selects
  quadrature. Newton and endpoint KCL checks still apply. The second stage uses the estimate
  only where the first qualified. Retain ordinary charge differences
  elsewhere. Smooth endpoints can still hide an interior kink. A
  [BSIM4 reversal](../../models/bsim4/README.md#at-a-sourcedrain-reversal)
  splits the integral at zero intrinsic drain-source voltage.

The [ramp current test](check.py) starts a bipolar base ramp from −0.2 V.
For a 1 fF depletion junction with a 0.75 V built-in voltage and exponent
½, the initial drive current is
`−1 fF × (0.2 V / 15 ps) / √(1 + 0.2/0.75)`, or −11.84698 µA.
A step of 2.585×10⁻²⁶ s from zero gave −23.35098 µA at `5691704`,
despite a successful solve. The regression moves the ramp to 125 ps,
varies the interval by a factor of 4,096 and adds a separate full-scale
ramp. Both prepared and compiled plans must recover the base current
within 10 fA. With every voltage [prescribed by the sources](../bdf/README.md#measuring-capacitance-on-a-voltage-ramp),
the initial −5 µA crossing now resolves at the exact ramp start.
See also [the BSIM4 gate current check](../../models/bsim4/README.md#short-ramps).

The [adjacent knot test](check.py) ends one double after a 25 ps pulse
corner. The collector voltage is unchanged to double precision, yet the
base current after the corner is about 140 nA through the depletion
capacitance. The test also checks a separate 1 V ramp spanning exactly
that last interval. Both timestamps reach the meter.

## Mixed storage and switching checks

The [common emitter](bjt-coupling.cir) and [synchronous buck](buck.cir)
both failed Newton at revision `ddd5f11`. The first amplifier ramp
exposed cancellation of absolute charges. The buck switched a floating
gate against a grounded ramp, magnifying the voltage rounding error in
the gate currents. At looser tolerance a newly conducting channel could
also escape the initial endpoint predictor.

```sh
python3 tests/transient/reference.py out/mirch /path/to/ngspice-47 --report
```

The [comparison](reference.py) requires complete, increasing ngspice
traces at two maximum steps. It includes both endpoints of the buck's
15–20 µs window. The reference uses Gear 2 with reltol=1e-5 on the
amplifier and trapezoidal integration with reltol=1e-6 on the buck.
At 500 ps maximum step, a separate trapezoidal amplifier trial aborted
near 0.37 ns. A partial trace cannot establish the peak.

| Observation | Mirch 9481722, rtol=1e-5 | ngspice 47, 250 ps | ngspice 47, 100 ps |
| --- | ---: | ---: | ---: |
| Amplifier peak (V) | 2.51331151 | 2.51330267 | 2.51330171 |
| Amplifier trough (V) | −4.72682510 | −4.72682498 | −4.72682517 |
| Buck final and peak (V) | 5.86841777 | 5.86841790 | 5.86841790 |
| Buck minimum (V) | 4.10141962 | 4.10141988 | 4.10141981 |
| Buck peak inductor current (A) | 4.79758903 | 4.79758874 | 4.79758873 |

ngspice 47 ignores model parameters `cgs` and `cgd` for level 1.
The comparison wires the four capacitors explicitly and sets the
additional MOS junction saturation current to 1e−30 A. Both simulators
keep the two freewheel diodes. The fixtures check specific observations.
The fine buck still takes 492,657 accepted steps. Tight control of
internal voltage-source currents can dominate this output-only query.

## Error controls and failure cases

For a smooth differential state, the difference between the internal
stage and the chord joining both endpoints is approximately
`(g² − g/2) h² x''`. Scale it to estimate the midpoint interpolation
error. The default absolute allowance is 10 nV for voltage and 10 pA
for current, plus the relative tolerance. Controller estimates guide
step selection. Verify critical results by refinement.

- A large DC offset can hide a differential response. Check the same
  interpolation defect across resistors, capacitors, declared MOS gate
  capacitances and requested differential voltages. Adding a new probe
  can change the accepted grid. The [high-side current monitor](../differential/README.md)
  shows why three different step counts once picked the wrong filter.
- A tiny regenerative perturbation can grow into a rail decision. For
  `x' = x/(1 ns)` from 1 nV, a single 20 ns implicit step can damp the
  seed to 0.39 nV. The true result is 0.485 V. Locate feedback paths
  through G/E controllers and MOS gates by strongly connected components,
  removing prescribed voltage rails. Check the curvature of each control
  voltage increment, including differences that a shared ramp can mask.
  A ramp with unequal slopes may hide growth even in the control
  increments. On linear storage rows in a G/E control path, additionally
  check the change in net device current, which vanishes on an affine
  ramp. For linear circuits and MOS controls, skip the stricter check
  on increments with a stage-to-end ratio between g and 1, consistent
  with a real decaying mode. Controls also retain recent differential
  motion, updated only on acceptance. Each increment is
  weighted by its absolute magnitude. For a step h and a motion-weighted
  mean step H, retain 1/(1 + h/(7H)) of previous motion before adding the
  new increment. This gives 7/8 retention at uniform step sizes and keeps
  recent motion visible through clusters of very short steps. This avoids
  forcing the step towards zero at every turning point. At a voltage ramp
  a quadratic onset can give a stage ratio of 2g². For same-direction
  accelerating motion, include the largest voltage-source excursion
  across one neighboring device. Cap this drive and history term at
  the absolute voltage tolerance. For transistor controls an additional
  [curvature comparison](#quadratic-motion-in-a-feedback-path) can
  distinguish smooth acceleration from a growing mode.
- For BSIM4 and BSIM-CMG feedback the control history uses the largest
  accepted change of gate-to-drain, gate-to-source and gate-to-body
  voltage among compact devices sharing that gate. Terminal charge can
  couple those differences even when one difference is barely moving.
  Common translation of all the terminals contributes zero. Apply the
  same `0.2 sqrt(rtol)` factor as for the trial displacement to this
  history, with a separate cap of 5% of the absolute voltage tolerance.
  Once a gate has accepted motion, also account for charge roundoff on
  the largest such local bias divided by the relative increment limit,
  subject to the same 5% cap. This keeps a nearly grounded differential
  from demanding resolution beyond a charged neighbor's precision.
  This is a local step-selection heuristic. The [mixed fabric](../../bench/unfamiliar/README.md)
  exercises the difference between an inactive gate and one driven
  through its other terminals. Tiny signals after a large local disturbance
  can still be masked. These checks cannot certify stability. See the
  [differential ramp and latch cases](../../bench/analog/README.md).
- A charge-storing bipolar base shares Qbe and Qbc. When both junctions
  store charge, track accepted motion of the other junction in the same
  device using the retention above. A nearly stationary Vbc can show
  large fractional curvature while Vbe moves. Apply the compact model's
  capped motion scale only to same-direction accelerating increments
  after both junctions have moved, with comparable step sizes and no
  intervening source corner. Keep each junction's own motion for all
  other tests. The [direct check](../transient_feedback/check.cpp) covers
  NPN and PNP controls, common translation, substrate motion and reversals.
  This local estimate can still mask a small growing component after a
  disturbance. In [Quecto's astable](../bdf/README.md#automatic-selection)
  the pinned SDIRK2 solve went from one million steps at 97.67 µs to
  169,530 steps for 200 µs. At `rtol=1e-7 atol=1e-10` the pinned method
  still exhausted one million steps near 149 µs.
- On DC-driven linear feedback with given ICs and one or two independent
  storage elements, a successful [modal decomposition](../../bench/analog/README.md)
  also permits a disagreement check during ordinary stepping. If a mode
  grows by at least one e-fold, compare every storage state on the first
  accepted step, after each further half e-fold of growth and at stop.
  The guard permits 16 absolute allowances plus 64 times the relative
  tolerance (clamped between 0.5% and 25%) of the summed modal magnitudes.
  A larger discrepancy returns `E_GROWTH` with the time, device and two
  estimates. This catches gross disagreement. The estimates share the
  input and parts of their matrix assembly, so agreement is no guarantee.
  The guard does not cover higher rank, near-coalescent poles, failed
  decompositions, time-dependent drive or nonlinear devices.
- Source scheduling lands on every PWL and PULSE corner. Algebraic
  currents can jump at a ramp endpoint. A short restart step can
  accept a jump when both internal and final values agree. A nonlinear
  charge law may also change slope on terminal reversal. Voltage-source
  current error then includes an allowance of one quarter of the relative
  tolerance times terminal charge divided by h. Check integrated charge
  and peak current separately. A pointwise current at a jump depends on
  the chosen side.
- An off transistor can become conducting at exactly zero drain voltage.
  All three sample currents may vanish while a large pulse lies between
  them. Check both endpoint tangents against the static balance chord.
  Also subdivide near the level 1 forward-body clipping kink. The
  [hidden pulse tests](../check.py) exercise these cases.
- The meter sees accepted points and interpolates linearly. Events close
  to a tangent peak or asymptotic limit can be ambiguous under refinement.
  Dense sampling and smaller tolerances help test a specific result.
  Arbitrary intersample pulses remain possible.

## Measuring current through a channel reversal

A [BSIM4 transistor](../../bench/pss/reversal.cir) driven through zero
drain bias can have continuous charge and two distinct one-sided charge
slopes. An unloaded grounded H meter multiplies that displacement current
by its gain. At `d7f7b20` a 1 kΩ meter made the SDIRK2 state test fail at
0.5 µs even at adjacent representable times.

The meter now inherits the controlling source's charge allowance at a
verified reversal and on the following step. It can also recover when
both stages agree on the new voltage after a verified small charge
increment. The amplified conduction error still has to meet the voltage
test. A loaded or feedback output keeps its ordinary voltage test.

With BSIM4, `python3 tests/transient/compact_feedback.py out/mirch`
compares signed voltage area and source charge to the same drive without
a meter at finer resolution. Try both a sine and a linear ramp. The
sine case took 2,081 steps and gave 4.405119 pC. Periodic shooting took
two iterations and gave 4.405120 µA mean current. Exactly at a reversal
the point current still depends on which side is sampled.

## A floating die between coupled windings

Run `python3 tests/transient/compact_feedback.py out/mirch` with BSIM4.
At the first input ramp in the [package example](../../bench/unfamiliar/04_package_pdn_prbs/pdn_damped_prbs.cir)
almost the entire die translates with its input. The 200 pF decoupler
only sees differential motion. For the first 100 fs the resistive changes
are small. Subtract the two coupled winding equations and integrate the
linear input ramp to estimate the source current as
`−V(t) t / [(1+k) L]`. With 2 mV, k = 0.4 and L = 1.5 nH this gives
−95.238 nA. The solver gives −95.234 nA. The regression reverses the
ramp and checks that the three external currents sum to zero.

- For large absolute motion, SDIRK can still use the short-step charge
  estimate when both charge Jacobians reject common translation. Require
  the row sums to vanish within roundoff, every incident terminal
  difference to move by at most ∛ε volts and the usual component-wide
  tangent and sampled-charge agreement.
- A controlled voltage source can transmit input common-mode roundoff to
  a nearly grounded feedback pair. Include that local scale up to 5% of
  the absolute tolerance. For controls directly sensing a winding,
  apply the guarded curvature comparison below to its voltage.

On `0d0c0a0` explicit SDIRK at `tran.rtol=2e-6 tran.atol=2e-9` failed
at 0.645 ns, before any data transition. For the full 30 ns damped
sequence, the winding curvature comparison reduced 1,283,723 steps
to 919,536. The two rail minima agreed within 0.3 nV. The
[trial predictor](#predicting-the-next-trial) reduced that to 827,675
steps. The low-ESR sequence used 899,884 steps. Replay both with

```bash
for deck in bench/unfamiliar/04*/*_prbs.cir; do
    out/mirch --generic --profile "$deck" tran.method=sdirk2 tran.rtol=2e-6 tran.atol=2e-9
done
```

## Quadratic motion in a feedback path

[Feedback](../../src/transient_feedback.hpp) identifies control paths
once per circuit. The integrator calls `check` on candidate steps and
`commit` only after acceptance. Run `python3 tools/test.py transient_feedback`
to exercise the [guard directly](../transient_feedback/check.cpp) with
synthetic stage increments. The checks cover sensed-current loops, local
forcing, rejected steps, source corners, the growing-mode alias below and
a sampled branch integral.

When a control voltage starts from rest under a current ramp, the
fractional change of its slope can be large even if SDIRK integrates
the state exactly. Let a and b be the stage and endpoint increments
of that voltage, D = a − g b, and r = h/h₀ with h₀ the preceding
accepted step. A quadratic response to an affine drive on a constant
capacitor gives the same D/h² on both steps.

Compare the two estimates using the same growing-mode scale as the
original increment check. For x′ = λx with z = λh and 0 < z < 1/g,
the SDIRK equations give

```
k = g/2 − g²
D = −k z² x/(1 − g z)²
|D/b| = k z/(1 − g² z)
1 − r² D₀/D = 1 − (1 − g z)²/(1 + (1 − 2g) z/r)
```

Both ratios increase on this interval. At the z where the first ratio
reaches 0.2 √rtol, use the second as the allowed fractional change in
D/h². An eligible control uses the smaller of the two normalized error
estimates. Every ordinary voltage, current, KCL, static tangent and
crossing test still applies. Use only accepted history, clear it at
source corners and restrict r to [1/5, 5].

The second ratio alone has an alias. At r = 1 and z = 1/g², SDIRK
returns to its initial state and D repeats despite exponential growth.
Subtract the affine displacement predicted by the last endpoint slope
v₀ from the first increment. The identity
`(1−g)(a − g h v₀) = −(1 − g z)D` gives opposite signs for
`a − g h v₀` and D below the pole. Keep the original
guard when this sign test fails or either difference is near roundoff.
The derivation covers one real mode with an optional affine drift.
It gives a step-selection heuristic for nonlinear storage and mixed
modes. Their combined curvature can conceal a growing component.

A branch current integral can reveal a different failure. For a
complete step, the trapezoidal mean seen by the sampled meter and
the SDIRK mean differ by (1−g)D, with D computed from branch-current
increments. A terminal-charge allowance may hide a large current
defect. For nonlinear storage, compare the two means on each step
overlapping a requested integral of an unprojected branch current.
Before admitting a larger step by the curvature comparison, require
agreement to the ordinary current tolerance. This check leaves the
reported quadrature unchanged. The explicit `--stage-charge` mode
already uses the stages. Neither comparison bounds accumulated error.

The [regression](check.py) charges a 1 pF capacitor with a ramp to
100 µA in 1 ns. A diode-connected MOS stays below threshold. The
predicted 50 mV endpoint and 500 ps crossing of 12.5 mV pass with
503 accepted steps, down from 1,270 on `cbc5735`. A second test
drives a balanced latch in both directions. Its differential response
also starts quadratically, then grows exponentially. Check both sides
of the current corner against the exact solution.

The [oscillator](ring.py) exercises sustained nonlinear feedback.
Run `python3 tests/transient/ring.py out/mirch "$NGSPICE" --report`
with ngspice 47. On the supplied deck the change reduced accepted
steps from 36,149 to 22,803 and retries from 685 to 340. Against
the 20 fs Gear reference, the tenth edge error increased from
2.40 to 2.88 fs and supply-charge error fell from 1.66 to 0.087 aC.
The refined Mirch grid gave 0.12 fs and 0.027 aC. The 100 fs Gear
grid differed from the 20 fs grid by 3.55 fs on that edge.

The powered-up ASAP7 4×4 multiplier exposed the integral error.
With A moving from 7 to 8 and B fixed at 15, curvature history alone
moved the trial-grid supply charge 5.048 aC from the
0.25 ps ngspice 47 Gear reference. This misses the 5 aC screen.
Checking the two means gave 4.362 aC on trial and 2.009 aC on fine.
The respective last-bit differences were 3.06 and 3.10 fs. Both
engines used the same CMG module. Replay with the TT process, RVT
schematics and raw model cache from the [cell example](../../examples/asap7/README.md).

```sh
python3 bench/pdk/multiplier.py tran --b 15 --power-up --controls trial fine \
    --mirch "$solver" --asap7 "$design" --ngspice "$NGSPICE" \
    --cache "$work/models" --report "$work/feedback.jsonl"
```

## Compact-model gate paths

```sh
out/mirch-bsim4 tests/transient/bsim.cir
```

The synthetic six-inverter chain uses intrinsic gate charge with DC
gate leakage disabled. A conservative reverse graph edge for every
intrinsic capacitance classified the whole chain as regenerative.
With quiet nodes near charge roundoff, the extra curvature test forced
14,979 steps and could drive other chains into a Newton failure as the
step approached one time ulp. Using the evaluator's actual gate-current
switches brought this test to 2,787 steps. The deck exercises a 6,000-step
budget. Unknown gate behavior retains the conservative graph edges.
All charge terms and the ordinary error controls remain active.

## Nonlinear startup check

The [startup monitor](../../src/regeneration.cpp) looks for a growing
coordinate in the initial Jacobian A of an explicit storage system.
It checks given-IC feedback circuits with 1–24 free nodes. The
[memory path](../../src/sram.cpp) counts physical nodes before folding
and maps the accepted states back to their original voltages.
Capacitor ICs and grounded DC supplies must determine all voltages.
Supported devices are R, G, piecewise affine current sources and level 1
MOS with optional channel-length modulation, zero body effect and no
gate capacitances. A Cholesky factor of the free capacitance matrix
handles coupling in both the tangent A = −C⁻¹J and the projection of
device currents onto C⁻ᵀw. The test uses no probes or device-pair matching.

Let x₀ be the initial voltage vector. Shifted power iteration supplies
a candidate left eigenvector w with unit 1-norm and a real rate λ large
enough for an e-fold within the run. Decline slow convergence and charge
the measured defect r = ‖wA − λw‖₁ to the allowance. Project the
individual device currents at x₀ using compensated summation to get
f(t). Source scheduling makes f affine between successive accepted times.
For u = w(x − x₀), while all voltage excursions are at most ρ,

```text
u′ = λ u + f(t) + η(t),    |η| ≤ r ρ + K ρ².
```

In all regions including reversal, each unmodulated MOS channel is the signed
difference of two squared positive overdrives, scaled by β/2. Each
overdrive moves by at most 2ρ. The derivative of max(v,0)²/2 is
1-Lipschitz, so one channel contributes at most 4βρ² in current
remainder. Scale by the terminal projection weights to accumulate K.
With channel-length modulation, multiply this bound by the initial
multiplier and include its slope in the tangent. The product of changes
and any drain reversal add at most β·L·(5(u+v) + 8ρ) to the channel's
quadratic coefficient, where L is the model's lambda and u, v are the
initial positive overdrives at the source and drain.

That bound alone misses a 1 aA differential kick superposed on two
equal 100 pA currents. Common motion increases the radius while the
nonlinear terms actually cancel in the differential equation. Within
the nearest overdrive sign change the unmodulated field is quadratic.
Accumulate its signed coefficients after projection and use their
absolute sum as a tighter K there. Recompute the projected tangent
with compensated extended precision to measure the eigenvector defect.
Regressions include common drive up to 1 µA and differential drive down
to 10⁻²² A. Outside that region the broader bound still applies.

Propagate the scalar forcing and allowance analytically between accepted
steps. Test the hypothesis that the interior excursion stayed within
twice the larger endpoint displacement from x₀ plus a roundoff floor.
A disagreement beyond the integrated allowance and numerical margins
raises `E_GROWTH`. A per-node absolute tolerance could hide the entire
growing difference. Cap that allowance at the larger of the roundoff
floor and one relative margin, in addition to the relative test. Either a
sample is inaccurate or a larger excursion may have gone unobserved.
The calculation is a diagnostic. It uses floating-point device data
and a conditional bound, monitors one real direction, and stops when
the accumulated allowance becomes uninformative. Agreement says little
about other directions, later instabilities or missed interior events.

In the [latch](../../bench/analog/latch.cir) at 0.5 V, start one side
2⁻⁵⁰ V higher and sample after 20 ns. With 0.2 pF between nodes, the
differential capacitance is 1.4 pF and the exact difference is 1.42137 nV.
With no coupling and lambda = 0.05 V⁻¹, the initial rate is 1.01875/ns
and the difference reaches 626.975 nV. Tests accept an answer within 1%
or a startup diagnostic and require successful balanced and larger-seed
controls. Replay with `python3 tests/transient/check.py out/mirch`.

[Startup tests](check.py) include complementary latches and even loops
of one-sided current-biased inverters. In the latter, alternating signed
displacements zᵢ from 0.5 V remain nonnegative within a 50 mV box.
A positive kick on the first node gives
`(∑zᵢ)′ ≥ 0.45×10⁹ ∑zᵢ + I/C`, so a 1 aA kick must leave the box by
130 ns. The unperturbed controls must remain centered. The longer
[stress sweep](../../bench/analog/README.md) exchanges node and device
ordering and compares DC and scheduled current drives.

## Repeated oscillation through Miller capacitance

[ring.cir](ring.cir) starts a three-inverter loop with a finite ramp.
The grounded loads differ, the input remains connected through 20 kΩ,
and both rails carry gate displacement current. The [reference check](ring.py)
expands the six pairs of gate capacitances into explicit capacitors for
ngspice 47. It compares rising edges 1, 5 and 10 and the 4 ns signed
supply integral. The two simulators share the Level 1 equations. Mirch
tightens both tolerances tenfold. The Gear reference uses 100 fs and
20 fs step caps and a separate crossing and quadrature calculation.

```sh
python3 tests/transient/ring.py out/mirch "$NGSPICE" --report
```

One alternating, five-process-pair run of
`out/mirch --generic tests/transient/ring.cir`, including process startup
and JSON consumption, gave the following results. The historical build
used the transient core at `91471db`. The revised build includes the
compiled device and linear plans, shared stage factors and adaptive
feedback check through `1b38bcb`, with the separate startup audit enabled.

| Core | Accepted steps | Newton solves | Factorizations | Median wall time | Edge 10 error vs 20 fs run |
|---|---:|---:|---:|---:|---:|
| Historical | 88,647 | 345,968 | 329,141 | 321 ms | 3.20 fs |
| Revised | 34,688 | 156,582 | 50,778 | 91.9 ms | 3.25 fs |

At tighter tolerances the revised tenth edge is within 0.17 fs of the
20 fs reference. The two Gear runs differ by 3.28 fs on that edge.
These are discrepancies at the specified controls. They do not provide
an absolute phase bound or a speed comparison with ngspice.

## Moving storage

In a native transient deck, a positive ramp can replace the usual
constant capacitance. Both `c0` and `c1` are in farads. `t0` defaults
to zero. The coefficient stays constant before `t0` and after `t1`.

```
V1 a 0 1
C1 a 0 c0=1p c1=2p t0=0 t1=1u
.tran to=2u
.measure mid i(V1) at=.5u
.measure charge i(V1) integral
```

The source current is −1 µA during the ramp. The source supplies 1 pC
and 1 pJ. Half the work increases stored electrical energy. The other
0.5 pJ goes to the mechanism changing the capacitance. Reverse the ramp
with `C1.c0=2p C1.c1=1p` to reverse the energy transfer. For
`init=given`, add `ic=1` here to impose a consistent initial voltage.
For `init=op`, the initial sample is the DC solution and the departing
limit includes the motion. A point exactly at a later corner also uses
the arriving limit. Integrals account for both sides.

Each SDIRK stage evaluates the whole `Q(x,t)` and its state Jacobian at
the stage time. A stage derivative is a weighted charge difference.
For a clamped capacitor with both C and V ramping, Q is quadratic.
The endpoint derivative estimate then has a first-order error of
`(1−g) h Q″/2`. Even the first small step of a smooth cosine C at 1 V
missed by 4.16 nA in the original 1 MHz test. The independent endpoint
KCL check still uses the raw stages. For output and interpolation control
the solver recovers instantaneous algebraic currents from
`C v′ + C′ v` and imposed source slopes. It also solves the dual
inductive cutset equations with `v = L i′ + L′ i`. The projection holds
the stored states fixed and uses the same graph as the corner solves.

Programmatic C and L devices can supply continuous PWL, PULSE or positive
TONE coefficients through `Device::source`. TONE motion caps the step at
1/32 of a period to limit aliasing. The native ramp uses the compiled
charge law. It supports ordinary transient simulation, DC bias, and
`c0` and `c1` sensitivity from `init=op` when no instantaneous output
projection is needed. AC cannot represent this time variation. When
other devices prevent the corner solve, the fallback requires one free
capacitor terminal or a path through R, C or V across the inductor. Otherwise it
returns `E_STORAGE`. Ordinary error estimates and crossing limitations
still apply.

The CLI checks cover the clamp, edited ramp, trace ticks, simultaneous
voltage and capacitance ramps, a series pair, inconsistent initial data
and a loaded RC response. With 200 kΩ and the example ramp, a 1 V step
held from DC gives `v(t) = 5/6 + (1+t/1µs)⁻⁶/6` during motion. A
deliberately oversized step forces retries. The test compares the
response, integrated source charge and both parameter derivatives
against the analytical solution. The C++ checks include a smooth clamp,
isolated-charge conservation, a current-clamped L ramp, and a shorted
inductor whose current halves when L doubles.

The same projection covers saturating coils. For
`Φ = L₀ Iₛ tanh(i/Iₛ)` it uses incremental inductance
`L₀ / cosh²(i/Iₛ)`. A 1 µH coil with a 100 mA saturation scale and
1 Ω winding resistance, driven 0 → 200 mA → −200 mA, previously exhausted
a million steps. With the projection, the 300 ns regression checks both
ramp directions, the arriving voltage at the reversal, and the integral
`ΔΦ + R ∫i dt`.

## Clocked charge transfer with a behavioral voltage driver

Yocto 06 on `9b484b9` failed SDIRK2 at the first falling clock edge
on i(Bcmp). A behavioral voltage driver tied directly to a BSIM4 terminal
supplies both channel current and displacement current. Like an ideal
voltage source it can have different one-sided derivatives. For an
unobserved, unsensed branch, check the delivered charge together with
the conduction defect. A measured branch keeps its original test.

In BDF and trap the feedback check was tracking current in a grounded
inverting VCVS with a capacitor between its input and output. Computing
that current differentiates compact device charge noise. A smaller
step makes the error larger. When both terminals are feedback controls
in a compact circuit, check the predictor error of the actual capacitor
voltage. With gain −A its magnitude is (1 + A) times the input magnitude.
Both voltages still receive state, charge and Newton checks. Current
controls retain their separate tests.

Run `python3 tests/transient/compact_feedback.py out/mirch-models`.
In `sample_transfer` the 1 pF sample falls from 0.287017 V to 0.275643 V
at clock release. Compare against ngspice-47 at 450 and 480 ns and
−0.0995123 V at the amplifier output at 800 ns. The reference used
`.tran 100p 1u`, `.options reltol=1e-6 abstol=1e-13 vntol=1e-9` and
`.nodeset v(sense)=0 v(out)=0 v(bucket)=0 v(drive)=0`. The test also
checks the gain and the nonlinear voltage law at the same timestamp.

The original 30 µs circuit averages +0.5 V from 10 to 30 µs in all
three methods. The comparator and integrator both invert, so positive
feedback can sustain saturation. The operating point matters. Mirch
starts the integrator at +0.785 mV. With a zero nodeset on the internal
nodes, ngspice-47 finds the same initial branch and mean. Without that
hint it starts at +390 V and reports −0.5 V. The ideal amplifier has
no supply rails. Agreement on one branch does not establish a unique
operating point or functioning delta-sigma conversion.

### Sharp comparator into a CMOS gate

In Yocto V8-14 on `9cc8025`, SDIRK2 reached a 6.62 × 10⁻²⁴ s step
near 30.000169 ns. The comparator's KVL residual was only 0.14 fV but
the Newton updates of two source currents still exceeded tolerance.
The common gate's net charge approached zero while both devices
retained capacitance. Fix the first inverter's gate at 1.06078903371 V
and drain at 1.40128892631 V. The DC terminal charges are −1.612289 fC
and +1.612304 fC. Scaling the displacement defect on their sum alone
forced ever smaller steps.

For an unsensed, unmeasured grounded behavioral driver connected to
an intrinsic BSIM4 terminal, SDIRK2 also estimates a charge tolerance
from the sum of `|∂Qᵢ/∂Vⱼ| (atol + rtol |Vᵢ − Vⱼ|)` over other nodes.
This reuses the bipolar base test. Conduction, node voltages, Newton
updates and KCL keep their own checks.

Run `python3 tests/transient/compact_feedback.py out/mirch-models`.
The output-only case takes 10,342 steps. Both output crossings agree
within 0.2 fs with BDF at `rtol=1e-6 atol=1e-9`, which shares the
device model. The separate comparator probes check the 10–90% edge
against `2 atanh(0.8) × 10 µV / (60 MV/s)`, or 366.204 fs. Adding
these probes alone changed the grid enough to hide the original failure.

### A capacitance jump on a voltage ramp

Run `python3 tests/transient/compact_feedback.py out/mirch-models`.
On `d643c49` the Zepto Z4-04 NMOS sweep stalled at 16.670032286473 ps
with SDIRK2 and trap. All voltages follow independent sources. The
BSIM4.8.3 `capmod=0` gate charge is −0.583301394 fC on both sides of
the threshold at adjacent binary64 gate voltages, but its slope changes
from 2.377415 to 2.740856 fF. At 10 GV/s the gate source therefore jumps
from −23.77415 to −27.40856 µA. No smooth interpolation can resolve it.

For prescribed voltages, compare each BSIM4 terminal charge and its
directional derivative across adjacent timestamps. Require voltage and
charge motion at roundoff scale. Project the incoming displacement
using the previous tangent and the endpoint conduction, then publish
the outgoing projection at the same time. Both SDIRK stages still solve
the original charge equations. BDF and trap restart the polynomial and
limit the current predictor discount on prescribed sweeps to that of
uniform BDF5. A long extrapolation stencil could otherwise hide the jump.
The 90 ps supply readings are −892.729 µA with SDIRK2 and −892.730 µA
with trap and BDF. The test compares both ramp directions with differences
of static gate and drain charge, independent of transient integration.
With the body at −0.2 V the charge gap is about −19.3 zC. This requires
a separate [discontinuity check](../../models/bsim4/README.md).
The one-sided projection does not model impulses or solve free-node
storage through a discontinuity.

### A floating drain behind a BSIM4 contact

In the same script, `sine_contacts` drives a 33.4945 MHz gate with
`rdsmod=1` (Zepto Z1-19b). On `d643c49`, the 50,000th SDIRK2 step reached
98.36 ns of 100 ns. A network of BSIM4 contacts, fixed RC elements and
independent DC and sine drives can use the existing guarded estimate
of local endpoint error for unobserved voltages. Both terminals of a
voltage query retain their interpolation tests. Current and power queries
disable the estimate. The unmeasured case took 12,335 steps with 7,991
rejections. Sampling the drain took 36,155 steps and gave −0.587893 V
at 17 ns and +17.6393 µV at 67 ns. The test checks both against BDF
at 100 times tighter tolerances. Both methods share the device evaluator.
