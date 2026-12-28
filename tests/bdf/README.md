# Projected charge BDF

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
  per accepted step. Only the endpoints are Newton solves. Interpolation
  can miss an excursion or introduce overshoot. Adding current probes can
  change the grid because the predictor also checks those currents.
- Restart at every source corner. The arriving value wins an exact-time
  observation. When the passive slope network is unavailable, extrapolate
  the jump in the linearized equations over decreasing time scales.
  An unresolved limit or a nonlinear voltage jump fails the solve.
- For V/E/H integrals, remove the measured constraint and sum KCL over
  one side of its voltage-source tree. Integrate the conduction interpolant
  by three-point Gaussian quadrature and add the signed change in charge.
  Reevaluate nonlinear charge at interpolated window boundaries. For fixed
  storage, retain small state increments separately from the DC offset.
  The integral sampling count is the number of overlapping BDF steps.
- Delayed lines, latched switches, local races, specialized solver flags and
  transient sensitivities cannot select BDF. The usual device probe and
  initialization restrictions apply. No automatic method substitution.

## Automatic selection

After structural shortcuts, `method=auto` selects BDF for driven CMOS
with both polarities and capacitive storage (BSIM4, OSDI, explicit C,
Cgs or Cgd). Independent voltage or current drive includes PULSE, PWL
and SIN. The rule is independent of device count and model uniformity.
Buffers, dependent sources, smooth behavioral laws, junction diodes,
bipolar devices and package inductors can share the same trajectory.

SDIRK2 still handles explicit state release, delayed lines, switched or
time-dependent device laws, moving storage and specialized fallback
requests. A prebias clamp alone does not count as an independent drive.
With compact charge and a voltage drive, `rtol` below 1e−5 or `atol`
below 1e−8 V can make a corner step unresolvable. Automatic selection
retains SDIRK2 there. For compact circuits with windings, it also
compares `maxsteps × cbrt(rtol)` to `stop / maxstep`. A smaller left side
favors SDIRK2. This estimates the step margin for a BDF2 winding
refinement. Neither the estimate nor the method guarantees completion
within a given budget.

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
Other drive types may coexist. This keeps the motion resolvable above charge
roundoff. The same Newton, backward-error and local defect tests apply.
Pass `--bdf` to the retention test to exercise this case.

`--generic` bypasses the shortcuts. A transient sensitivity still uses
SDIRK2. To compare derivatives and values on the same trajectory, pin
`tran.method=sdirk2` for the value run.

Read `stats.dispatch` or use `--explain` for the selection reason on a
direct integration. Independent regions can use different methods.
An integration failure propagates to the caller. The selector never
restarts the solve with a different method. Neither selection nor a
small local defect guarantees a particular delay or energy error.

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

### Predicting quiet devices

The [compact tangent predictor](../transient/README.md#predicting-quiet-compact-devices)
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
ones, fit a cubic to the last four accepted terminal voltages on their
actual grid. For a single oscillatory mode, `v'' + b v' + w² v = 0`.
Differentiating gives another equation for the damping coefficient and
squared natural frequency. Require a peak voltage exceeding eight
times both the absolute tolerance and the estimated roundoff floor.
When two successive frequency estimates agree within 15%,
`|b| < 0.4 w` and `w h > 0.04`, return to BDF2. Renew the hold for
half a period while this persists, with a lower threshold of 0.001
radian per step during the hold. The order then grows with new history.
A source corner clears the estimate. Neither rejected trials nor dense
samples advance this test.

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
