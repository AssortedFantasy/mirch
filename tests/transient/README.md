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

Use a BSIM4 build for this example.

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
  [curvature comparison](../../docs/history/transient.md#quadratic-motion-in-a-feedback-path) can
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
  disturbance. In [Quecto's astable](../../docs/history/bdf.md#selection-experiments)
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

## Earlier experiments

[Case histories, failure analyses and replay commands](../../docs/history/transient.md)
