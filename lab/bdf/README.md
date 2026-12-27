# A charge BDF experiment

Does a steep transition really need two nonlinear solves on every short
interval? On smooth segments of a path, one endpoint and a short history
should give a higher-order derivative. On a regenerating latch a few
nanovolts below the absolute tolerance can decide the result. Test both.

This is a separate research executable based on `bd828ca`. It leaves
Mirch's production SDIRK controller and command line unchanged.

## Reproduce

From the repository root, configure [model support](../../docs/models.md)
with `NGSOURCE` and `NGBUILD`. For the compact test follow the
[multiplier setup](../../bench/pdk/MULTIPLIER.md), including its trusted
TT model, `ASAP7`, `NGSPICE` (47 with KLU), and raw model cache `$work/models`.

```sh
make -j3 -f lab/bdf/Makefile out/mirch-models out/bdf
unset MIRCH_BDF_CONTROL
python3 lab/bdf/check.py out/bdf --ngspice "$NGSPICE"
run=$(mktemp -d)
for engine in mirch-models bdf; do
    python3 bench/pdk/multiplier.py tran --b 15 --asap7 "$ASAP7" \
        --mirch "out/$engine" --controls default --report "$run/$engine-dc.jsonl"
    python3 bench/pdk/multiplier.py tran --b 15 --asap7 "$ASAP7" \
        --mirch "out/$engine" --power-up --controls trial fine \
        --report "$run/$engine-ramp.jsonl"
done
python3 bench/pdk/multiplier.py tran --b 15 --asap7 "$ASAP7" --mirch out/bdf \
    --power-up --controls trial fine --ngspice "$NGSPICE" --cache "$work/models" \
    --report "$run/gear.jsonl"
jq -c 'select(.case.reply) | .case | [.control,.deck_sha256,.wall_s,
    (.reply.stats | .steps,.rejected,.newton,.solves,.factors,.scaled_residual)]' "$run"/*.jsonl
tail -1 "$run/gear.jsonl"
```

The analytic checks work without `--ngspice`. Add `--report` to
`check.py` for full precision. Use `out/bdf [--osdi module] input.cir`
for individual decks. Build the baseline in a separate checkout of
`bd828ca` when comparing to the historical counts below.

## What changed

* Solve `F + dQ/dt = 0` for a single endpoint with the existing device
  plans, bias initialization and sparse Newton solver. Differentiate a
  degree-k interpolant through the endpoint and k accepted samples.
  Compute the derivative in charge differences with fixed storage applied
  separately to voltage differences. Increase k from 1 to 5 as history
  fills, restarting after every source corner. Cap growth at 1.35×.
* Use a degree-k predictor through k+1 preceding samples. For a monomial
  of degree k+1, the leading predictor and integration errors have
  opposite signs. Estimate the local voltage error by dividing the
  correction by `1 + α Δt`, where α is the derivative weight of the new
  point and Δt its distance from the oldest predictor sample. This is an
  asymptotic estimate. Stiff modes and algebraic jumps can violate it.
  On startup, estimate the backward Euler versus trapezoid discrepancy
  from half the change in static current through the last Newton matrix.
* Force a correction even for tiny initial perturbations. For a transistor
  on a directed feedback path, also compare gate-drop defects with the
  increment over this step. With controlled currents, project through
  the static Jacobian before taking magnitudes. This protects a growing
  differential mode beside a large common ramp. Keep the production
  regeneration check. None of these tests bounds global error.
* Reevaluate physical F and Q after a correction. `scaled_residual` is
  the worst ratio at accepted endpoints, bounded by 1. Absolute
  residual floors are 0.001 × atol A on KCL rows and atol V on
  voltage constraints, with 1% of the combined tolerance in the
  primary test. The update test uses the opposite unit assignment. Require the
  update test too. The residual tests use explicit roundoff allowances
  and the tighter of the two budgets in `solve` on KCL rows. The
  `worst_backward_error` diagnostic comes from the linear solver.
* Evaluate the degree-k state interpolant at 16 subdivisions per accepted
  step for the existing measurement accumulator. Those intermediate
  points have no independent KCL checks. For fixed storage, branch charge uses sampled
  trapezoids. Compact models use the KCL integral below. Neither
  approach includes a separate global current error estimator.

## Measurements

Same 4×4 7→8 launch with B = 15, 432 CMG 107 devices and 1,962 unknowns.
Mirch and BDF deck hashes matched for each profile. Each pair below is
SDIRK / experimental BDF. Timings are individual end-to-end case wall
seconds with three logical CPUs allowed on a shared host. The baseline
and lab linked the same model-enabled core objects. Compare work first.
`newton` counts iterations including bias and rejected attempts. A
transient Newton pass evaluates the device plan once in each method.

| Initialization and controls | Accepted | Rejected | Newton | Factors | Wall s |
| --- | ---: | ---: | ---: | ---: | ---: |
| Power ramp, trial | 9121 / 1587 | 120 / 79 | 40401 / 3639 | 12679 / 1683 | 22.86 / 2.25 |
| Power ramp, fine | 19240 / 2387 | 181 / 105 | 83912 / 5254 | 25668 / 2508 | 39.28 / 3.20 |
| DC, default | 47935 / 1524 | 240 / 107 | 203099 / 3702 | 58613 / 2017 | 112.80 / 2.56 |

For the ramp, compare both methods of stepping against the same waveforms
in the [independent Gear replay](../../bench/pdk/multiplier_gear.py).
The table gives absolute differences from the 0.25 ps Gear grid. The
0.5 ps row gives reference sensitivity. Maximum child RSS across these
four runs was 25,256 KiB including the launcher.

| Method | Worst bit (fs) | Worst extremum (µV) | Worst sample (µV) | Supply charge (aC) |
| --- | ---: | ---: | ---: | ---: |
| BDF trial | 2.727 | 3.578 | 0.886 | 0.0882 |
| BDF fine | 3.192 | 2.761 | 0.335 | 0.0308 |
| Gear 0.5 ps | 8.744 | 9.871 | 1.047 | 0.0665 |

BDF's maximum scaled residual was 0.9773 for trial and 0.9978 for fine.
Timing did not improve monotonically with refinement. At equilibrium
start the only comparator was stock Mirch. The worst bit differed by
0.0761 fs and charge by 0.6264 aC. These observations support a work
reduction on one workload. They do not establish a general speed ratio.

## Where it breaks

A first degree-three prototype crossed the latch threshold 2.49 ps early
and missed common-mode final voltage difference by 2.66 mV. A predictor
accepted without correction could erase a tiny seed. Unchecked startup
put a 1 ps RC half-rise at 5.5 ps. The checks now cover both seed
polarities, exact balance, ramps from balance, skew and RC. The corrected half-rise is
0.69316 ps against ln(2) ps. The latch and common-mode errors in
crossing time are below 0.09 ps. Final common-mode differential error
is 83.9 µV, close to the 100 µV limit. On the independent three-stage
Miller ring, tenth rise differs by 7.17 fs and rail charge by 1.22 aC
from Gear at 20 fs. With both tolerances ten times smaller these
differences fall to 0.44 fs and 0.10 aC.

**A smaller compact circuit fails the trial controls.** Ramp the supply
and input of a loaded inverter together. Compare 50 samples and the peak
with a 0.0125 ps ngspice grid. This command exits nonzero by design
when the independent 1 µV budget is missed. It writes the evidence first.

```sh
python3 bench/pdk/inverter_start.py --mirch out/bdf --asap7 "$ASAP7" \
    --ngspice "$NGSPICE" --cache "$work/models" --report "$run/inverter.json"
```

Tied and separate drives gave identical results. Trial took 45 steps
and missed the 25 ps sample by 10.31 µV and the peak by 10.25 µV.
Fine took 68 steps and worst error fell to 0.509 µV. The two ngspice
grids differed by 0.0223 µV. Even requiring the entire voltage predictor
correction to fit the tolerance in a separate experiment left a 1.96 µV
trial error at 54 steps. The multiplier alone would have hidden this.

## Projected charge control

The inverter suggests also predicting charge. In an opt-in mode,
extrapolate Q independently from the accepted history. Multiply the
charge prediction error by α and solve through the last Newton matrix.
Bound the entire resulting voltage correction against the tolerance.
This adds a triangular solve on each attempt with enough history.
A proportional-integral controller damps step-size changes at full
order using the last two accepted errors. The original defect checks
still apply. `stats.control` records `local` or `projected`.

```sh
(
    export MIRCH_BDF_CONTROL=projected
    python3 lab/bdf/check.py out/bdf --ngspice "$NGSPICE"
    python3 bench/pdk/inverter_start.py --mirch out/bdf --asap7 "$ASAP7" \
        --ngspice "$NGSPICE" --cache "$work/models" --report "$run/projected.json"
    python3 bench/pdk/multiplier.py tran --b 15 --asap7 "$ASAP7" --mirch out/bdf \
        --power-up --controls trial fine --ngspice "$NGSPICE" --cache "$work/models" \
        --report "$run/projected.jsonl"
)
```

The inverter passed with worst errors 0.7734 µV in 61 trial steps
and 0.1166 µV in 77 fine steps. In isolation the projected test still
missed at 1.39 µV trial, and the PI controller alone missed at 4.46 µV.
This circuit motivated the change, so seek another independent test
before drawing broader conclusions. The ramp multiplier still met its
budgets with extra work. The trial required 6,228 linear solves versus
2,864 for local control. Both the analytic checks and ring passed.

| Projected control | Accepted | Rejected | Newton | Worst bit (fs) | Worst sample (µV) | Charge (aC) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Trial | 2400 | 19 | 4869 | 3.302 | 0.521 | 0.1059 |
| Fine | 3445 | 12 | 6937 | 3.333 | 0.335 | 0.0228 |

After fixing the controller, rerun the projected command with
`--width 3` in place of `--b 15` and a fresh report path. This holds
out a different topology from the same family, with 3→4 at B = 7.
Trial and fine passed against fresh Gear grids. Trial took 1,806 steps
with worst bit difference 1.87 fs, extremum 9.70 µV and charge 0.199 aC.
Fine took 2,678 steps with 1.90 fs, 9.60 µV and 0.151 aC.
Refining Gear moved a bit by 7.45 fs and charge by 0.530 aC.

## Corner charge and weak drive

Two failures in the first projected controller passed the endpoint
residual check. Replay
both controllers with `lab/bdf/check.py` above. Add `--asap7 "$ASAP7"`
to include the mixed-model capacitor loop.

* A 0.1 fA ramp between opposing 1 A sources vanished before KCL
  evaluation. The solver reported zero scaled residual, zero volts
  and a missing crossing. Reusing compensated current accumulation
  during every assembly recovers 99.99546 mV at 10 s and a 50 mV
  crossing at 0.6936473 s in a 1 s RC network.
* A 1 pF capacitor charged by a 1 V/ns ramp gave the right full
  integral but only −5 × 10⁻²⁴ C in the first 10 as. A source slope
  change jumps the ideal branch current. Restarting interpolation
  from the right limit recovers −10⁻²⁰ C in this window, below
  10⁻²⁷ C magnitude in the same interval after ramp stop, and below
  10⁻²⁴ C net over ten complete asymmetric pulses.

Even an unrelated CMG inverter disables the linear slope projection.
With a 1 ns ramp followed by a hold through 1 ms, this caused a spurious
−154.32 fC of leakage. A BSIM4 gate without any explicit C exposed
the same issue. Driving 0→1 V over 1 ns then holding through 1 ms
gave −3.769 fC instead of the −3.106 fC bias charge difference. An
immediate 1 ns return ramp left −0.643 fC instead of zero net charge.

When the projector is unavailable, both modes now integrate a grounded
voltage source through its KCL row. Remove the source contribution
from static F, then integrate the degree-k conduction interpolant by
three-point Gauss quadrature. Add the signed terminal charge change
including fixed capacitors. This telescopes over complete steps.
A clipped interval still uses interpolated charge at its boundaries.
Floating sources and multiple voltage constraints on the measured
terminal are unsupported in this mode.

Both controllers gave −3.105959958 fC, zero during the hold, and
zero net over the cycle. The mixed loop also passed. The tables above
use the corrected ramp charge. Before this change, errors were 0.1038
and 0.0390 aC for local trial and fine, 0.1103 and 0.0253 aC for
projected trial and fine. Newton counts and voltages were unchanged.

Change the other operand to `--b 9` for a different carry path (63→72).
On that 4×4 power ramp, projected trial took 1,725 steps and 3,494 Newton
iterations. Against the 0.25 ps Gear grid, worst bit time differed by
3.63 fs, extremum by 11.62 µV and charge by 0.312 aC. Fine took 2,562
steps and 5,160 iterations, with differences of 3.65 fs, 11.27 µV and
0.279 aC. Halving the Gear grid moved a bit by 12.37 fs. A smaller
observed difference here cannot establish sub-femtosecond accuracy.

## Scope

Only native transients with R, C, affine independent sources, G and MOS
devices are in scope. Measurements are primitive voltages and integrated
branch currents. The structural feedback graph omits paths solely via
capacitive coupling or reverse gate leakage, although the device stamps
retain these terms. BDF orders above two lack A-stability. The order
ramp has no stiffness detector. Event interpolation can hide excursions
or invent overshoot. A discontinuity in source slope can cause a jump in
branch current. Tighten the grid and compare independently before using
any of these observations for a design decision.
