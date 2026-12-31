# Sensitivity case histories

> Historical evidence. Timings, solver choices and failures refer to the
> revisions tested. See the [current guide](../../bench/gradients/README.md) before replaying.

## Can two solves disprove a variance estimate?

Run from the checkout with `PYTHONPATH=python`. Each JSON row from
`sensitivity --stream --reuse` works the same way as a single reply.

```python
import json, subprocess
from mirch.mismatch import project

row = json.loads(subprocess.check_output([
    "out/mirch", "sensitivity", "--json", "--delvto",
    "tests/mi_device/mirror.mi", "--experiment", "match"]))
a, b = "dut.diode.delvto", "dut.copy.delvto"
spread = project(row, "source_current", "A",
                 sigma={a: .003, b: .003}, shared={"lot": {a: .01, b: .01}})
print(spread.sigma, spread.variance, spread.effects, spread.direction)
```

Give absolute standard deviations in SI units. Unlisted parameters stay
fixed. Each independent source contributes a column of physical changes
to B. A shared source can move several fields with either sign. The
signed effects are Bᵀ∇M and their squared norm gives first-order variance.
In the matched mirror the common shift cancels. Independent shifts give
0.63978 µA standard deviation. For near-cancellation of numerical compact
partials, verify the shared edit with a checked `--wrt` binding and fresh
solves. The projection uses the reported slopes as given.

`direction` gives field increments for the largest linear increase at
unit distance in standardized source coordinates. Add and subtract those
increments from the reported parameter values and solve both circuits.
Compare with the nominal measurement ± one projected standard deviation.
A flat response gives `None` and requires other finite tests. Agreement
in one direction cannot rule out curvature in another.

For a [SKY130 OTA](../../bench/pdk/SKYFAMILY.md) from a populated process cache,
try the two solves with `--direction-only`, or omit it to also check
all 256 equally likely assignments of independent ±3 mV threshold shifts.

```sh
python3 bench/pdk/ota.py --cache "$cache" --emit out/ota
python3 bench/gradients/mismatch.py out/ota/tt-dc.cir --metric voff --unit V --sigma .003
python3 bench/gradients/mismatch.py out/ota/tt-dc.cir --metric voff --unit V --sigma .003 --edit Vin.dc=.03
```

| Input and corner | Projected σ | Nonlinear σ | Largest individual prediction error |
| --- | ---: | ---: | ---: |
| 900 mV TT | 5.07225 mV | 5.07241 mV | 0.04355 mV |
| 900 mV SS | 5.11283 mV | 5.11302 mV | 0.04393 mV |
| 900 mV FF | 5.09439 mV | 5.09454 mV | 0.04920 mV |
| 30 mV TT | 0.41910 mV | 1.03942 mV | 3.30827 mV |

At 30 mV the nominal output sits just 0.201 mV above ground. Two
opposite edits change the offset by −0.185 and +0.992 mV, already
contradicting the symmetric prediction. These are illustrative two-point
distributions on the circuit built from `e989348` plus the threshold and
bin changes. All 256 assignments solved in each row. The check withholds
the nonlinear spread on a failed solve or missing event. Foundry
statistics, other variation sources and manufacturing yield remain open.

## Winding and amplifier checks

The [regression](../../tests/gradients/check.py) checks the primary
voltage just after launch with a resistively loaded secondary. With
zero initial current the secondary voltage vanishes, so the primary
sees L₁(1 − k²). At 10 mA peak, 10 kHz, L₁ = 1 mH and k = 0.8,
the predicted launch voltage is 0.226195 V and its derivative is
−1.00531 V per unit k. The DC sample gives zero for both. The check
also compares a later differential voltage with the loaded winding's
exponential transient and tests a three-amplifier gain derivative.
At `9b484b9` the independent current drive stopped with `E_SENSITIVITY`
and the amplifier with `E_TIME_RESOLUTION`. Replay with
`python3 tools/test.py cli/gradients`.

### Height of a smooth peak or trough

```sh
out/mirch sensitivity tests/gradients/ringing.cir --wrt Rloss.r --json
python3 tests/gradients/check.py out/mirch
```

For a unique interior `max` or `min`, the general solver seeds the
adjoint at the winning sample. JSON gives `extremum_at` and the
neighboring sample times in `extremum_bracket`, in seconds.
The result differentiates the sampled height on the accepted time grid.
At a smooth stationary extremum the time shift contributes zero in
the continuous limit. Refine the bracket to check this approximation.
A small height error can still hide a first-order slope error.

A window endpoint gives `extremum_on_window_boundary`. Ties, plateaus
and competing excursions within the solver tolerance can yield
`ambiguous_extremum`. A detected source corner or adjacent jump gives
`nonsmooth_extremum`. Insufficient resolution on either side yields
`unresolved_extremum`. The case is incomplete and other valid rows
retain their derivatives. These checks cannot exclude an unsampled peak.

The general transient solver also accepts `pp`. Both the trough and
crest must pass the same checks. The adjoint gives the trough weight
−1 and the crest +1. JSON reports their neighboring sample times as
`minimum_bracket` and `maximum_bracket`. Two periods of an ideal sine
give competing peaks. A loaded winding can have a decaying startup
transient that separates the winners even over two periods. On the
[100 kHz example](../../tests/gradients/check.py) the predicted swing
over 30 to 50 µs is 0.800100 V, proportional to k. Mirch gave 0.800096 V
and 1.000120 V per unit k at k = 0.8.

For the [1 V RLC step](../../tests/gradients/ringing.cir) with damping
ratio ζ = R√(C/L)/2, the first maximum is 1 + exp(−πζ/√(1−ζ²)) volts.
At 20 Ω, 1 µH and 1 nF this predicts 1.35091981 V and −20.41569 mV/Ω.
On the model build based on `47fcc29` the sample at 104.71980 ns gave
1.35091998 V and −20.41568 mV/Ω. The test also checks the next trough,
reversed probe polarity and a moving window.

The [mixed replay](../../tests/gradients/compact.py) checks four heights
after width and relaxed fin edits. With the original 0.5 ps step cap,
the small positive supply bounce's fin derivative differed by 1.38%
from fresh ±0.1% solves capped at 0.05 ps. Tightening the adjoint run
to 0.05 ps gave −6.743 µV/fin versus −6.750 µV/fin on those solves.

The finite difference itself needs refinement. A later SDIRK2 grid
gave −6.751 µV/fin from the 50 fs adjoint but −6.828 µV/fin from
fresh solves at the same cap. The two sampled peaks differ by only
27 nV on a 1.2 V rail. At +0.1% the winning sample moved from
118.411 ps to 118.386 ps as the cap fell from 50 fs to 12.5 fs.
The height changed by just 0.289 nV, enough to shift the difference
by over 1%. The 25 fs and 12.5 fs references gave −6.745 and
−6.755 µV/fin respectively.

A Linux AArch64 replay at `0d0c0a0` with implicit contraction disabled
showed the other half of this problem. The 50 fs adjoint gave −6.795
µV/fin at 118.412 ps. Fresh finite differences at **that time** gave
−6.790 and −6.791 µV/fin, but reselecting the peak on each trajectory
gave −6.775 and −6.754 µV/fin. The 12.5 fs adjoint gave −6.764 µV/fin.
The replay now checks the 50 fs sampled derivative against fixed-time
references and the 12.5 fs adjoint against independently reselected
extrema.

Refine time and perturbation separately. For a smooth peak, moving to
the nearest sample can change the height by order Δt². Dividing by
the perturbation h amplifies this error. In an x86-64 replay at
`a5df725`, ±0.1% edits with a 25 fs cap gave −6.725 µV/fin against
a −6.763 µV/fin adjoint. Widening the edit to ±0.4% on that grid
gave −6.760 µV/fin. Halving the cap to 12.5 fs gave −6.752 µV/fin,
then reducing the edit to ±0.1% gave −6.755 µV/fin. For every height,
the replay requires these three reference slopes and the corresponding
adjoint to agree pairwise to 0.5%.

### When does a ringing output finally settle?

```sh
out/mirch sensitivity tests/gradients/ringing.cir --wrt Rloss.r \
    --ask 'ready v(out) settled upper=1.2'
```

For `settled`, the general solver uses the final entry confirmed by the
[settling measurement](../../tests/settled/README.md). A rising entry
depends on the lower limit and a falling entry on the upper one.
For a checked edit that moves both thresholds, only the active threshold
contributes. The slope assumes that the same final crossing survives.

An entry at the start of the window has no interior bracket and gives
`settling_on_window_boundary`. Entry on a knot or an unresolved jump
can give `ambiguous_settling`. A missing or uncertain entry keeps the
forward status. In the RLC example an upper limit of 1.2 V gives a
final entry near 138.955 ns, after overshoot. At the analytic peak
the last excursion vanishes. The [test](../../tests/gradients/check.py)
requires `uncertain_settling` there and no derivative.

### Crossing slopes

A crossing time can look accurate while its derivative is far off. On a
smooth voltage edge, the interpolation error in time is second order in
the step size h. The relative error in the slope can reach h |y″/y′| / 2
to first order. Subtracting two arrival times can amplify these errors.

SDIRK2 checks its stage defect on steps bracketing a requested voltage
crossing. It uses this curvature estimate to target a relative slope
error of √rtol / 8, with a floor of 1/64 of the usual voltage tolerance
on the estimated midpoint error. Forward solves and sensitivities still
use the same straight line through the accepted endpoints. The extra test
skips tiny contacts and short restart steps that can contain jumps.
It cannot certify a derivative near tangency or detect a missed excursion.

For an [exact check](../../tests/gradients/check.py), a 1 V RC step
takes RC ln(3/2) to travel between 40% and 60% in either direction.
On the falling edge at `ed1f290`, the two arrival derivatives missed
by −0.37% and +0.27%, giving a 1.07% error in their difference. Retrying
curved brackets brought the elapsed-time derivative within 0.13%.
In the [mixed buffer](../../tests/mi_device/buffer.mi), the 400 mV
output rise occupied a 109 fs interval on the old grid. With local
refinement that interval shrank to 19 fs. The delay derivative for the
shared bulk width agreed with fresh ±0.1% edits to 0.061% at the default
relative tolerance and 0.009% at 10⁻⁷. The two checks answer different
questions. The RC solution tests absolute accuracy. The buffer replay
tests consistency under changes of the adaptive grid.

### Independent replay

[The mixed deck](../../tests/gradients/mixed.cir) combines a bulk MOS,
a FinFET and a charge-storing bipolar transistor. The shared inductive
supply and drain-to-base capacitor couple their histories. The six
measurements cover initial bias, a differential voltage, supply current,
windowed supply charge, final voltage and a crossing. In a
[model build](../models.md#build-the-example-once) with a trusted
CMG 111.2.1 library and [ngspice](../references.md), run

```sh
OSDI=out/models/bsimcmg.osdi
NGSPICE=out/references/bin/ngspice-47
out/models/bin/solver sensitivity tests/gradients/mixed.cir --osdi "$OSDI" --compact-geometry
out/models/bin/solver sensitivity tests/mi_device/buffer.mi --experiment switching \
    --osdi "$OSDI" --compact-geometry \
    --ask 'delay = elapsed(driver_fall, output_rise)' \
    --ask 'energy = delivered(fin, fin_charge)'
python3 tests/gradients/compact.py out/models/bin/solver "$OSDI" --ngspice "$NGSPICE" --report
```

The [replay](../../tests/gradients/compact.py) checks 48 AC slopes at
170 MHz against freshly biased Mirch and ngspice 47 KLU runs with
±0.01% edits. This includes four frequency derivatives, two BSIM4
dimensions, CMG length and relaxed fin count and seven passive fields. The AC variant adds
a 1 kΩ source resistor to move the FinFET source and drives the common
gate at a 550 mV bias. The simulators share compact model code.

The transient check compares 60 partials against independent ±0.1%
edits. In the model build based on `47fcc29` it took 1,816 accepted steps,
3,245 reverse factorizations and 14,679 right hand sides. The largest
relative discrepancy was 0.232% against fresh 0.1 ps Mirch solves and
0.0059% against 0.1 ps ngspice 47 KLU Gear.

In the earlier 54-partial comparison before adding fin count, the
forward solver accepted 2,109 steps. The reverse solve used 3,829
factorizations for 17,651 right hand sides. The largest relative
differences were below 0.151% against freshly
stepped Mirch runs with a 0.1 ps cap and 0.012% against ngspice 47 KLU
Gear at 0.1 ps. Changing the external step cap from 0.2 to 0.1 ps changed
a partial by up to 0.043%. An earlier ngspice trial with relative tolerance
10⁻⁸ and SPARSE stopped at the 100 ps ramp corner. The replay uses KLU,
10⁻⁶ and two step caps. These results test numerical agreement on one
synthetic circuit. The compact evaluators share model code.

A small effect can disappear under adaptive sample interpolation. For a
stress case change the inductor to 620 pH, the high gate level to 0.74 V,
the differential sample time to 258.25 ps and omit the edge request.
At a 0.5 ps cap one earlier grid gave about −1 nV per fractional inductor
change. Re-stepping at ±0.1% gave −11 µV per fractional change. The
interpolation error moved with the grid. Check small predictions under
step refinement before ranking edits.

## Timing the gradient script

Each fresh Python worker generates both decks, runs one process per polarity and reads all width derivatives for delay and charge. A separate controller includes worker startup through JSON consumption in the wall time. It alternates method order over five trials. The competing `--centered N` method perturbs every width by ±0.02%. Each of its N workers uses its own parsed circuit copy and a bounded trajectory cache to reuse all unaffected upstream gates. The benchmark includes output consumption, cache construction and all perturbations. The reference checks run outside the clock.

```sh
python3 bench/gradients/race.py --report out/grad-40.json
python3 bench/gradients/race.py --stages 1024 --jobs 16 32 --report out/grad-1024.json
python3 bench/gradients/race.py --stages 1024 --jobs 16 32 --step 4 --ref-workers 4 --report out/grad-1024-coarse.json
python3 bench/gradients/race.py --stages 2048 --jobs 16 32 --step 4 --ref-workers 6 --report out/grad-2048-coarse.json
```

Use eight seeded unit directions plus one common width direction to challenge cancellation on long chains. Compare normalized delay and energy projections against independent direct RK4 perturbations. The limit is 0.0001 plus 1% of the reference magnitude. A shift above 0.1 budget on tightening the reference step from 0.5 to 0.25 ps and the direction perturbation from 0.002 to 0.001 makes the result inconclusive. The harness also checks every component against the cached centered sweep. A coarse step that resolves timing can still lose a gradient. At 40 stages a 4 ps step limit missed the energy projection budget by 14.5% for both methods.

### Results

**For 4,096 widths, two trajectories gave all derivatives in 157 ms end to end, 20.2× faster than the parallel perturbation sweep.** The 80-width trial reached only 1.28× against the fastest parallel configuration. Process and Python startup dominate that small case. The 4,096-width trial retained 130,479 active intervals for one polarity and 130,478 for the other. A centered sweep requires 8,192 perturbed circuits per polarity, even though each replay can reuse an unchanged prefix.

| Widths | Step limit, ps | Adjoint median [range], ms | Fastest centered median [range], ms | Workers | Worst budget fraction | Peak child KiB, adjoint / centered |
| ---: | ---: | --- | --- | ---: | ---: | ---: |
| 80 | 2 | 31.56 [31.27–38.34] | 40.37 [36.27–49.97] | 16 | 0.338 | 18,176 / 18,176 |
| 2,048 | 2 | 111.47 [94.44–123.93] | 1,220.84 [1,171.36–1,457.31] | 32 | 0.138 | 19,200 / 291,840 |
| 2,048 | 4 | 82.10 [68.67–90.02] | 625.81 [580.03–812.19] | 32 | 0.713 | 18,944 / 175,872 |
| 4,096 | 4 | 156.85 [111.37–196.23] | 3,175.04 [2,742.12–4,151.02] | 32 | 0.714 | 21,456 / 349,648 |

All timed runs and reference refinements in the table passed. The 80-width sweep used 1, 8, 16 and 32 workers. The two larger sizes used 16 and 32. Peak child RSS includes inherited pages. The 4 ps request results in a shared 3.638 ps maximum tick after schedule quantization. The input ramp has its own endpoint-aligned subdivision. Results are specific to these circuits, workloads and controls.

These runs used the implementation in `1fadb11`, including the native solver at `c8eec72` and the bounded feed cache in `f3f861f`. Commit `26d6d9e` adds concurrency for the untimed verification. GCC 13.3, default Makefile flags, Python 3.12.3, warm filesystem caches and a shared Linux x86-64 Ryzen 9 7950X host. Each JSON report retains binary and deck hashes, exact per-run timings, high-water marks, objectives, width derivatives, projection checks and reference values.

The [analytic test](../../tests/gradients/buffered.cir) differentiates both stages of a buffered RC cascade. The two time-constant partials are 2 − 2 ln 2 and 2 ln 2 − 1. On this build both matched to better than 4e−9 despite four rejected steps. Tests also cover a loaded MOS stage starting at nonzero bias, RLC initial state, an equal-bias current mirror, fanout, parallel loads and a differential sample. Useful next tests include checkpointing on large coupled analog systems and independently controlling quadrature error near MOS cutoffs.
