# Which dimensions change delay and supply energy?

Use `mirch sensitivity` with [checked experiments](../../docs/language.md)
or [SPICE-style decks](../../docs/native.md). A terminal run estimates the
local change from increasing a single physical field by 1%, listing up to
three of the largest effects per answer. `--json` returns all partials in
SI units. For example, `results.t50.derivatives["Mn1.w"]` is in seconds
per metre. Multiply by `parameters["Mn1.w"]` for the change per fractional
width change. Timing differences and delivered energy inherit the statuses
and derivatives of the named observations they use. For a checked design,
`--wrt NAME` follows a single named override through all its uses.

```sh
make -j8
out/mirch sensitivity examples/filter.mi --experiment charge
out/mirch sensitivity tests/gradients/buffered.cir --json
out/mirch sensitivity examples/cell/mirror.cir Vcopy.dc=-10m
out/mirch sensitivity --feed examples/cell/chain.cir C6.c=40f --explain
python3 tools/test.py gradients
```

The [comparison driver](main.cpp) adds `--centered WORKERS` to run the
independent finite-difference benchmark and `--widths` to filter output.
Build it separately with `make -j8 out/sensitivity`.

## Does swapping the drive and probe change the answer?

```sh
python3 bench/gradients/reciprocal.py --show
python3 bench/gradients/reciprocal.py --show --networks 799
```

Connect a parallel RC between A and B and return B to ground through
a large resistor. Inject 1 A from ground to A and measure V(A,B).
Now inject 1 A from B to A and measure V(A). Both voltages should be
`Z = R / (1 + jωRC)`, with slope `dZ/dR = (Z/R)²`. In the second
experiment the return carries zero current. Losing that constraint
can give the right differential voltage and the wrong voltage to ground.

The script runs 120 generic AC cases, each at three resistance settings.
It reverses drive polarity and branch order and varies the return from
10¹⁰ to 10³⁰ times the link resistance. The slope is a centered difference
of independent forward solves. This checks a prerequisite for a transpose
solve without depending on a sensitivity implementation.

The second command adds 200 seeded RC networks in two declaration orders.
An internal 1 A source can move current around the network. Only the
second source injects net current, 10⁻¹² to 10⁻³⁰ A. One resistive path
to ground must carry all of it, placing the return node at 1 V. This
checks a different failure from losing a small differential drop.
Summing independently rounded current residuals during refinement once
amplified roundoff into a return voltage above 10¹¹ V on seed 799.
Seeds 799, 17, 811 and 4127 now pass all 1,600 checks with worst
absolute error 2.23 × 10⁻¹⁶ V or less. The check concerns the return,
leaving other node voltages and the [bridge null](../ac/null.md) open.

## Can a zero signal have a large slope?

```sh
python3 bench/gradients/thermal_zero.py
python3 bench/gradients/thermal_zero.py --deck 0 | out/mirch run -
```

At balance a diode between two equal resistors carries no DC current.
Its AC temperature rise is zero, yet the slope with respect to R1
is **−9.71677 + 6.14096j K/Ω** at 1 kHz. Both terms in
the derivative of power, I + V dI/dV, vanish at zero bias. On
differentiating again each contributes the same conductance.

The [check](thermal_zero.py) chooses three DC biases analytically,
including reverse and forward conduction. It differentiates the two
small-signal equations by hand, then compares against ordinary AC
solves with two sizes of centered resistance edits. The synthetic
diode has temperature-independent saturation current to keep the
operating points explicit.

## Which parameter would you edit?

```sh
out/mirch sensitivity examples/filter.mi --experiment charge --wrt dut.c
out/mirch sensitivity examples/filter.mi --experiment charge --wrt rail --json
out/mirch sensitivity tests/mi_device/mirror.mi --experiment match --wrt dut.width
```

The [filter](../../examples/filter.mi) has two useful checks. Editing the
component argument `dut.c` changes the storage capacitor. Editing `rail`
changes the DC source **and** both crossing thresholds. The normalized
rise time stays constant. Holding the two thresholds fixed instead gives
−8.87 µs/V at 1 V. Delivered energy changes at 1.987 nJ/V because both
charge and voltage change. For a DC source voltage V and signed branch
charge Q, dE = −V dQ − Q dV.

Use the same name you would override with `NAME=VALUE`. Mirch follows the
resolved assignments, component arguments, local quantities and device
fields, including repeated references. An explicit override farther down
a path cuts that dependency. Selecting a leaf changes that leaf alone
and any experiment expression reading it. For example, changing
`dut.store.value` leaves the component argument `dut.c` alone. A name
with no remaining path to the selected experiment gives a diagnostic.

The binder differentiates its checked arithmetic along the requested
direction. Mirch combines the resulting field derivatives with each
physical adjoint and includes any direct dependence of the initial state
or observations. The calculation needs no additional trajectories per
affected device. Inspect `derivative_scope.binding.field_derivatives`
in JSON to see the affected device fields and their SI slopes. The
parameter unit is in `derivative_scope.binding.unit`. With a zero or
negative nominal value the terminal prints the SI derivative directly.

Supported fields include R, L, C, level 1 channel width and length,
constant independent V and I values, and controlled E and G gains.
Use `--compact-geometry` for eligible compact model dimensions and
the general solver for source changes. A path into a waveform property,
model-card coefficient, fin count, other unsupported device property or
solver control rejects the whole direction, even if another branch
would be differentiable. The check follows structural dependencies,
so cancellation at the nominal point does not remove these guards.

## When a field edit also changes the experiment

In a checked experiment, `derivatives` follows an override of the named
device field through initial capacitor voltages, initial inductor currents,
thresholds, sample times and integration or crossing windows. JSON lists
these references under `derivative_scope.linked_inputs`. If any are present,
`fixed_experiment_derivatives` gives the partials with those inputs frozen.
Native decks and the benchmark driver give resolved physical partials
with the experiment inputs held fixed. All paths hold unlinked device
fields, temperature, event selection and the accepted time grid fixed.
Without `--wrt`, source values also stay fixed.

Try [a charging capacitor](../../tests/gradients/moving.mi) with a prepared
voltage `store.v=1V*(store.value/1nF-1)`. Increasing its capacitance by 1%
also puts 10 mV on the capacitor before the run. Holding that voltage
fixed reverses both predictions.

| Change for +1% in `store.value` | Fixed initial voltage | Linked estimate | Fresh linked solve |
| --- | ---: | ---: | ---: |
| Time to 500 mV | +6.933 ns | −3.069 ns | −3.219 ns |
| Voltage at 500 ns | −3.033 mV | +3.033 mV | +3.085 mV |

The exact local timing derivative per fractional change at 1 nF is
RC × (ln 2 − 1). The estimate uses the slope at the nominal capacitance.
Check any finite edit with a fresh solve.

```sh
out/mirch sensitivity tests/gradients/moving.mi --json
out/mirch --generic tests/gradients/moving.mi
out/mirch --generic tests/gradients/moving.mi store.value=1.01nF
```

For a signal y with slope s, a moving threshold adds dlevel/s to the
crossing time change. A moving sample adds s dt. Integrating from a to b
adds y(b) db − y(a) da. Moving a crossing window contributes zero while
the event stays the same. Initial state derivatives use the actual
independent voltage or current constraints from startup.

Mirch declines a linked temperature, step setting, stop time, ordinal or
integer exponent. Moving a sample onto an interpolation knot, moving a
window against a simulation endpoint, or varying an imposed voltage in
a capacitor loop can also leave no unique two-sided derivative. Fix the
affected definition or solve individual edits. Use the general solver for
linked inputs. `--feed` requires a fixed experiment.

## One circuit solution, many parameters

The adjoint computes a whole row of the objective Jacobian at once. After one forward simulation, the general solver traverses the trajectory in reverse for up to 16 measurements at a time. Each active measurement has its own right hand side. They share stage evaluations and matrix factors. The reported partials treat each resolved R, C, L, channel W and channel L as independent, even if a common name supplied the values. For a shared checked parameter, `--wrt` applies the chain rule to these independent partials. A fixed input voltage and fixed lumped capacitors stay fixed when W changes.

**General path.** DC uses the transpose of the converged operating point Jacobian. The SDIRK2 path records accepted endpoints and both stage increments. Subtracting rounded endpoints can erase the derivative. For example, 10⁻¹⁹ A charging 1 F from 1 V for one second leaves the displayed voltage unchanged, but its derivative with respect to capacitance is −10⁻¹⁹ V/F. For step length h write α = 1/(γ h), r = (1−γ)/γ, and Aᵢ = ∂Fᵢ/∂x + αCᵢ where Cᵢ = ∂Q/∂x evaluated at stage i. Index 0 denotes the previous accepted state. Given the downstream adjoint z, solve

```text
A₂ᵀ λ₂ = z
A₁ᵀ λ₁ = r α C₁ᵀ λ₂
z_previous = α C₀ᵀ (λ₁ + (1−r) λ₂)
```

Each stage contributes minus its multiplier times the partial derivative of its balance with respect to the device parameters. Measurement weights enter z at the relevant endpoints. The adjoint includes initial bias, linear interpolation and clipped trapezoidal windows. For an event with measured level y and slope s, the local time derivative is −dy/s. Missing events, ambiguous knot hits and crossings at a window boundary have explicit statuses and no invented derivative. An incomplete case exits nonzero and retains valid measurements.

This path handles `.op`, `.ac`, and transient values, integrals and directional crossings on explicit RLC networks, independent V/I sources, E/G controlled sources, diodes, NPN/PNP bipolar devices, Physics IR models and MOS. The ordinary derivatives cover explicit R/L/C values, level 1 MOS geometry, and in `.ac` also coupled inductors (`K.k` plus the mutual-inductance term on each coupled `L`) and lossless transmission lines (`T.z0`, `T.td`). With `--wrt`, a checked edit may also change [diode](../../tests/diode/README.md) IS, ideality, EG, XTI or TNOM at fixed operating temperature, independent AC amplitudes (`V.ac`, `I.ac`), or the AC operating frequency (`ac.freq` / `tone.freq` or any parameter linked to `ac(freq=...)`). BSIM4 and CMG contribute their full charge, current and private-node Jacobians in [model-enabled builds](../../docs/models.md). Generated bipolar series resistors stay inside the model.

**Coupled AC path.** For small-signal `.ac` measurements (`real`, `imag`, `mag`, `phase`), Mirch solves one forward DC operating point and one AC linear system `(G + jωC) X = B_ac`, then solves the real transpose `Aᵀ λ_ac = ∇ϕ` reusing one LU factorization across all queries. Both forward AC and transposed AC/DC adjoint solves share Mirch's compensated contact-group reductions (`Tᵀ A T` with compensated low-part tails), split weak-drive handling, refined DC terminal drops, and lossless transmission-line quarter-wave pole checks (`E_SINGULAR` / `E_LINE_POLE`). On nonlinear biased circuits, changing a parameter also shifts the DC operating point `x₀(p)` and therefore shifts the linearized matrices `G(x₀)` and `C(x₀)`. Mirch computes the exact second-order bilinear contraction `r_dc = −λ_acᵀ (∂A/∂x₀) X` per nonlinear device (exact analytic for Shockley diodes and level 1 MOS including body bias and reversal, second-order jets for Gummel–Poon NPN/PNP including nonlinear depletion and transit-time charges, and exact symbolic reverse-over-reverse `HessianKernel` for Physics IR laws such as EKV MOS, saturating inductors and electro-thermal diodes/cases) and solves one transposed DC system `Gᵀ λ_dc = r_dc`. Unvalidated BSIM4/OSDI compact AC paths are explicitly declined with `E_SENSITIVITY`. When a requested parameter direction crosses an active level-1 MOS piecewise kink (such as exact threshold, pinch-off, reversal or forward body-bias clip with nonzero one-sided AC slope jump), the affected measurement reports `nonsmooth_operating_point` without inventing a derivative. Every valid AC measurement also emits its exact zero-cost `frequency_derivative` (`∂ϕ/∂f` in unit/Hz) in `--json`, and `--stream --reuse` reuses the converged DC operating point, linearization, and compensated DC adjoint factorization whenever only the AC operating frequency changes. At an exact zero phasor (such as a balanced bridge or notch null), `real` and `imag` retain exact derivatives while `mag` reports `singular_magnitude` and `phase` reports `undefined_phase` without inventing a slope.

```sh
out/mirch sensitivity examples/filter.mi --experiment bandwidth
out/mirch sensitivity examples/filter.mi --experiment bandwidth --wrt tone.freq --json
python3 tests/gradients/ac.py out/mirch
python3 bench/gradients/ac_design.py
```

In [ac_design.py](ac_design.py), a host script pairs Mirch's coupled AC adjoint and zero-cost `frequency_derivative` to compute exact **moving-crossover** unity-gain frequency and phase-margin implicit derivatives (`df_u/dp = −(∂|H|/∂p)/(∂|H|/∂f)`, `dPM(f_u)/dp = ∂ϕ/∂p + (∂ϕ/∂f) df_u/dp`) with explicit guards for no sampled bracket (demonstrated on an off-grid narrow RLC resonator peak), exact-grid root single-counting, ambiguous multiple crossings, phase unwrapping, near-grazing unity slopes, and refinement budget exhaustion. On a two-stage Miller-compensated CMOS op-amp (9 logical variables starting from 6.42° phase margin at 48.65 MHz UGF), moving-crossover implicit derivatives matched independent bracketed-and-refined fresh solves to 5.71×10⁻⁹ relative error, while fixed-frequency `∂PM/∂(log p)` gave the **opposite sign** on `Cmiller` (−2.90° vs +5.55°), `Wtail` (+2.05° vs −3.19°) and `Wdiff` (+0.20° vs −5.08°). Sizing directly on moving `UGF` and `PM(UGF)` converged in 9 gradient steps (302 ms wall) to 89.03 dB low-frequency gain, 27.22 MHz UGF, 77.46° phase margin at UGF, and 134.4 µA supply current; unseen-change stress checks then pass nominal, half-load, extracted parasitics and fast corner while exposing double-load (21.55 MHz, 60.31°) and slow-corner (23.74 MHz) breaches, and a 20-step local search against tight targets (`A0 ≥ 70 dB`, `UGF ≥ 200 MHz`, `PM ≥ 75°`, `I_sup ≤ 100 µA`) reports no feasible point found in that run along with its saturated box bounds. Across a 101-point nonlinear Bode sensitivity sweep (`1 kHz`–`100 MHz`), `--stream --reuse` cut DC Newton iterations from 5,555 to 55, reverse factorizations from 202 to 104, and median wall time from 75.93 ms to 22.53 ms (3.37× speedup, 1.60×10⁻¹² max discrepancy vs cold solves, with bias-edit, undo and topology-edit invalidations verified). On an 80-stage biased CMOS amplifier chain (480 parameters, `mag` and `phase`), one `mirch sensitivity --json` run completed in 10.54 ms end-to-end versus 878.56 ms for streaming centered differences (`mirch --generic --stream --reuse`), an 83.4× speedup with 1.63×10⁻⁸ max relative error and 20,224 KiB peak child RSS (measured on a 4-vCPU Linux x86-64 host at merged base `49c6311`).

Explicit initial conditions hold capacitor voltages and inductor currents fixed unless linked to the edited field. A probe involving the initial point uses the same independent slope constraints as the forward solver. Even a dependent capacitor parallel to a voltage source contributes its actual current. If a later source slope change triggers an instantaneous boundary solve, sensitivity stops with `E_SENSITIVITY`. Compact devices with internal charge require operating-point startup.

**Directed path.** `--feed` asks for an inverter forest with a single monotone full-swing PWL ramp, level 1 complementary pairs with bodies tied to sources, grounded capacitors, ideal input and supply, and no gate charge. It supports voltage samples, directional voltage crossings and full-window source-current integrals. A gate retains its four RK4 stage voltages only over active intervals. The reverse pass accumulates contributions from every fanout at the corresponding parent stages. Event times use the derivative of the slope-limited cubic Hermite interpolant. A constant extension after a gate retires still depends on its terminal voltage. The implementation declines unsupported topologies or oversized trajectories.

Both paths differentiate the selected numerical trajectory at fixed accepted times. Step selection, changes of event identity, motion across model discontinuities and transitions between solution branches are outside that derivative. A near-tangent event can be arbitrarily sensitive. Refine the grid and test perturbations before relying on an optimization. The general path stores O(steps × unknowns) doubles. The directed path stores O(active gate intervals), with a four-million-record limit. Neither path currently checkpoints the reverse solve.

## Compact MOS geometry

A geometry edit can move the bias through a terminal reversal.
[Why a 10 µV bias difference gives the wrong slope](bias_stencil.md)
uses forward AC measurements to isolate this effect.

`--compact-geometry` adds numerical BSIM4 width and length partials and
CMG length partials. Fin count is discrete. Mirch holds all other resolved
fields, including any explicitly supplied diffusion areas, perimeters and
finger counts, fixed. Use a fresh binding for a layout or bin edit.

At each recorded bias Mirch evaluates isolated copies of a device at
fractional edits of ±1/16384 and ±1/32768. It uses the finer centered
slope of both F and Q. The stage charge changes are Q₁ − Q₀ and
Q₂ − Q₀ − r(Q₁ − Q₀). Thus a terminal held at a fixed voltage still
contributes when geometry changes its stored charge.

For each terminal and stage the check uses the larger of the centered
slope discrepancy and half the separation of second-order one-sided
slopes. It sums their absolute contributions weighted by the corresponding
adjoints. A discrepancy over 0.002 |dY/dlog p| + 10⁻¹⁰ |Y| rejects the
request. This checks consistency. Physical accuracy requires separate validation.
Numbered or geometry-bounded BSIM4 cards, length-bounded CMG cards,
collapsed replicas, changed private nodes and invalid setups also stop
the calculation. Omit the flag to keep the ordinary partials. The
opt-in stencil stores five local model setups per compact field and
distinct prepared device handle. Devices sharing a handle retain separate
biases, node mappings and derivatives. In JSON, `numerical_geometry`
lists the fields evaluated with this stencil.

A repeated-device check drives 512 nominally identical BSIM4 channels
and reads all 1,024 geometry partials. Sharing the perturbed setups
reduced median elapsed time from 88.6 to 4.99 ms and median peak RSS
from 144,484 to 8,060 KiB across five alternating cold pairs. The
[script](../../tests/gradients/setup_reuse.py) includes deck generation,
a fresh process and JSON decoding. The full results matched exactly.
The comparison used a model-enabled binary built before sharing at
`795c45e`. The improvement depends on repeated geometries.

```sh
python3 tests/gradients/setup_reuse.py /path/to/before out/models/bin/solver
```

### A shared width in two transistors

Use the [combined model build](../../docs/models.md#build-the-example-once).

```sh
OSDI=out/models/bsimcmg.osdi
out/models/bin/solver sensitivity tests/mi_device/buffer.mi --experiment switching \
    --osdi "$OSDI" --compact-geometry --wrt dut.width \
    --ask 'delay = elapsed(driver_fall, output_rise)'
```

The checked [buffer](../../tests/mi_device/buffer.mi) sends a bulk CMOS
driver into a FinFET receiver. One width edit changes `dut.bn.w` directly
and `dut.bp.w` by twice as much. The replay uses stencils only for these
two dimensions. At 1 µm the estimated delay change per fractional width
increase was −4.777 ps, versus −4.790 ps from independent ±0.1% edits.
All six component measurements agreed within 0.073%. Subtracting two
event times amplified the relative discrepancy to 0.28% for delay.

The numerical guard also applies after combining field derivatives.
For `--wrt p`, Mirch scales each field's disagreement by the absolute
fractional change of that field per unit change in p, then sums them.
The check compares this sum to 0.002 |dY/dp| plus 10⁻¹⁰ |Y| times
the largest such fractional change. A time difference inherits both
event discrepancies.

In the [near-matched pair](../../tests/gradients/cancel.mi), the load
resistances differ by 1 µΩ. Individual width derivatives near ±36,299 V/m
passed their checks. Their sum implied a 34.99 pV change per fractional
edit to the common width. Independent ±1% and ±2% edits both gave
35.45 pV. The combined discrepancy check rejects this direction with
`E_SENSITIVITY`.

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
[model build](../../docs/models.md#build-the-example-once) with a trusted
CMG 111.2.1 library and [ngspice](../../docs/references.md), run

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

The [replay](../../tests/gradients/compact.py) checks 54 partials against
independent ±0.1% edits. With the integration grid at `795c45e`, the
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

## One sizing decision

On the [40-stage experiment](../../docs/research/gradients.md), minimize the mean of both delays inside a ±10% width box. Constrain the sum of the two supply energies. The script starts at the fastest corner of the linearized objective, then trades delay for energy in increasing cost per joule. It reserves 10% of the maximum predicted energy saving for curvature. Acceptance requires lower delay and energy across fresh solves at 0.25 and 0.125 ps. The optional [ngspice checks](../../docs/references.md) use the same acceptance rule.

```sh
python3 bench/gradients/size.py --ngspice out/references/bin/ngspice-47 --report out/edit.json
python3 bench/gradients/size.py --jobs 16 --report out/edit-centered.json
```

The chosen first stage had widths 0.90 and 1.70452 µm, with all subsequent stages at 1.10 and 1.87 µm. The linearized model predicted 9.33% less delay. **The verified improvement was 8.46%**, with a small 0.0041% decrease in energy. Centered differences through the same optimizer gave 697.876 ps. These are idealized transistor dimensions with fixed external loads. A process model with geometry-dependent input charge can change this tradeoff.

| Refined solve at 0.125 ps | Initial delay, ps | Edited delay, ps | Initial energy, pJ | Edited energy, pJ |
| --- | ---: | ---: | ---: | ---: |
| Mirch direct RK4 | 762.3785 | 697.8762 | 1.3076891 | 1.3076354 |
| ngspice 47 KLU Gear 2 | 762.385 | 697.885 | 1.3076964 | 1.3076424 |

The ngspice run uses the [cell models](../cell/README.md) with negligible junction leakage. An initial reference trial with the default integration method and relative tolerance 1e−8 timed out after 60 s. Gear 2 at 1e−6 finished both grids and confirmed the edit.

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
