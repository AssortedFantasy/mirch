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
In a native deck, `--wrt R1.r`, `--wrt Mn1.w` or `--wrt ac.freq`
selects one resolved coordinate. Device lookup is case insensitive.
Use `--wrt` with a [top-level native parameter](../../tests/gradients/shared.md)
to follow its full binding. Transient perturbations can reuse the nominal
BDF step times while checking each circuit independently.
Constant sources use `.dc`, AC excitation amplitudes use `.ac` and
controlled E, G, F and H sources use `.gain` in DC, AC and SDIRK2
transients. A selected edit requests only the compact geometry stencils
on its path. For DC, [device current and absorbed power](../../tests/current_adjoint/README.md)
include the direct response to the edit even under an ideal voltage clamp.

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

## How does threshold mismatch move an answer?

```sh
out/mirch sensitivity --delvto tests/mi_device/mirror.mi --experiment match --json
out/mirch sensitivity --delvto tests/threshold_shift/pair.mi --wrt shift
```

`--delvto` adds a [signed threshold shift](../../docs/models.md) in volts
for each explicit MOS instance, including one with zero nominal shift.
The terminal ranks +1 mV edits alongside the other +1% edits.
A `--wrt` edit that changes a threshold enables its derivative automatically.
Expand synchronized `.parallel` groups and omit `--feed` for this analysis.

For level 1 DC and transient analysis the direct drain current partial
is the negative gate slope, even with reversed drain and source. Overlap
capacitances are fixed. Compact models instead use the local current
and charge stencil at ±30.518 and ±61.035 µV, reusing the circuit
trajectory and transpose factors. JSON lists these fields under
`numerical_delvto`. Their geometry stays fixed, even at a bin boundary.
The default also reports separate dimension derivatives where the
geometry stencil is valid. AC includes both the direct change
in the small-signal law and the shift of the operating point. For level 1,
a threshold shift changes the overdrive like an opposite gate shift.
At exact threshold the one-sided slopes of transconductance disagree.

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

For a [SKY130 OTA](../pdk/SKYFAMILY.md) from a populated process cache,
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
The general solver supports eligible compact model dimensions and source
changes. A path into a waveform property, model-card coefficient,
discrete finger count, other unsupported device property or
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

For a moving sample, the slope estimates the continuous trajectory at the
requested instant. A chord gives the slope near the interval midpoint and
can spoil cancellation with the fixed-time derivative. Mirch fits a cubic
through the bracket endpoints and their immediate neighbors. It omits
neighbors across source corners, unresolved jumps and extreme step ratios,
falling back to a quadratic or the chord. The reported sample value and
fixed-time adjoint still use linear interpolation. In the
[RC check](../../tests/gradients/check.py), sampling at one time constant
makes voltage independent of resistance. Refine the grid when such a
cancellation determines a design choice.

Mirch declines a linked temperature, step setting, stop time, ordinal or
integer exponent. Moving a sample onto an interpolation knot, moving a
window against a simulation endpoint, or varying an imposed voltage in
a capacitor loop can also leave no unique two-sided derivative. Fix the
affected definition or solve individual edits. Use the general solver for
linked inputs. `--feed` requires a fixed experiment.

## One circuit solution, many parameters

An ideal voltage source can drive a loop of fixed capacitors, including
Level 1 MOS `cgs` and `cgd`. If its branch current has no feedback,
the [voltage derivative](../../tests/gradients/check.py) survives even
when that current jumps at a source corner. For DC initialization with
constant and undelayed SIN voltage drives, `i(V1)` can also be a transient
objective. The adjoint solves the transpose of the instantaneous KCL
and voltage-slope equations and includes the direct contribution of
each capacitance. A sample at zero reads the bias current. The integral
starts with the right-hand limit including displacement current.
Projected current derivatives with delayed or piecewise drives,
explicit initial states or moving capacitors remain unsupported.

The same startup and drive restrictions apply to projected outputs in
linear networks with E/G/F/H or affine behavioral sources. The
[slope solve](../../src/corner.cpp) recovers capacitor-loop currents
and the common voltage of current-driven winding terminals. Its
transpose differentiates both the storage terms and the gains in
differentiated KCL and voltage constraints. Mutual terms require a
positive definite inductance matrix.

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

The adjoint computes a whole row of the objective Jacobian at once. After one forward simulation, the general solver traverses the trajectory in reverse for up to 16 measurements at a time. Each active measurement has its own right hand side. They share stage evaluations and matrix factors. The reported partials treat each resolved R, C, L, channel W and channel L as independent, even if a common name supplied the values. For a shared checked parameter, `--wrt` applies the chain rule to these independent partials. A fixed input voltage and fixed lumped capacitors stay fixed when W changes.

**General path.** DC uses the transpose of the converged operating point Jacobian. The SDIRK2 path records accepted endpoints and both stage increments. Subtracting rounded endpoints can erase the derivative. For example, 10⁻¹⁹ A charging 1 F from 1 V for one second leaves the displayed voltage unchanged, but its derivative with respect to capacitance is −10⁻¹⁹ V/F. For step length h write α = 1/(γ h), r = (1−γ)/γ, and Aᵢ = ∂Fᵢ/∂x + αCᵢ where Cᵢ = ∂Q/∂x evaluated at stage i. Index 0 denotes the previous accepted state. Given the downstream adjoint z, solve

```text
A₂ᵀ λ₂ = z
A₁ᵀ λ₁ = w₁ + r α C₁ᵀ λ₂
z_previous = α C₀ᵀ (λ₁ + (1−r) λ₂)
```

Each stage contributes minus its multiplier times the partial derivative of its balance with respect to the device parameters. Measurement weights enter z at the relevant endpoints. Normally w₁ is zero.
On a complete [restart interval](../../tests/corner/README.md#clipped-windows)
integrated by the stage rule, the signed probe contributes (1−γ)h to w₁
and γh to z. A moving integral boundary touching such a jump has no resolved
two-sided derivative. The adjoint includes initial bias, linear interpolation and clipped trapezoidal windows. For an event with measured level y and slope s, the local time derivative is −dy/s. Missing events, ambiguous knot hits and crossings at a window boundary have explicit statuses and no invented derivative. An incomplete case exits nonzero and retains valid measurements.

This path handles `.op`, `.ac`, and transient values, integrals, interior extrema, settling times and directional crossings on explicit RLC networks, independent V/I sources, E/G/F/H controlled sources, diodes, NPN/PNP bipolar devices, Physics IR models and MOS. The ordinary derivatives cover explicit R/L/C values, level 1 MOS geometry, coupled inductors (`K.k` plus the mutual-inductance term on each coupled `L`) and in `.ac` also lossless transmission lines (`T.z0`, `T.td`). With `--wrt`, a checked edit may also change [diode](../../tests/diode/README.md) IS, ideality, EG, XTI or TNOM at fixed operating temperature, independent AC amplitudes (`V.ac`, `I.ac`), or the AC operating frequency (`ac.freq` / `tone.freq` or any parameter linked to `ac(freq=...)`). BSIM4 and CMG contribute their full charge, current and private-node Jacobians in [model-enabled builds](../../docs/models.md). Generated bipolar series resistors stay inside the model.

Explicit initial conditions hold capacitor voltages and inductor currents fixed unless linked to the edited field. A probe involving the initial point uses the same independent slope constraints as the forward solver. Even a dependent capacitor parallel to a voltage source contributes its actual current. If a later source slope change triggers an instantaneous boundary solve, sensitivity stops with `E_SENSITIVITY`. A short accepted step can also contain a jump with unresolved timing. Samples inside such a gap and ambiguous crossings retain their [measurement statuses](../../docs/native.md#interpreting-a-result) without derivatives. Compact devices with internal charge require operating-point startup.

**Directed path.** `--feed` asks for an inverter forest with a single monotone full-swing PWL ramp, level 1 complementary pairs with bodies tied to sources, grounded capacitors, ideal input and supply, and no gate charge. It supports voltage samples, directional voltage crossings and full-window source-current integrals. A gate retains its four RK4 stage voltages only over active intervals. The reverse pass accumulates contributions from every fanout at the corresponding parent stages. Event times use the derivative of the slope-limited cubic Hermite interpolant. A constant extension after a gate retires still depends on its terminal voltage. The implementation declines unsupported topologies or oversized trajectories.

Both paths differentiate the selected numerical trajectory at fixed accepted times. Step selection, changes of event identity, motion across model discontinuities and transitions between solution branches are outside that derivative. A near-tangent event can be arbitrarily sensitive. Refine the grid and test perturbations before relying on an optimization. The general path stores O(steps × unknowns) doubles. The directed path stores O(active gate intervals), with a four-million-record limit. Neither path currently checkpoints the reverse solve.

For [piecewise-linear transmission line transients](../../tests/line/README.md#transient-sensitivities),
a separate numerical method recomputes wave arrivals for each edit to
a resistor, line impedance or delay. Look for `centered_line` in
`derivative_scope.method` and check `forward_runs`.

## How does the bias change an AC measurement?

```sh
out/mirch sensitivity examples/filter.mi --experiment bandwidth
out/mirch sensitivity examples/filter.mi --experiment bandwidth --wrt tone.freq --json
python3 tests/gradients/ac.py out/mirch
python3 bench/gradients/ac_design.py --trials 5 --report out/ac-design.json
```

Changing a resistance can change both the signal path and the operating
point. For each real, imaginary, magnitude or phase measurement, Mirch
solves the transpose of the AC system. The same factorization serves
all measurements at that frequency. A second adjoint accounts for the
change in the DC operating point. Both paths retain small voltage
differences across contacts. The [tests](../../tests/gradients/ac.py)
include a 1 Ω link with a 10³⁰ Ω return.

The DC contribution uses second derivatives of the device laws. The
implementation covers Shockley diodes, level 1 MOS, Gummel–Poon bipolar
devices and Physics IR laws including EKV and electrothermal models.
For BSIM4 and OSDI, Mirch samples the device's current and charge
Jacobians at the solved bias and at terminal and private voltage shifts
of ±15.26 and ±30.52 µV by default. Tied pins move together. Beside a
[BSIM4 source/drain reversal](bias_stencil.md), the step shrinks to
stay on one branch. The sampled changes
form the right-hand side for the DC adjoint. Two extra DC transpose
drives reuse the same factor to check the change in projected slopes
with step size and across sides. An inconsistent slope yields
`E_SENSITIVITY`. The check can miss a discontinuity beyond the stencil.
Validate consequential edits with fresh operating points.

The default includes the explicit changes in those same Jacobians
with supported device dimensions. The number of circuit solves stays
independent of the number of device fields. The
[mixed test](../../tests/gradients/compact.py) checks a BSIM4, CMG and
bipolar stage against fresh AC runs. In its second circuit an isolated
1 kΩ divider carries no AC signal. Increasing its upper resistance by
1 Ω still lowers gain by about 0.00296 V/V at 100 MHz through the
BSIM4 gate bias alone.

With an 800 Ω upper resistor, 12 kΩ drain load and 200 fF output
capacitor, the same test brackets a unity return ratio at 201.861 MHz
and 109.342° phase margin. At fixed frequency the calculated width
derivative is +1.93°/µm. Recompute the crossing after a width edit and
it becomes −20.83°/µm. The test checks the moving slope for width and
threshold against new brackets on both sides of each edit.

- `frequency_derivative` in the JSON result gives the local change per Hz
  without another solve. Use `--stream --reuse` to retain the bias,
  linearization and DC adjoint factorization across a fixed-bias sweep.
- At a level 1 model boundary, a detected jump in the requested slope
  gives `nonsmooth_operating_point`. For example, drain and source can
  exchange roles smoothly when body effect and channel-length modulation
  vanish. With modulation, the two one-sided slopes can disagree.
- At a computed zero phasor, real and imaginary derivatives remain
  available. Magnitude and phase report `singular_magnitude` and
  `undefined_phase`. A [physical null](../ac/null.md) can still pick up
  a spurious phase through rounding.

### Can a fixed-frequency derivative get the sign wrong?

Yes. In [this two-stage amplifier](ac_design.py), changing the Miller
capacitor moves the unity-gain frequency. At the initial 48.65 MHz
crossover, the phase margin is 6.42°. The slopes below are degrees per
unit change in the natural logarithm of each parameter.

| Parameter | Phase at fixed frequency | Phase margin at moving crossover |
| --- | ---: | ---: |
| Miller capacitance | −2.90 | +5.55 |
| Tail width | +2.05 | −3.19 |
| Differential pair width | +0.20 | −5.08 |

For a simple crossing, `dfu/dp = −(∂|H|/∂p)/(∂|H|/∂f)`. Add
`(∂phase/∂f) dfu/dp` to the fixed-frequency phase derivative. Across
nine parameters the resulting phase-margin derivatives agreed with
fresh bracketed perturbations to 5.71 × 10⁻⁹ relative error.

The host script took nine steps to reach 89.03 dB at 1 kHz, 27.22 MHz
unity gain, 77.46° phase margin and 134.4 µA supply current. Doubling
the load reduced unity gain to 21.55 MHz and phase margin to 60.31°,
below the 25 MHz and 70° targets. The slow corner also missed the
frequency target. A separate 20-step search found no feasible point
for tighter targets. Other designs may still meet them.

Only a single resolved downward crossing qualifies for a pass. A finite
grid can miss crossings. The off-grid RLC check peaks at 1.005 while the
97-point sweep samples at most 0.999579. It reports `no_sampled_bracket`.
A finer local sweep finds two crossings. The report preserves the
crossover status and uses JSON null for unresolved margins.

In the original four-vCPU Linux benchmark, reusing the bias for 101
frequencies reduced Newton iterations from 5,555 to 55 and reverse
factorizations from 202 to 104. Median wall time fell from 75.93 to
22.53 ms. For the 80-stage chain with 480 parameters, the adjoint took
10.54 ms versus 878.56 ms for streaming centered differences. The
maximum projection error was 1.63 × 10⁻⁸ and peak child RSS was 20,224
KiB. These comparisons use different methods in Mirch on those circuits.

## Compact MOS geometry

A geometry edit can move the bias through a terminal reversal.
[Why a 10 µV bias difference gives the wrong slope](bias_stencil.md)
uses forward AC measurements to isolate this effect.

The general solver includes numerical BSIM4 width and length and CMG
length and `nfin` partials by default. The CMG model accepts a positive
real `nfin`. JSON marks that continuous approximation with
`derivative_scope.continuous_nfin`. Rebind to check a whole-fin edit.
An independent dimension partial holds all other resolved fields fixed.
A named edit can also request explicitly supplied, positive BSIM4
`ad/as`, `pd/ps`, `sa/sb/sd/sc`, `nrd/nrs` and `m` fields.

An unavailable geometry derivative is omitted from every row and its
reason appears in `refused_geometry`, keyed by device field. A reported
zero is a computed slope. For example a width at a bin boundary can
leave its length derivative intact. Use `--compact-geometry` to require
every requested geometry field or `--no-compact-geometry` to skip them.
Named edits require every contributing field. An unsupported named
direction, an empty result set or a failed coupled solve remains an error.

At each recorded bias Mirch evaluates isolated copies of a device at
fractional edits of ±1/16384 and ±1/32768. For transient BSIM4 width
and length with gate tunneling enabled the steps are 64 times smaller.
During overshoot, a PMOS with reversed drain bias can traverse a sharp
current transition within the usual stencil. The full bin check still
applies. Smaller steps can amplify roundoff, so check a proposed edit
with a fresh solve. The [mixed-model tests](../../tests/gradients/compact.py)
compare all four inverter sizing slopes with ±0.2% edits.

Mirch uses the finer centered
slope of both F and Q. The stage charge changes are Q₁ − Q₀ and
Q₂ − Q₀ − r(Q₁ − Q₀). Thus a terminal held at a fixed voltage still
contributes when geometry changes its stored charge.

For each terminal and stage the check uses the larger of the centered
slope discrepancy and half the separation of second-order one-sided
slopes. It sums their absolute contributions weighted by the corresponding
adjoints. A discrepancy over 0.002 |dY/dlog p| + 10⁻¹⁰ |Y| rejects the
field. This checks consistency. Physical accuracy requires separate validation.

An automatic BSIM4 family must select the same card over the whole
stencil of each requested dimension. Mirch checks the interval endpoints
and enclosed bin cuts, including declaration priority and the strict
1 nm tolerance under `.bins FAMILY ngspice47`. At a printed 500 nm cut
both sides of a ±0.03052 nm step may still use the same card. A switch,
gap or ambiguous overlap refuses that field. Explicit requests receive
`E_SENSITIVITY`.
If a checked `--wrt` edit changes both W and L on one device, Mirch
conservatively checks the rectangle enclosing both stencils. At a
[corner](../../tests/mi_device/models.py) both independent partials
exist, yet increasing a shared size by 0.01 pm changes the selected card
and moves the supply current by over 200 µA.

When present, JSON `active_bins` maps automatically selected devices in
the requested geometry derivatives to their resolved model names.
An explicitly named card stays pinned and the stencil must respect its
declared geometry bounds. These are local derivatives. Rebind the
complete circuit to check a proposed finite edit, including a 1% edit.
[Replay a SKY130 OTA and a GF180 counterexample](bins.md) to check
the local slopes against fresh operating points.

Length-bounded CMG cards block length edits. Fixed-geometry PSP
cards, collapsed replicas, changed private nodes and invalid setups
also block affected geometry edits.
The stencil stores five local model setups per compact field and
distinct prepared device handle. Devices sharing a handle retain separate
biases, node mappings and derivatives. In JSON, `numerical_geometry`
lists the fields evaluated with this stencil.

A repeated-device check drives 512 nominally identical BSIM4 channels
and reads all 1,024 geometry partials. Sharing the perturbed setups
reduced median elapsed time from 88.6 to 4.99 ms and median peak RSS
from 144,484 to 8,060 KiB across five alternating cold pairs. The
[script](../../tests/gradients/setup_reuse.py) includes deck generation,
a fresh process and JSON decoding. The full results matched exactly.
The comparison used a model-enabled binary built before setup sharing. The improvement depends on repeated geometries.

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
