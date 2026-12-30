# When one edit changes several fields

Connect two series resistors across a 1 V source.

```sh
out/mirch sensitivity --wrt scale --json - <<'DECK'
.param scale=1
V1 supply 0 1
R1 supply mid {1k/scale}
R2 mid 0 {2k/scale}
.op
.measure id i(V1)
DECK
```

The signed source current is −scale/3000 A. At scale 1 the total slope is
−333.333 µA per unit. Add `R2.r=2k` after the dash to override the second
path. The current stays the same and the slope falls to −111.111 µA per
unit. Both predictions are checked by `python3 tests/gradients/shared.py out/mirch`.

For direct substitutions in supported native DC and AC circuits,
`derivative_scope.method` is `direct_adjoint`. This also covers transient
samples and integrals on linear RLC networks with fixed sources and
operating-point initialization. The SDIRK2 adjoint holds the accepted grid
fixed. A [coupled transformer](../magnetics/check.py) includes both the
self-inductance and mutual-flux paths of a primary inductance edit.

The binder must identify
every use as a direct device substitution. The solver evaluates the
circuit once and adds the signed contributions from all these fields.
The same value at one operating point cannot prove that two fields
share a parameter. A downstream override or indirect use disables this
shortcut. With `--no-compact-geometry`, a supply or passive edit can
still be differentiated. A shared direction that moves compact dimensions
is refused so that no partial result is mistaken for the total.

For other native top-level parameters the solver rebinds the frozen source
at the nominal value and at two offsets on each side. The outer distance
is |nominal|/16384, the inner half that. Native input has no declared
dimension for choosing an absolute step at zero. Use a nonzero parameter
such as a unit scale factor. The five solves include dependent model fields,
waveforms and measurement definitions. They may choose different transient
grids. The JSON `derivative_scope.method` is `centered_rebind`.
`binding.field_derivatives` lists observed changes of scalar device fields
and waveform arguments. It is diagnostic and omits model and experiment
expressions. The output derivative uses the complete rebindings.

Mirch compares centered slopes at both radii and checks left against right
with second-order one-sided formulas. The output uses Richardson
extrapolation. `stencil_disagreement` is the larger observed difference in
units of output per parameter, an empirical check with no error guarantee.
Inconsistent slopes, a missing event, a failed solve or an observed model
or topology change cannot produce a successful derivative for that
measurement. Finite samples can miss narrow switches, event swaps, model
changes or cancellation below solver precision. Verify the design change
at its actual size, then refine time steps and tolerances separately.

Checked `.mi` bindings use the existing chain rule and adjoint. BSIM4
directions now include explicitly supplied positive `ad`, `as`, `pd`,
`ps`, `sa`, `sb`, `sd`, `sc`, `nrd`, `nrs` and continuous multiplier `m`.
Each uses a nested stencil on the device's local current and charge at
fixed terminal voltage. The adjoint includes the circuit response.
A physical finger count `nf` is discrete. A scalar divisor used only for
width and `m` describes a continuous relaxation. Rebind integer alternatives.

With a BSIM4 build, run `python3 tests/gradients/shared.py out/mirch --compact`.
The two-finger fixture ties diffusion area to width × 150 nm and perimeter
to twice the sum. At 1.6 µm total width and 1 GHz the imaginary currents
into the drain and source supplies change by −37.56056 and −52.37725 A/m.
Both agree with independently expanded cards at ±1 nm. The check repeats
in a second bin and requires rejection at the 2 µm cut. The cards are
synthetic. These tests extend the mixed and checked gradient cases at
`47fcc29` to test the wiring and differentiation of the laws.

The same check puts a 0.0001 nm overlap at 801 nm. With
`w = 800n + 100u*(scale - 1)` and scale 1, every sampled point selects
the same card, yet an intermediate edit to 1.0000100005 fails with
`E_BIN`. Each segment now checks the box between nominal and perturbed
dimensions. The box can be conservative for correlated width and length
changes, and an unsampled excursion outside it can still escape detection.

## Why reuse a transient grid?

When automatic dispatch chooses BDF for a native parameter, the nominal
solve saves each accepted endpoint and its next scheduled corner. Each
perturbed circuit solves its own bias and proposes those same step times.
A changed corner, incompatible startup or step limit, or rejected trial
returns that circuit to adaptive stepping. Every trial retains the ordinary
error and convergence checks. Only the endpoint and corner times are
stored, two doubles per nominal step.

In `derivative_scope`, `nominal_steps` counts accepted nominal steps.
`matched_steps` sums the accepted prefixes across all four perturbations.
Even full agreement on the grid can preserve a common discretization
error. Check the slope with smaller steps and separate finite edits.

At `afbe1b5`, Ronna case 02 took 294 BDF steps in each solve but had
different interpolation brackets at 140 ps. The one-sided slopes split
by 0.508% of the fine centered slope. Replay matches all 1,176 perturbed
steps and gives −241321.88 V/m. For an independent numerical check, set
the NMOS width to 1999 and 2001 nm in ordinary forward runs. The slopes
at 125 and 62.5 fs step ceilings are −241322.09 and −241322.16 V/m.
They use the same BSIM4 equations. The [core test](shared.py) also
checks a level 1 transistor against the exact RC response to its
quadratic drain-current ramp and requires an unresolved slope at a
moving sample on a pulse corner.

```sh
python3 tests/gradients/shared.py out/mirch
deck=tests/ronna/cases/02_sens_b4_rg3_param_inconsistent_slopes.cir
out/mirch-models sensitivity "$deck" --wrt wn --json
for step in 125f 62.5f; do
    for width in 1999n 2001n; do
        out/mirch-models --generic "$deck" "Mn.w=$width" "tran.maxstep=$step"
    done
done
```

## How small a change can a transient resolve?

In the [mixed buffer](../mi_device/buffer.mi), changing the bulk driver
width from 999 nm to 1001 nm moves the FinFET supply charge by only
24 zC out of 1.91 fC. Checking the slope to 0.5% requires resolving the
*difference* to 0.12 zC, about 0.06 ppm of either integral. Two accurate
forward runs can miss that target on different adaptive meshes.

At `655c040` the default BDF charge was within 8.2 ppm of a refined
run. The slope differed from the SDIRK2 adjoint by 0.83%. Halving the
1 ps step ceiling once made that disagreement **worse** at 4.19%.
At 0.125 and 0.0625 ps with `rtol=1e-7` and `atol=0.1nV`, the slopes
were −12.00777 and −12.00768 aC per µm. Halving the width edit on the
finer grid gave −12.00767 aC per µm. The adjoint gave −12.00000.

Run `python3 tests/gradients/compact.py out/mirch out/models/bsimcmg.osdi`
with the [model build](../../docs/models.md). The check compares the
ordinary forward values with the refined pair, then requires all three
slopes and the adjoint to agree within 0.5% for every measurement.

## What if the parameter feeds an AC sweep?

Use `sensitivity --wrt scale --json` on a fixed `.ac lin`, `.ac dec` or
`.ac oct` grid. For an expression such as `R = 1k*scale` and
`C = 1n*scale`, the numerical path makes five sweeps. Each sweep reuses
its bias across the grid. A host `--ac` grid replaces the scalar frequency
for every perturbation. A deck whose grid itself moves with the edit is
refused. Compare the same physical frequencies on both sides.

Read each slope under `sweep.points[i].results`. An undefined phase
leaves other measurements available. If a perturbed solve fails,
`failed_point` and `failed_value` mark the first failed point and frequency
in Hz. Only the prefix solved by all five circuits has derivatives.
The [shared parameter test](shared.py) uses a parallel LC tank whose
nominal response is finite throughout the sweep. The lower perturbation
hits resonance at point two, leaving one valid slope. Its transistor
example needs five linearizations for three frequencies instead of fifteen.

## From Python

```python
import mirch

with mirch.study("examples/mi/wrappers/bias.mi", record=True) as base:
    larger = base.edit("dut.total", "2.4um")
    row = larger.sensitivity("dut.total").ask()
    print(row.derivative("id", "dut.total", "A"))
    print(row.row["derivative_scope"]["binding"]["field_derivatives"])
```

In the imported wrapper, the signed slope moves from −257.19236 A/m
at 1.6 µm to −79.44872 A/m at 2.4 µm. The sibling stays fixed. Setting
three fingers at 2.4 µm restores the original per-finger geometry and
slope. Unlike an unrestricted scalar in a checked formula, the imported
finger count is discrete. Use `.edit()` for it.

For the [SKY130 OTA](../../bench/pdk/SKYFAMILY.md), generate decks with
`python3 bench/pdk/ota.py --cache "$cache" --emit out/ota` and run
`out/mirch sensitivity --wrt w_in --json out/ota/tt-open.cir`.
Both transistor widths move. At 25 MHz and 8 µm nominal, the TT
magnitude slope is +37248.78 V/m and phase slope −53983.21 deg/m.
The direct adjoint used one bias solution (253 Newton iterations) in
place of five independent solutions (1265 iterations). It agreed
within 5 × 10⁻⁸ relative with ±1 nm forward edits
on all eleven measurements across TT DC, TT open and closed loop, and
SS and FF open loop. This compares numerical procedures on the same
models. It does not establish silicon accuracy.
