# BSIM4 case histories

> Historical evidence. Timings, solver choices and failures refer to the
> revisions tested. See the [current guide](../../models/bsim4/README.md) before replaying.

## A quiet terminal and two clock edges

Run `python3 tests/exa/replay.py out/mirch-models --case 21`.
On the 27 °C bounded filter at `46cabbb`, an ARM64 build stopped at
60 ns and a tighter run stopped at 120 ns. One clock ends a ramp one
binary64 tick before the next clock starts. Fusing multiply-adds just
in the BSIM4 evaluator reproduced the failure on x86-64.

On one such step both tangents for a source terminal predicted about
2 × 10⁻⁴² C. Their relative disagreement vetoed the Jacobian integral
for the whole connected component. Subtracting two stored charges on
an active terminal then injected roundoff into Newton over 1.32 × 10⁻²³ s.
SDIRK2 now also admits a quiet terminal when its two predictions and
sampled increment are each so small that either choice on both stages
can change the current by at most 1% of the absolute Newton allowance.
The sampled-charge consistency test, group decision and endpoint
current checks still apply. At 200 ns the two hosts agreed within
25 pV at default tolerances. Tightening both tolerances tenfold moved
the answer by 35 nV, a much larger effect than the platform difference.

## Gate-current resolution in weak inversion

Run `python3 tests/transient/compact_feedback.py out/mirch-models`.
The [one-switch example](../../tests/transient/compact_feedback.py)
charges 200 fF from 0.6 V through a 120 µm NMOS. It reproduces the
switched-capacitor integrator's Newton failure without an amplifier.
With `igcmod=1` and no specified `pigcd`, the BSIM4 4.8.3 expression for
the gate partition contains a factor
`1 − Vdseff / (2 × (Vgsteff + 1e−20))`. In weak inversion both
voltages can be microvolts. As the factor changes sign the exponential
in the partition can change rapidly, even when the channel is nearly off.

The Norton current reconstruction can itself lose precision here.
At a reversed-channel bias from an LC oscillator, the sum of the
four terminal currents of one transistor at `e0ede08` was 32.06 nA.
The 4.8.3 adapter now sums the evaluator's D/G/S branch currents
directly when a gate partition slope with respect to channel voltage
reaches 1 kS. It retains the original conductance and charge matrices.
The residual sum at the same bias was below 10⁻¹⁸ A. The
[adapter test](../../models/bsim4/hidden.c) holds every terminal fixed, interchanges
source and drain, and checks the sum with each gate resistance mode.
A second bias sweep covers both polarities, two fingers, a multiplier
of three and all combinations of body and series resistance modes
0 and 1. All 64 combinations violated KCL at `e0ede08` and pass with
the direct sum, including a one-bit change to the source or drain.
Run `python3 models/bsim4/check.py out/bsim4.a`.

At about 45.21 ns the drain is only 2.82 µV above the source.
Moving it by one binary64 voltage increment (1.11 × 10⁻¹⁶ V) can
change gate current by several nA. After failed retries the diagnostic
measures this change at the last accepted bias. It preserves the
original equations and the Newton failure. The separate `pigcd=1`
control gives 0.229479 V after 50 ns with BDF and 0.229480 V with
trapezoidal integration. It cannot validate the original model.
See also the [gate-current spectral checks](rf.md#can-a-resolved-current-pulse-still-give-the-wrong-gain).

## Short ramps

Run `python3 models/bsim4/circuits.py out/mirch-bsim4 "$NGSPICE"`.
The [short ramp test](../../models/bsim4/circuits.py) starts a 15 ps gate transition at
125 ps with the transistor at DC equilibrium. The voltage is continuous,
but gate current can jump. In the quasi-static equations the initial
slope of voltage times the high-frequency limit of `Im(Y) / (2π f)`
gives the departing current into the drive source. The reference uses
ngspice 47 AC at 10¹⁸ and 10¹⁹ Hz to approach that mathematical limit.
This extrapolates the model equations far beyond physical device bandwidth.
The two hosts share BSIM4 equations and use different circuit analyses.

For a ramp from −0.2 mV to 0.2 V the reference predicts −20.30977 µA.
The check tests three short intervals against that limit within 5 pA.
Stopping the reverse ramp leaves the internal contacts slightly displaced
from DC. Here the current *change* must match the nearby static estimate
within 0.1%. At `5691704`, measuring at 125 ps failed Newton. Moving the
stop to 125.0000000001 ps gave 19.95588 µA instead of the 18.72241 µA
found with [differential charge increments](transient.md#displacement-current-near-a-breakpoint).
The test keeps both distinct times.

### At a source/drain reversal

Crossing zero intrinsic Vds can change the charge derivative abruptly.
Mirch splits the short-step integral at the zero of each device's
linearly interpolated Vds, using contact voltages where present. A
continuous charge can have a derivative jump only normal to that plane.
The tangent agreement test still checks motion along it and the sampled
charge test still applies to every row.

The reversal check in [circuits.py](../../models/bsim4/circuits.py) ramps the drain of
a clamped transistor from 0 V into reversed operation. The reference
uses ngspice AC at 0.1 nV inside the reversed branch. For NMOS 4.8.3,
16 time ticks after 125 ps, the solver before the reversal fix gave
21.376 µA into the drain supply, versus 28.971 µA expected. The check
requires agreement within 1 pA for either polarity and all four versions.

At a single tick the first stage moves by about 76 aV. At 1 V gate
bias, reconstructing Vds from Vgs − Vgd can round that to zero and
select the opposite derivative. Before the host limiter correction this gave 13.208 µA.
Both GCC and Clang builds now give 28.970853 µA. The regression checks
the first tick as well as 16 and 4096 ticks.

**Host convention.** Mirch owns Newton limiting. The gate limiter
leaves Vgs unchanged. The [host limiter](../../models/bsim4/adapter.c) returns the original
intrinsic drain-to-source difference once. This also preserves drops
that partly survive the subtraction. With Vgs = 1 V, `23a2f1d` reported
222.04 aV for an exactly represented 166.53 aV channel voltage.
In all four ngspice 47 revisions the first call
handles the intrinsic drop. Later calls can handle external contacts.
[The adapter](../../models/bsim4/revision.c) checks that BSIM retained the supplied value.
The external sources are unchanged. [Hidden contact tests](../../models/bsim4/hidden.c)
compare both signs at 7 aV with the corresponding derivative at 58 pV.
The correction requires distinct represented intrinsic terminal
voltages. It cannot recover a difference already rounded away before
the model call.

### At zero body junction bias

BSIM4.5 can also change slope at zero bias on a body junction.
With PERMOD=1 and an explicit zero perimeter, the effective non-gate
sidewall perimeter is negative. The reverse branch skips its contribution,
while the forward and zero-bias branches include it. On an isolated
source or drain body contact Mirch can read the junction capacitance
directly from the diagonal, split the short-step integral at zero bias
and apply equal and opposite charge corrections to both terminals.
Any simultaneous channel reversal uses the remaining derivative change.

The isolated junction must also keep its slope when the opposite electrode
moves. At a drain junction bias of −6.94 aV, moving the source from 0 to
0.5 V changed the slope from 0.55 to 0.05 fF on `23a2f1d`. Reconstructing
Vdbd from Vdbs − Vds had rounded it to zero. At small biases the adapter
now forms both Q and its derivative from the direct contact drop. Replay
with `python3 models/bsim4/check.py out/bsim4.a`. The same test checks
that a 10 fV forward bias gives 1.25 × 10⁻²⁹ C in the positive perimeter
drain example. The earlier result was 1.2490009 × 10⁻²⁹ C.

With `rbodymod=0` both junction charges enter the same bulk row as the
intrinsic channel. The adapter corrects each charge with opposite signs
on its contact and on that row. The area test in [hidden.c](../../models/bsim4/hidden.c)
adds 1 µm² at a time. For a 10 fV bias and 0.5 mF/m², the increment
must be 5 × 10⁻³⁰ C. BSIM4.5 gave 5.107 × 10⁻³⁰ C before the fix.

[One access transistor](../../models/bsim4/recharge.cir) reproduces the effect in a
disconnected SRAM bitline. At `7cf6229`, BDF, trap and SDIRK2 all stalled
just after recharge began at 1.75 ns. Subtracting rounded charges then
dividing by a shrinking timestep amplified the error. All three methods
now deliver about 7.5224 fC, within 0.001 fC of ngspice Gear with a
5 fs step ceiling. Run `make check-bsim4` for both tests.

On `5787dac` the SKY130 TT inverter failed just after 500 ps with a
20.75 pA residual at the PMOS source body contact against a 5.00 pA
limit. The derivative jump had disabled differential charge evaluation,
forcing a subtraction of rounded terminal charges. With the split,
the same checks pass and the 5 ns supply charge is −10.9141 fC.
Replay the strict and mixed model imports with the public process cache
using `python3 tests/model_scope/public.py out/mirch --method auto --show`.

### When the body charge turns around

[One PMOS](../../models/bsim4/body-fold.cir) isolates a failure seen with stacked devices
on synthetic 3.3 V cards. Run it with any of the three integrators.

```sh
out/mirch-models run models/bsim4/body-fold.cir --json tran.method=bdf
out/mirch-models run models/bsim4/body-fold.cir --json Vd.dc=3.46 Vs.dc=3.70
python3 models/bsim4/check.py out/bsim4.a
```

The gate starts a 10 mV rise at 1 ps. At 0.88 V of source overshoot,
BDF on `f2f8c27` stopped at 1.019375 ps and blamed the drain residual.
The body was 117.69 mV above its external contact. Changing just the
private body voltage gives a charge slope of −0.753 fF. Reducing
overshoot to 0.40 V at the same Vds gives −78.12 aC of gate source
charge and finishes with all three methods.

A negative diagonal alone cannot establish a singularity. The
[frozen bias check](../../models/bsim4/hidden.c) samples terminal charges independently
of time integration. Moving the body voltage by −1 and +1 mV with
the four other private charges fixed **increases** body charge by
3.37 and 3.40 zC. Combining the five private KCL rows to eliminate
the other four voltage rates leaves a body coefficient below
10⁻²¹ F and a positive 5.73 mA drive, calling for decreasing charge
near this local minimum. This is evidence for a fold on the sampled
trajectory. It does not establish uniqueness or exclude another
trajectory through the earlier forward bias.

There is an independent way to see the fast mode. In ngspice 47, set
27 °C, replace the gate drive with `Rg g 0 10k` for DC bias and run
`pz g 0 m1#body 0 vol pol`. At the higher bias we found a positive
pole at 2.23 × 10¹⁴ s⁻¹, an e-folding time of 4.48 fs. At the lower
bias all three reported poles were negative. With the original pulse
and [Gear settings](../../tests/bdf/edges/README.md#reference-measurements),
the higher-bias run finished 1.15 ps at 100 and 10 fs step ceilings.
It failed before the first stimulus at 5 and 2 fs. The lower-bias
control finished at all four ceilings.

On Newton exhaustion near time resolution Mirch checks the accepted
body slope using both the model derivative and a ±1 µV charge difference.
It can also stop repeated stalls between accepted steps with `E_NEWTON`.
That requires 64 Newton failures at steps no larger than 4096 machine
epsilons times elapsed time within 64 such spans, plus a resolved and
growing body contact drop, a resolved static current and negative slope.
The report includes the original failed row. No charge or contact law
is changed. A coarser step that skips the fast motion can mask the
failure, so check sensitivity to the step grid and the model's bias range.

### Charge diagnostics at an exhausted transient step

Reproduce the four EXA failures on base `fb42859` with the same model
build and cases. The diagnostics use the last accepted bias. They leave
the equations, error codes and acceptance tests unchanged.

```sh
for i in 01 02 21 25; do
    out/mirch-models run tests/exa/cases/"${i}"_*.cir --json
done
```

In **01** the fast gate drive raises the PMOS drain to 2.992 V against a
2.3 V body. Each of the three private contacts obeys a charge balance.
Eliminating the drain and source rates leaves a gate coefficient of
6.52 × 10⁻²¹ F at 263.883 ps with BDF. Moving only the intrinsic drain
by −1 and +1 µV changes this coefficient to +5.99 and −5.98 aF.
The nearly singular local matrix suggests a fold even though all three
diagonal capacitances are positive. This check requires a regular
diffusion block and cannot establish whether another trajectory exists.
All three integrators fail here. With 800 ps edges the run completes.

In **02** and **25** the `capMod=0` expressions for depletion and
inversion can disagree at threshold. In ngspice 47 BSIM4.8.3, for
negative effective body bias, the depletion expression uses the raw
body bias while the threshold uses the effective one. A continuous
piecewise smooth gate charge with bounded derivatives should give
about a tenth the difference when the voltage span shrinks tenfold,
even across a kink. Moving only the intrinsic gate by ±1 and ±0.1 nV
gives −753.25 and −753.27 zC for the PMOS in 02 with BDF, and −21.50
and −21.60 zC for the NMOS in 25 with SDIRK2. The diagnostic requires
agreement within 5% and a gap over 32 times the larger endpoint slope
times the span on both sweeps. This is evidence of a possible jump.
Finite samples cannot rule out a sharp continuous transition between
them. BDF completes 25 but completion alone does not resolve the gate
current impulse. Changing both cards to `capMod=1` or `2` lets both
cases finish and changes the model.

In **21** the ideal amplifiers have gain 1000 and no output rails.
At 10.448 ns, `Ms9` sees 888.05 V intrinsic drain to source and
−11.15 V gate to source despite the 1.8 V supply. When the local
error test stalls at a private node the report includes its device's
intrinsic voltages. Check operating range and initial feedback bias.
The step failure remains open.

## Transients with simultaneous gate, body and diffusion contacts

Use [networks.py](../../models/bsim4/networks.py) with a nominal [FreePDK45
library](../pdk.md#academic-bulk-models) created by `pdk init`.
This replays the gate/body interaction on a symmetric
6T latch, 4×4 array, ring and sampler, and exercises a carry wave on
an eight-bit mirror adder. The experiment replaces the normal 4.5
interpretation of both VTG cards with 4.8.3 in memory. Each three-digit
mode selects RGATEMOD, RBODYMOD and RDSMOD in that order. The full
Cartesian product has twelve combinations, including 011, 101 and 301.
The installed library stays unchanged. The comparison tests numerical
behavior on these coefficients, with no claim of physical calibration.

```sh
python3 models/bsim4/networks.py out/mirch out/free45/process.lib \
    --mode 000 311 --circuit latch array ring sampler adder --method auto bdf \
    --ngspice "$NGSPICE" --report > out/contact-sweep.jsonl
```

Omit `--mode 000 311` to run all twelve. The optional ngspice 47 check covers
the ring, sampler and adder. The [SRAM checks](../../tests/bdf/README.md)
instead require symmetry until access and the expected write polarity.
The mirror adder receives 0x55 and 0xaa at 1 V. Its carry input rises
from 50 to 60 ps. The nine outputs must encode 255 at 25 ps and 256
at 500 ps, within 50 mV of each predicted rail.

On the integrated changes from `23a2f1d`, all 120 automatic and explicit
BDF checks passed. Automatic dispatch chose BDF throughout, so the
agreement of the 60 pairs tests dispatch. Across twelve modes, the
largest differences against ngspice Gear with a 50 fs step ceiling
were below 1 fs for the third rising ring edge and the carry edge,
and below 0.89 µV for the sample at 200 ps. Both solvers use Berkeley device
equations. These differences do not bound the integration error.
In modes 000 and 311, changing the reference ceiling from 200 to 50 fs
moved the carry by up to 15 fs. With the tighter ring settings the
ngspice 000 adder stopped at the 60 ps source corner. The adder check
uses the separate settings in `reference()` and rejects incomplete traces.

Elapsed time includes deck generation, process startup, solve and JSON
checks. It excludes the optional reference. In a shared-host run, every
array finished within 0.34 s. The 224-transistor adder took 1.48 to
11.68 s, missing the 1 s goal. Mode 311 took 15,083 accepted steps.
Recheck wall times on an idle machine before drawing speed conclusions.

## Four fingers or four copies

To reproduce the phase difference in Yocto case 37, ground source and
bulk, connect the drain through 500 Ω to 1.2 V and drive the gate at
0.7 V DC with 1 V AC. Use `l=180n` and an NMOS card with `level=54
version=4.8.2 vth0=0.35 toxe=2.5n u0=0.04`. At `9b484b9` the 1 GHz drain
phase was 177.031707° with four fingers and 176.756808° with four
independent 1 µm devices.
Specifying 1.2 µm² area and 6 µm perimeter per terminal in total gave
176.821573° for both. Mirch and ngspice 47 agreed at this precision.
They share the device equations. Actual layout dimensions and process
cards determine whether those synthetic geometries apply.

## Noise comparison

Starting from `e989348`, 36 two-transistor circuits exercised both
polarities and orientations at four temperatures, with distinct biases
sharing one setup. Across ten frequencies from 100 Hz to 100 GHz,
the largest relative difference against ngspice 47 was 7.29 × 10⁻⁹
for the compared device powers and 3.36 × 10⁻⁷ for total input and
output powers, rounded up. The hosts use slightly different Boltzmann
constants for external resistors. Independently, KCL requires the
output voltage power from each transistor source to equal its supply
current power times (470 Ω)². The high end of the frequency grid
stresses phase handling beyond the useful bandwidth of some cards.
These checks cover the specified model equations. They do not establish
the accuracy of a process noise fit or an integrated RMS estimate.

## Evidence and failure cases

Set `NGSPICE` to the ngspice 47 executable for circuit checks. Both programs
use the same underlying device equations. These tests can expose errors in
assembly, dynamics and measurements. Independent equation validation remains
open.

```sh
python3 models/bsim4/check.py out/bsim4.a --ngspice "$NGSPICE"
python3 models/bsim4/circuits.py out/mirch-bsim4 "$NGSPICE" --report
```

- The C adapter evaluates nonlinear terminal charge and a static Norton
  stamp at the supplied bias. Each row depends only on voltage differences,
  including junction GMIN. It evaluates `Gv − rhs` relative to the voltage
  of that row. A 0.1 Ω contact at 1.4 V would otherwise have to subtract
  two rounded products of about 14 A to reconstruct the contact current.
  At 1 rad/s the imaginary AC stamp gives `dQ/dV` for this quasi-static
  device. Resetting the previous drain voltage avoids a bias-order rounding
  difference of about 10⁻³¹ C. The solver owns all accepted history.
  BSIM4v6 omits charge during a DC sweep. A second, small-signal
  initialization pass at that same bias recovers Q for that revision.
- [Device checks](../../models/bsim4/check.py) cover 48 NMOS and PMOS bias cases, including
  reversed terminals and −40, 27 and 125 °C. They check all four currents,
  charge conservation, both 4×4 Jacobians against centered differences at
  10 and 5 µV, and all columns of the 1 GHz complex reference stamp.
- [Internal rows](../../models/bsim4/hidden.c) cover 384 configurations across all four
  revisions, both polarities and directions, gate modes 0–3, body modes
  0–2 and contact modes 0–1. They verify KCL, total charge, every
  differential term, structural support and repeatability after changing
  a private bias. An exact 1,024 V common shift must preserve every current
  and charge. Each row of both Jacobians must sum to zero to within 16
  machine epsilons times the absolute row sum. [Terminal comparisons](../../models/bsim4/circuits.py) drive each external
  terminal at 1 GHz with all seven internal nodes active.
- The [gate cycle](../../models/bsim4/gate.cir) tests a charged and discharged seven-node
  internal network for all four revisions. It compares all four
  integrated terminal currents against Gear runs at 0.5 and 0.125 ps
  maximum step and checks terminal balance within 0.01 aC. Gate charge
  at 500 ps is about −12.28 fC. After the return ramp its magnitude must
  be below 0.2 aC. A separate reusable deck changes the number of
  private voltages from two to seven to zero and back to two, comparing
  drain currents with fresh solves after each edit.
- **Small contact drops.** At 1.4 V a 0.1 Ω contact has 2.22 fA between
  adjacent binary64 current estimates. A SKY130 high-threshold PMOS landed
  between them, leaving a 1.103 fA private drain imbalance against a 1 fA
  limit. Direct `.op` and `bias` can [retry in extended precision](dc.md#small-voltage-drops-on-high-rails).
  The evaluator receives source-relative voltages in binary64. The solver
  applies the same Norton stamp to voltage differences formed in extended
  precision before rounding. This recovers small contact drops while
  retaining the original KCL checks. [Circuit checks](../../models/bsim4/circuits.py) move
  a 10 mΩ contact from zero to ±11.375 V and compare all four supply and
  terminal currents to within 1 fA for both polarities and all revisions.
- **Tiny junction charges.** Each isolated source and drain body junction
  has bottom, sidewall and gate-sidewall terms. For reverse biases under
  1 mV, the adapter integrates each existing depletion capacitance
  `C0 (1 − V/φ)^−m` using
  `−C0 φ expm1((1 − m) log1p(−V/φ)) / (1 − m)`.
  At forward biases below 1 mV the integral of the model's linear
  continuation is `C0 V (1 + m V/(2φ))`. The adapter applies the
  opposite correction to the contact charge to preserve balance.
  At 10 fV the direct power difference returned −1.24415 × 10⁻²⁹ C
  for a test drain whose zero-bias capacitance predicts −1.25 × 10⁻²⁹ C.
  [The test](../../models/bsim4/hidden.c) checks 10⁻¹² relative accuracy for both polarities
  and all four revisions. This matters when a nearly unbiased transistor
  reverses direction. In a 0 °C slow-corner SKY130 NAND, a 6 nV initial
  drain bias forced the first step of an input ramp down to attoseconds.
  The original cancellation error prevented convergence at a 10 nV
  absolute tolerance. The reformulation resolved that same launch with
  the original Newton and charge checks.
- **BSIM4v5 slope discrepancy.** Run
  `"$NGSPICE" -n -b models/bsim4/body-slope.cir` in ngspice 47. The real
  drain supply current response for bulk drive is −235.622050555 µS.
  A centered 10 µV DC perturbation gives −235.631822623 µS. Changing
  the card to 4.8.3 gives −235.643402090 µS by either path. Mirch uses
  the selected evaluator's AC linearization. The 4.5 body and intrinsic
  source columns have separate finite-difference limits in the test,
  0.011% for conductance and 0.25% for capacitance. Other columns and
  revisions retain the tighter 0.001% relative term.
- [Circuit checks](../../models/bsim4/circuits.py) compare the mirror at matched and unequal
  drain bias and verify its AC output admittance against a DC slope. With
  100 µA reference current, the simulated gate bias is 0.95051925 V and
  the output at 0.8 V draws 95.85622 µA. Matching drain voltages restores
  100 µA within 1 pA.
- A 1 fF load lets the inverter swing above and below the supply rails.
  Drain/source reversal can leave charge continuous with a jump in its
  slope. Shrinking the timestep to eliminate the resulting supply-current
  jump stalled near 500 ps. Mirch controls the charge error over that step.
  The test checks both 0.6 V crossings, extrema and supply charge for 2
  and 4 µm PMOS widths, with respective limits of 0.25 ps, 1 mV and
  0.025 fC. It refines Mirch separately and compares against ngspice
  Gear transients at maximum steps of 0.5 and 0.125 ps. Repeating with
  `--reference-step 0.25p` exposed an ngspice 47 timestep failure at
  2.05 ns for the 2 µm case. The check propagates such failures.
- ngspice's measurement transcript rounded the times to six significant
  digits. The comparison uses 17-digit accepted samples, linear interpolation
  and trapezoidal integration. On the development run at Mirch `3259ff9`
  with these adapter changes, the largest differences from the finer
  ngspice run across both widths were under 0.24 fs, 11 µV and 0.00025 fC.
  Those differences include reference error.

## Worker measurements

[Plan checks](../../models/bsim4/plan.py) compare repeated source and width edits against
fresh solves of a chain spanning all four revisions, with alternating
body resistance. Tests with 15, 16, 1,023 and 1,024 devices flank both
thresholds. On Linux each fresh check runs on one allowed CPU. Cached
batch sessions use both a two-CPU mask and the normal allowed set.
The [direct comparison](../../models/bsim4/plan_test.cpp) checks every current, charge,
KCL scale and derivative entry bit for bit. It injects two nonfinite
biases on different devices and verifies deterministic diagnostics,
recovery and safe handling of reordered model handles.
An optional `--deck FILE` times complete fresh solver invocations in
alternating order and compares all non-timing statistics and results.
[Worker measurements](../../models/bsim4/workers.md) include CPU cost, peak memory, host
contention and a replay on connected SKY130 designs.

`--batch --reuse` retains up to 32 such contexts inside one deck
snapshot. Eligible source and passive edits retain an already prepared
layout. A BSIM4 geometry edit always triggers binding, including new
bin selection and private node allocation. Reusing a device setup across
bindings requires exact revision, polarity, W, L, temperature,
instance arguments and ordered numeric card fields. A model name alone
cannot identify a setup. A changed file or include replaces the entire
workspace. Model setup diagnostics are emitted when a context is built.
[Session checks](../../models/bsim4/circuits.py) compare fresh and reused drain currents
across geometry-bin changes, mobility and temperature sweeps, rejected
layout edits, private-node changes and eviction after 40 temperature edits.

To replay a source sweep, use the public [SKY130 input cache](../../bench/pdk/README.md)
and a fresh output directory.

```sh
python3 bench/pdk/check.py "$cache" --suite mirror --emit-only \
    --report out/mirror-inputs.jsonl --emit out/mirrors
python3 models/bsim4/reuse.py out/mirch-bsim4 \
    --mirror out/mirrors/0000_mirror_tt_0mV_mirch.cir --repetitions 6
```

The replay checks 600 edits of Vcopy from −7 through +7 mV against
fresh solves at all 15 voltages. A development run interleaved three
versions in alternating order. At `2cae459` the six-run median was
74.37 ms (73.76–74.96). Retaining setups at `e0b0bea` took 61.37 ms
(60.34–62.10). Retaining the bound layout on source edits took 20.35 ms
(19.36–22.32). Each run reads and writes the generated deck, creates
the batch, launches one process and decodes all answers. Download and
corner extraction are outside the interval. These timings compare
Mirch implementations on the same machine.

For the synthetic coincident-bias experiment, run the same script with
a transistor count.

```sh
python3 models/bsim4/reuse.py out/mirch-bsim4 --count 16384
python3 models/bsim4/reuse.py out/mirch-bsim4 --count 16384 --biases 5
```

The script checks each device against a separate solve, reverses the order,
and revisits a bias after a 1 pV change. Pass several executable paths to
interleave them. Each timed run includes deck generation, a new process and
result decoding from a warm Python driver. This is an implementation
experiment. For the same solver sources at `3259ff9`, substitute
[bsim.cpp](../../src/bsim.cpp) and [adapter.c](../../models/bsim4/adapter.c) from the revisions
below to isolate each change. GNU C++ used the Makefile defaults and GCC
compiled the adapter with `-O2`.

| Adapter and setup revision | 16,384 parallel NMOS, four biases, seven-run median (range) | Peak child RSS |
|---|---:|---:|
| `3259ff9` individual setup | 177.81 ms (174.97–185.65) | 258,416 KiB |
| `82a232e` shared setup | 37.58 ms (36.71–38.70) | 16,112 KiB |
| `70a5ffb` shared setup and exact bias reuse | 17.02 ms (16.03–19.38) | 15,852 KiB |

All three returned −1.0057001617147523 A into the supply. RSS came from
separate `/usr/bin/time -f %M` runs on the same deck. The small difference
between the last two memory results can reflect measurement variation.
A cyclic sequence of five biases evicts every imminent hit from a four-slot
FIFO (`7443ade`). Deterministic scattered replacement reduced that median
from 38.58 to 25.62 ms. With a unique bias on every call the cache still
costs comparisons and copies. Count those misses on a target circuit
before increasing the cache size.
