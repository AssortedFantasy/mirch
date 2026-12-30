# BSIM4 in Mirch

The optional `out/mirch-bsim4` executable links the UC Berkeley BSIM
Research Group's device equations from ngspice 47 into Mirch. Mirch runs
the circuit solver. The [inverter](inverter.cir) and [current mirror](mirror.cir)
use synthetic cards for integration tests. They make no process predictions.

## Build and run

For a new installation use `python3 tools/models.py bsim4 --fetch`
on Linux or [Apple Silicon](../../docs/models.md#apple-silicon). Run
`python3 models/bsim4/portable.py out/mirch` for an offline check.
It sets matched mirror voltages, compares a DC slope to AC gain,
checks noise for all four revisions, measures [junction capacitance](#fingers-and-parallel-copies)
and tests terminal charge balance.

To build manually from a configured ngspice 47 tree, set `NGBUILD` to the directory containing
the unpacked source in `src/` and its out-of-tree configuration in `build/`.
The adapter reads `src/src/spicelib/devices/bsim4{,v5,v6,v7}` and the generated
`build/src/include/ngspice/config.h`. For a fresh build, put the
[ngspice sources](https://ngspice.sourceforge.io/gitaccess.html) at commit
`a80f6e3e95d51534905b1f23410a951802666656` in `$NGBUILD/src`.
The following configuration worked on GNU/Linux.

```sh
(cd "$NGBUILD/src" && ./autogen.sh)
mkdir -p "$NGBUILD/build"
(cd "$NGBUILD/build" && ../src/configure --without-x --without-fftw3 \
    --enable-klu --enable-xspice --enable-osdi CC=gcc CFLAGS="-m64 -O2")
```

An existing configured tree needs only the following commands from the
Mirch root. Make fingerprints the external model sources and headers and
rebuilds the adapter archive when they change.

```sh
make -j4 bsim4 NGBUILD="$NGBUILD"
out/mirch-bsim4 models/bsim4/inverter.cir Mp.w=4u
out/mirch-bsim4 models/bsim4/mirror.cir
python3 models/bsim4/check.py out/bsim4.a
python3 models/bsim4/reuse.py out/mirch-bsim4
python3 models/bsim4/plan.py out/mirch-bsim4
```

The C adapter also exposes `mirch_bsim4_point` in [bsim4.h](bsim4.h).
Pass the same bias vector as `mirch_bsim4_load`, including private nodes.
The evaluator returns its threshold, saturation voltage and intrinsic Vds
in n-channel coordinates. Negative Vds selects the reversed orientation.
The exact-bias cache retains these values beside each terminal stamp,
including when multiple devices share a handle.

The adapter and external C model units use `-O3`. See the
[comparison with the previous build](../../bench/compiler_jit/README.md#compiling-the-exact-model)
and the [charge counterexample](../../bench/compiler_jit/README.md) for a
case where a small voltage change still requires a new stamp.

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
[adapter test](hidden.c) holds every terminal fixed, interchanges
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
See also the [gate-current spectral checks](../../tests/rf/README.md#can-a-resolved-current-pulse-still-give-the-wrong-gain).

## Short ramps

Run `python3 models/bsim4/circuits.py out/mirch-bsim4 "$NGSPICE"`.
The [short ramp test](circuits.py) starts a 15 ps gate transition at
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
found with [differential charge increments](../../tests/transient/README.md#displacement-current-near-a-breakpoint).
The test keeps both distinct times.

### At a source/drain reversal

Crossing zero intrinsic Vds can change the charge derivative abruptly.
Mirch splits the short-step integral at the zero of each device's
linearly interpolated Vds, using contact voltages where present. A
continuous charge can have a derivative jump only normal to that plane.
The tangent agreement test still checks motion along it and the sampled
charge test still applies to every row.

The reversal check in [circuits.py](circuits.py) ramps the drain of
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
leaves Vgs unchanged. The [host limiter](adapter.c) returns the original
intrinsic drain-to-source difference once. This also preserves drops
that partly survive the subtraction. With Vgs = 1 V, `23a2f1d` reported
222.04 aV for an exactly represented 166.53 aV channel voltage.
In all four ngspice 47 revisions the first call
handles the intrinsic drop. Later calls can handle external contacts.
[The adapter](revision.c) checks that BSIM retained the supplied value.
The external sources are unchanged. [Hidden contact tests](hidden.c)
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
on its contact and on that row. The area test in [hidden.c](hidden.c)
adds 1 µm² at a time. For a 10 fV bias and 0.5 mF/m², the increment
must be 5 × 10⁻³⁰ C. BSIM4.5 gave 5.107 × 10⁻³⁰ C before the fix.

[One access transistor](recharge.cir) reproduces the effect in a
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

[One PMOS](body-fold.cir) isolates a failure seen with stacked devices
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
[frozen bias check](hidden.c) samples terminal charges independently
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

Use [networks.py](networks.py) with a nominal [FreePDK45
library](../../docs/pdk.md#academic-bulk-models) created by `pdk init`.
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

## Process cards and geometry

The default executable rejects level 54. The optional build accepts numeric
NMOS and PMOS cards and resolves their keys with the requested revision's
writable parameter table. Here is a self-contained synthetic example.

```spice
Vd d 0 0.8
Vg g 0 1
.temp 25
M1 d g 0 0 nch w=2u l=180n nf=2 m=2 ad=1e-13 as=1e-13 nrd=2 nrs=1
.model nch nmos (level=54 version=4.5 tnom=30 vth0=0.45 u0=0.05 rbodymod=1 rsh=10)
.op
.measure drain i(Vd)
.end
```

| Card version | ngspice 47 evaluator |
|---|---|
| `4.5`, `4.5.0` | BSIM4v5, 4.5.0 |
| `4.6`, `4.6.5` | BSIM4v6, 4.6.5 |
| `4.7`, `4.7.0` | BSIM4v7, 4.7.0 |
| `4.8`, `4.8.0`, `4.8.1`, `4.8.2`, `4.8.3`, omitted | BSIM4, 4.8.3 |

In the pinned ngspice 47 source, `bsim4/b4set.c` checks the `4.8`
prefix before the branches for earlier patches. Mirch accepts only the
spellings above. All listed 4.8 cards run the 4.8.3 equations. Compare
`version` (as declared, empty if omitted) and `evaluator_version` in
`--inspect` devices or `--record` model bindings. For 4.8.0 through
4.8.2, ordinary runs also print the mapping in human output or under
`bsim4_compatibility` in JSON.

Replay the electrical check with
`python3 tests/parser/bins.py out/mirch-bsim4 --ngspice "$NGSPICE"`.
For `version=4.8.0 mobmod=6`, ngspice reports the original declaration
and the 4.8.3 default UA of 1e−15. At VGS = VDS = 1 V, the synthetic
1 µm × 180 nm NMOS draws 245.64045 µA in both hosts. Setting UA to
the earlier branch's 1e−9 reduces this to 2.17311 nA. This checks the
choice of defaults against a shared model implementation.

- Use SI geometry, signed VTH0 in volts, U0 in m²/(V·s) and temperatures
  in °C. Width and length each default to 1 µm. A nonzero LU0, WU0 or
  PU0 allows a U0 intercept outside (0, 1]. In that case the adapter
  checks the fit at the evaluator's effective channel length and
  per-finger width for each device. The corrected value must be in
  (0, 1] before temperature scaling. This prevents an implicit conversion
  from cm²/(V·s) when a geometry edit pushes the fit above 1. Operating
  and nominal temperatures default to 27 °C. The adapter uses 1 pS
  junction GMIN.
- Bind a card by name or provide numbered bins such as `nch.1` and
  `nch.2` with WMIN, WMAX, LMIN and LMAX. Exact names win. Family
  selection uses total W and L after overrides. A bin beginning at a
  shared boundary wins over one ending there. The final upper edge
  is included. Ambiguities and overlapping interiors at the requested
  geometry are errors by default. Add `.bins nch ngspice47` for the
  [ngspice 47 boundary rule](../../tests/parser/README.md#follow-ngspice-47-boundaries-for-one-family)
  on just `nch`. The last matching declaration wins with a strict 1 nm
  endpoint tolerance. Preserve declaration order and check `--inspect`
  against `show`, especially at exactly 1 nm from an edge.
- Supply nonnegative instance distances SA, SB, SD, SC and nonnegative
  SCA, SCB, SCC well-proximity integrals. Negative SA, SB or SD can
  silently suppress the channel stress correction in the underlying
  evaluator. Zero remains a valid explicit setting. NGCON must be 1 or 2
  on the model and on the device.
- The solver adds up to seven private voltage nodes per device for
  contacts, the distributed gate and the body network. It assembles
  their currents, charges and derivatives and shifts all branch probes
  together. The external card's parameter checker runs during setup.
  Diagnostics go to stderr and the checker cannot write `bsim4.out`.
  `--inspect` lists each bound card once under `compact_models`, including
  the linked evaluator revision and supplied parameters. Each device
  lists its parameter overrides and `internal_nodes`.
- The interface supports quasi-static DC, AC, stationary noise and transients
  initialized at the operating point. It excludes NQS charge nodes,
  device ICs, per-instance DTEMP, MULT_* variability and nonnumeric
  coefficients. Supply resolved process cards in Mirch syntax. Use
  explicit operating temperature for the whole deck.

No deck can supply executable code to this adapter. External source and
generated libraries stay outside version control. Review the upstream
file headers, `B4TERMS_OF_USE` and ngspice notices before redistributing
a linked build.

### Fingers and parallel copies

Use `w=4u nf=4` for one 4 µm device with four fingers. Use `w=1u m=4`
for four parallel copies of a 1 µm device. Native and checked MOS inputs
leave omitted `ad`, `as`, `pd` and `ps` for BSIM4 to derive from the layout.
An explicit zero overrides that calculation.

Consider the 4.8.3 defaults in ngspice 47 (`b4set.c` and `b4geo.c`).
With `geomod=0 min=0` the four fingers share diffusions in the order
S–D–S–D–S. Both outer ends belong to the source. With zero DMCG and
DMCI the bottom areas vanish. Each outer end and each gate edge
contributes 1 µm of sidewall at 0.5 fF/µm at zero bias. Each terminal
has four gate edges. The parallel copies also have four outer ends
per terminal.

| Geometry at 180 nm gate length | Drain junction | Source junction |
|---|---:|---:|
| `w=4u nf=4` | 2 fF | 3 fF |
| `w=4u nf=4 min=1` | 3 fF | 2 fF |
| `w=1u m=4` | 4 fF | 4 fF |
| `w=4u nf=4 ad=0 as=0 pd=0 ps=0` | 2 fF | 2 fF |

Run `python3 models/bsim4/portable.py out/mirch-bsim4`. The [check](portable.py)
drives the bulk at 1 GHz, subtracts the current with junction capacitance
densities disabled and divides the remaining imaginary current by
`2πf` for a 1 V drive. It also tests nonzero diffusion lengths and
matched explicit geometry. With the default `permod=1`, positive input
perimeters include the gate edges.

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

## Stationary device noise

Use an [AC circuit with a magnitude probe](../../bench/noise/README.md).
For example, save this input as `out/channel.cir`.

```spice
Vsig in 0 1 ac 1
Rg in g 400
Vdd rail 0 1.2
Rd rail out 470
Mdev out g 0 0 test w=2u l=180n
.model test nmos (level=54 version=4.8.3 tnoimod=2)
.ac freq=1k
.measure vout v(out) mag
```

```sh
out/mirch-bsim4 noise out/channel.cir --input Vsig --contributors --band 100 1e8 121
```

Each revision calls its own ngspice 47 noise evaluator after loading
the DC bias. Mirch captures the source paths, one-sided powers and
relative phases and solves the circuit adjoints. Look for `.id` and
`.1overf` on the intrinsic channel, `.igs`, `.igd` and `.igb` on gate
paths and resistance terms at the model's actual contacts. Zero
contributions can occur with disabled selectors or ideal voltage drives.
Shorted paths drop out. With `tnoimod=1`, BSIM4 may allocate extra drain
and source contacts for the noise job. Mirch binds these before DC on a
private copy. The evaluator warns when it uses its 1000 S conductance
for a zero-resistance contact. With `tnoimod=2` on 4.7 and 4.8.3,
`.corl` includes both the drain and induced gate paths. Their complex
amplitudes add before squaring.

The [OSDI bridge](../osdi/README.md) uses the pinned modules' own
`load_noise` routine. Both hosts in the
[comparison](../noise.py) share the compact device equations. They
assemble and solve the circuits independently. Select the families
available in the build and supply only trusted local module paths.

```sh
python3 models/noise.py out/mirch-bsim4 "$NGSPICE" --bsim4
python3 models/noise.py out/mirch-models "$NGSPICE" --bsim4 \
    --cmg111 "$CMG111" --cmg107 "$CMG107" --psp "$PSP103"
```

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
- [Device checks](check.py) cover 48 NMOS and PMOS bias cases, including
  reversed terminals and −40, 27 and 125 °C. They check all four currents,
  charge conservation, both 4×4 Jacobians against centered differences at
  10 and 5 µV, and all columns of the 1 GHz complex reference stamp.
- [Internal rows](hidden.c) cover 384 configurations across all four
  revisions, both polarities and directions, gate modes 0–3, body modes
  0–2 and contact modes 0–1. They verify KCL, total charge, every
  differential term, structural support and repeatability after changing
  a private bias. An exact 1,024 V common shift must preserve every current
  and charge. Each row of both Jacobians must sum to zero to within 16
  machine epsilons times the absolute row sum. [Terminal comparisons](circuits.py) drive each external
  terminal at 1 GHz with all seven internal nodes active.
- The [gate cycle](gate.cir) tests a charged and discharged seven-node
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
  limit. Direct `.op` and `bias` can [retry in extended precision](../../tests/dc/README.md#small-voltage-drops-on-high-rails).
  The evaluator receives source-relative voltages in binary64. The solver
  applies the same Norton stamp to voltage differences formed in extended
  precision before rounding. This recovers small contact drops while
  retaining the original KCL checks. [Circuit checks](circuits.py) move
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
  [The test](hidden.c) checks 10⁻¹² relative accuracy for both polarities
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
- [Circuit checks](circuits.py) compare the mirror at matched and unequal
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

## What can be reused?

[Setup](../../src/bsim.cpp) shares one handle per distinct revision,
immutable card, polarity, W, L, instance data and temperature in a serial
solve. Each device retains its own internal voltages. Revision-specific
coefficient indices accelerate card validation. The host records every
matrix address requested by the model at setup. Only those slots can be
written, including slots that are zero at the present bias.

A cached evaluation requires bitwise equality of every terminal voltage,
including private nodes. Each lookup checks at most four candidates.
Four or more devices sharing the same setup can use up to 16 sets of
four entries. A hash selects one set and a collision always receives
a full key check. This adds at most 60 entries per handle, about
133 KiB.

For intermediate Newton corrections, [BDF](../../tests/bdf/README.md#predicting-quiet-devices)
and [SDIRK2](../../tests/transient/README.md#predicting-quiet-compact-devices)
may approximate F and Q with the last physical tangent. A prediction
never enters the exact cache or supplies the residual used for acceptance.

## Worker dispatch

A [prepared transient plan](../../src/bsim_team.hpp) records device
coordinates on the first stamp. Later passes write the two derivative
matrices directly into disjoint ranges. Currents, charges and errors
still accumulate in input order.

For transient plans of 16 through 1,023 devices, automatic scheduling
interleaves devices across up to four lanes. Repeated cells can then hit
the same private cache in different copies. Start serially and measure
device evaluation time, excluding setup and the linear solve. Three
consecutive windows above 750 ns per device on average start the workers.
Each window has 32 evaluations, or 16 when each lane would handle at least
16 devices on average. For these [longer lanes](../osdi/README.md#activity-and-cpu-cost),
workers also spin for fewer polls between evaluations before sleeping.
A single scheduling delay cannot trigger all three windows. The threshold is a heuristic and a busy host can still affect
the choice. Larger plans start up to eight lanes immediately. A
[combined team](../mixed/README.md#worker-dispatch) measures both
families together. Plans below 16 devices remain serial.

Use [`--threads N` or `MIRCH_THREADS`](../../docs/stream.md#use-several-cpu-cores)
to set a cap including the caller and skip the timing probe. Explicit
widths use contiguous ranges. Linux CPU affinity further bounds the team.
Each lane has private handles, scratch and caches. The plan verifies
handle ownership after any remapping and falls back to serial operation
if startup fails. Every 128 evaluations the plan compares total elapsed
dispatch time with the sum of individual lane durations. If dispatch
takes at least 90% of that sum, the team sleeps through 128 serial
evaluations before trying again. Consecutive slow windows double the
pause up to 4096 evaluations. This allows recovery after a temporary
scheduling delay.
Compile with `-DMIRCH_BSIM_THREADS=1` to disable BSIM4 workers at build
time. One active solve owns the plan and handles.

[Plan checks](plan.py) compare repeated source and width edits against
fresh solves of a chain spanning all four revisions, with alternating
body resistance. Tests with 15, 16, 1,023 and 1,024 devices flank both
thresholds. On Linux each fresh check runs on one allowed CPU. Cached
batch sessions use both a two-CPU mask and the normal allowed set.
The [direct comparison](plan_test.cpp) checks every current, charge,
KCL scale and derivative entry bit for bit. It injects two nonfinite
biases on different devices and verifies deterministic diagnostics,
recovery and safe handling of reordered model handles.
An optional `--deck FILE` times complete fresh solver invocations in
alternating order and compares all non-timing statistics and results.
[Worker measurements](workers.md) include CPU cost, peak memory, host
contention and a replay on connected SKY130 designs.

`--batch --reuse` retains up to 32 such contexts inside one deck
snapshot. Eligible source and passive edits retain an already prepared
layout. A BSIM4 geometry edit always triggers binding, including new
bin selection and private node allocation. Reusing a device setup across
bindings requires exact revision, polarity, W, L, temperature,
instance arguments and ordered numeric card fields. A model name alone
cannot identify a setup. A changed file or include replaces the entire
workspace. Model setup diagnostics are emitted when a context is built.
[Session checks](circuits.py) compare fresh and reused drain currents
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
[bsim.cpp](../../src/bsim.cpp) and [adapter.c](adapter.c) from the revisions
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
