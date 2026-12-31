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

For intermediate Newton corrections, [BDF](../../docs/history/bdf.md#predicting-quiet-devices)
and [SDIRK2](../../docs/history/transient.md#predicting-quiet-compact-devices)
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

## Earlier experiments

[Case histories, failure analyses and replay commands](../../docs/history/bsim4.md)
