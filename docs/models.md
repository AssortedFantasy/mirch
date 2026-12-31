# Device models

For verified process corners and editable designs, see the [PDK guide](pdk.md).

## Choose the executable

Use `out/mirch --version --json` to check the selected build. Plain
`make` follows `out/models/active` after setup. For comparisons,
`make out/mirch-core`, `make dev`, `make bsim4`, `make osdi` and `make models` target
`out/mirch-core`, `out/mirch-dev`, `out/mirch-bsim4`, `out/mirch-osdi`
and `out/mirch-models` respectively. Optional builds need the corresponding
model sources. The [portable launcher](#portable-examples) travels with its bundle.

For a suffixed OSDI build supply `--osdi` explicitly. The path must contain
a slash, e.g. `./bsimcmg.osdi`. The Makefile variable `OSDI` supplies a
module path to checks. The automatic lookup below applies to `out/mirch`.

## Run a mixed circuit

Use `out/mirch` for ordinary circuits and circuits that mix bulk BSIM4
and multigate BSIM-CMG transistors. [Enable the models once](#build-the-example-once)
on a fresh checkout. From the project root, try

```sh
out/mirch run models/mixed/buffer.cir
out/mirch inspect models/mixed/buffer.cir Mfp
out/mirch run models/mixed/buffer.cir Mfp.nfin=7 Mbp.w=2.1u
out/mirch run out/models/buffer.mi --experiment switching step.temperature=233.15K
```

The [two-stage buffer](../models/mixed/buffer.cir) drives a FinFET
inverter from a bulk CMOS inverter. The 0.2 fF coupling capacitor and
device charges feed changes in the output back to the intermediate node.
The baseline driver falls through 0.4 V at about 192.82 ps. The output
rises through 0.4 V at about 220.88 ps. These are absolute crossing
times. The second stage takes about 28.05 ps between those crossings.
See the [reference checks and limits](../models/mixed/README.md).
To start from a chosen bit or launch an oscillator, try the
[charged latch and ring examples](../tests/prebias/README.md#compact-models-without-external-capacitors).

## Edit a checked device

The [checked version](../tests/mi_device/buffer.mi) uses the same four
[model cards](../tests/mi_device/cards/buffer.cir), imported as parameters
with the [checked reader](language.md#reuse-model-cards). It lets us ask
whether a wider FinFET pull-down is worth the change in rising delay
and supply energy. Use `make` after editing Mirch. The build retains the
enabled model families.

```sh
for fins in 3 7
do
    out/mirch run tests/mi_device/buffer.mi --experiment switching \
      dut.fins="$fins" \
      --ask 'up = elapsed(driver_fall, output_rise)' \
      --ask 'down = elapsed(driver_rise, output_fall)' \
      --ask 'receiver_energy = delivered(fin, fin_charge)'
done
```

| Receiver NMOS | Output rising delay | Output falling delay | Receiver supply energy |
|---|---:|---:|---:|
| 3 fins | 28.055 ps | 36.977 ps | 1.5304 fJ |
| 7 fins | 28.555 ps | 27.017 ps | 1.5559 fJ |

These delays run between 400 mV crossings. Energy covers the receiver's
800 mV supply from zero through 850 ps. The driver's supply is separate.
The falling transition improves by about 10 ps. The rising transition
costs about half a picosecond. These figures describe the synthetic cards,
the specified load and that window. Tightening to
`tran.maxstep=250fs tran.rtol=1e-6 tran.atol=1nV` preserved the figures
at the precision shown.

The same file has a 1 GHz small-signal experiment. Compare the two
questions in one stream. A named request reads the complete source and
model cards. The following `-` selects a different experiment against
that frozen source, even if a card has since changed on disk.

```sh
out/mirch --stream --reuse <<'CASES'
drive tests/mi_device/buffer.mi --experiment switching dut.fins=7
gain - --experiment response dut.fins=7
CASES
```

## Shift one transistor's threshold

A MOS instance takes an optional signed `delvto` voltage. A positive
shift usually weakens an NMOS and strengthens a PMOS. For example,
a +8 mV shift moves a Level 1 PMOS from −400 mV to −392 mV.
Use `delvto=8mV` in a checked `MOS(...)` or `delvto=8m` on a native
`M` line. The default is zero. A host can edit a single physical
instance even when the field was omitted.

```sh
out/mirch run tests/threshold_shift/pair.mi left.delvto=-12mV
out/mirch bias tests/bias/mirror.cir Mref.delvto=8m
out/mirch run tests/mi_device/buffer.mi --experiment switching dut.fn.delvto=8mV
```

The first two examples run on the core build. The buffer requires both
compact model families. For a shift `x` and polarity `p` (+1 NMOS,
−1 PMOS), Mirch binds the following device inputs.

| Model | Per-instance change |
|---|---|
| Level 1 | Add `x` to signed VTO on the device's own copy of the card |
| BSIM4 | Native DELVTO = `x` on the selected card's instance |
| BSIM-CMG 107 and 111 | Native DELVTRAND = `-p*x` because the equation adds it to gate overdrive |
| PSP103VA | Native DELVTO = `fixed_delvto + p*x` on the main channel, retaining any wrapper offset |

The card, bin, terminals and gate drive stay fixed. Compact models
evaluate their own current and charge equations. A DC source on the
gate can change leakage and capacitive feedthrough differently.
`bias --json` reports a nonzero shift in volts. Level 1 `vth` still
uses the model's polarity-normalized convention and includes body
effect. Choose the distribution and any correlations in the host.
See the [paired-device checks](../tests/threshold_shift/README.md)
for independent host bindings and cache checks.

## Try one family

The same executable runs either of the synthetic single-stage examples.
The decks use different supplies, input pulses and device geometries.
Read `results.fall_time.value` and `results.rise_time.value` in seconds.

| Example | Output falling | Output rising | Change one parameter |
|---|---:|---:|---|
| [Bulk BSIM4 4.8.3](../models/bsim4/inverter.cir) | 575.047 ps | 2118.625 ps | `out/mirch models/bsim4/inverter.cir Mp.w=4u` |
| [FinFET BSIM-CMG 111.2.1](../models/osdi/inverter.cir) | 114.437 ps | 421.186 ps | `out/mirch models/osdi/inverter.cir Mp.nfin=9` |

The FinFET change increases the PMOS from five to nine fins. The falling
crossing moves to about 114.913 ps. Inspect the changed geometry or run
your own deck with the same solver.

```sh
out/mirch inspect models/osdi/inverter.cir Mp.nfin=9
out/mirch models/osdi/sheets.cir
out/mirch models/bsim4/mirror.cir
```

The examples run offline on GNU/Linux. At the first level 111 card, Mirch loads
`out/models/ng/bsimcmg.osdi` alongside the running executable. Mirch verifies
its pinned SHA-256 first, using the OpenSSL 3 runtime. Ordinary circuits
skip this load. To select a different trusted module, use
`out/mirch --osdi FILE run DECK`. A circuit can name a file containing
model parameters. Only the host can select executable code. The
`compare` command also needs Python and OpenSSL 3 for
[source fingerprints](stream.md#pass-a-run-to-another-engineer).

## Load Verilog-A devices alongside MOS cards

Use one `--osdi ./FILE` per **trusted native library**. Loading executes
code before descriptor inspection. Only the host selects paths. Explicit
libraries replace the implicit CMG 111 selection, so include its path for
a mixed circuit. Each library may supply several descriptors. A repeated
descriptor name, including a case-only difference, fails the whole load.
A single library keeps the original `record.osdi` object. With several,
`--record` gives an array in command-line order.

With an OSDI-enabled build and OpenVAF Reloaded v24.0.3mob, try

```sh
openvaf-r tests/osdi_generic/cell.va -o out/cell.osdi
out/mirch --osdi out/cell.osdi run tests/osdi_generic/flow.cir
out/mirch inspect tests/osdi_generic/flow.cir --osdi out/cell.osdi --json
out/mirch sensitivity --osdi out/cell.osdi tests/osdi_generic/flow.cir --wrt N1.area
python3 tests/osdi_generic/openvaf.py --openvaf /path/to/openvaf-r
```

A native card selects a descriptor by name. Give every terminal in
descriptor order, then the card name and explicit instance fields.

```spice
.model film osdi module=shunt g=1m c=1n
N1 sense 0 film area=2
```

Here `g` and `c` are model inputs. `N1.area=3` changes just the instance.
The loader checks scalar real and integer values, their scope and module
setup diagnostics. `inspect --json` reports terminal names, private
potentials and flow unknowns. `bias` resolves individual electrical
terminal currents even when several pins share a circuit node. Connect a
zero-volt source in series for a current waveform. Explicit real instance
fields admit fixed-bias numerical partials in the operating point, AC and
transient adjoints. A changed private topology or inconsistent projected
slopes can prevent a derivative. Integer selectors and shared model
parameters stay fixed.

The generic evaluator stamps residual current, charge and both Jacobians
for DC, AC, transient and harmonic balance. It merges descriptor shorts
before allocating private potentials and branch currents. Noise requires
declared independent noise sources. OpenVAF voltage-limiter state slots
are allocated with limiting disabled. Physical memory must be expressed
through charge and circuit unknowns. Use autonomous device laws for HB,
which evaluates Fourier samples at zero simulator time. The DC solver requests a separate static evaluation for
Verilog-A `idt` initial conditions. AC and transient startup with `idt`
can still fail at a singular pivot. Separate hidden history, events, string and vector inputs, and `$bound_step` control are
outside this interface. Thermal potentials share the scalar node equations
and tolerance controls. The bias report uses kelvin, watts and joules
for thermal rows. Ordinary voltage probes retain their voltage labels. Binding a descriptor establishes an equation system.
It gives no assurance that the card is calibrated or that its operating
point exists. See the [independent checks](../tests/osdi_generic/README.md).

## Build the example once

Use Python 3.10+, GNU make, GCC and G++ with C++20 support.
The pinned CMG compiler runs on Linux x86-64. See the separate instructions
for [Linux ARM64](#linux-arm64) and [BSIM4 on Apple Silicon](#apple-silicon).
On Linux x86-64, add Git and explicitly allow the builder to download
missing inputs.

```sh
python3 tools/models.py --fetch -j8
```

This checks both families against the mixed buffer, then enables them
in `out/mirch`. Run `out/mirch --version` to check the selection. The cache in
`out/model-sources` holds a shallow ngspice 47 checkout, the model
source files used from Xyce 7.10.0 and the OpenVAF Reloaded archive.
The builder checks the Git revision before checkout and the selected
source files, compiler and resulting module by digest. It executes
the compiler and smoke-tests the executable with that module.
A later offline rebuild can use
`python3 tools/models.py --sources out/model-sources --rebuild`.
`--fetch` and `--sources` are mutually exclusive. The separate
[process setup](pdk.md) fetches only on explicit request too.

Offline builds look first in `out/model-sources`. If required inputs are
missing, a complete `../mirch-references` tree also works. Give `--sources`
to select exactly one location. To use the default search, run

```sh
python3 tools/models.py
```

To enable just one family, run `python3 tools/models.py bsim4` or
`python3 tools/models.py cmg`. Running the builder without a family selects
both. To reuse an existing verified CMG library for the combined build,
pass `--osdi out/models/cmg/bsimcmg.osdi`.

The [builder](../tools/models.py) keeps verified build inputs under
`out/models/ng` and the selected family in `out/models/active`. Subsequent
`make` runs use these local inputs and the current checkout. A fresh
checkout builds offline with the built-in models alone. To return to
that configuration, remove `out/models/active` and run `make`.

Both the [Python client](stream.md) and subprocesses can use the same
`out/mirch` path. Setup progress goes to stderr and the example's JSON
measurement record goes to stdout. Use `--deck FILE` for another circuit
or `--deck -` for stdin. Paths are relative to the caller. Selecting
`--experiment NAME` requests checked input, including on stdin.

```sh
python3 tools/models.py --deck tests/mi_device/buffer.mi --experiment switching
python3 tools/models.py --deck - --inspect <models/mixed/buffer.cir
```

### Apple Silicon

The experimental macOS setup links BSIM4 into `out/mirch`. Use native
arm64 Python and Git with Homebrew GCC 15 and GNU Make 4 (`gmake`).
Run from the checkout root.

```sh
python3 tools/models.py bsim4 --fetch -j3
out/mirch models/bsim4/mirror.cir
python3 tools/models_check.py
```

For an offline build replace `--fetch` with `--sources DIR` containing
the pinned `ngspice/` source tree. No ngspice installation is required.
Use `gmake -sj3` after editing the solver. Both setup and subsequent
builds use `g++-15` and `gcc-15` by default. Set `CXX` and `CC` in the
environment to choose different compilers.

The checks relocate `out/models/bsim4` and test the four BSIM4 revisions
offline. Keep the kit together on a compatible macOS host with the same
compiler runtime libraries. The OSDI and CMG setup paths require Linux.

### Linux ARM64

For a bulk-only solver, run `python3 tools/models.py bsim4 --fetch`
on the ARM64 machine. This compiles the BSIM4 sources natively.

For FinFETs, the ARM64 solver can use a precompiled library. To make
the three generic libraries, run this **on Linux x86-64** with LLVM
LLD 18 on the path. The [builder](../tools/osdi_arm64.py) verifies
the source and OpenVAF compiler hashes, targets a generic AArch64 CPU
and checks each output against its release hash. Choose a new output
directory. Supply `--sources DIR --ihp-cache DIR` instead of `--fetch`
for an offline build.

```sh
python3 tools/osdi_arm64.py out/arm64 --fetch
```

Copy `out/arm64` to the Linux ARM64 checkout. **On ARM64**, enable
both families and test relocation.

```sh
python3 tools/models.py --fetch --osdi out/arm64/bsimcmg.osdi
python3 tools/models_check.py
```

Only ngspice sources are needed here. For offline setup replace
`--fetch` with `--sources DIR` containing `ngspice/`. The other two
libraries are for [ASAP7 and SG13G2](pdk.md#use-the-corresponding-compiled-model).
The installed solver and portable kit run on their build architecture.

If a trusted builder uses a different linker or CPU target, the output
bytes may differ. The cross-builder's `--local-build` option prints the
resulting hashes while retaining all input checks. To install such a
CMG 111 build, add `--osdi-sha256 HASH` to the ARM64 setup command.
Get the expected hash independently from that builder. OSDI libraries
execute native code. A digest taken from an untrusted download or its
manifest provides no assurance. The installer checks the digest and
ELF machine type before the smoke test, and pins the approved bytes in
the solver. Repeat the explicit file and hash on subsequent installations.

### Recover an interrupted setup

Repeat the setup command to recheck the prepared inputs and portable
files. Mirch can replace missing files and recover the default CMG
module from another verified local copy. If the manifest is missing
from an existing installation, or a file differs from its recorded
digest, save edits elsewhere and repeat with `--rebuild`. This replaces
the portable snapshot after testing it.

An offline `python3 tools/models.py --rebuild` can reuse the pinned inputs
in `out/models/ng` after the original `--sources` directory is gone. If
required inputs are missing or damaged, supply `--sources DIR` and
`--osdi FILE` as needed, or allow downloads with `--fetch`.

### Supply a local source tree

The input directory holds ordinary source snapshots. No simulator
installation or configuration is required. Skip the downloads below for
inputs already available. These commands show how to populate an empty
directory using the public release tags.

```sh
sources=../mirch-references
mkdir -p "$sources"
git clone --depth 1 --branch ngspice-47 https://git.code.sf.net/p/ngspice/ngspice "$sources/ngspice"
```

The BSIM4-only build is ready at this point. For CMG also obtain Xyce and the
[OpenVAF Reloaded compiler archive](https://github.com/OpenVAF/OpenVAF-Reloaded/releases/tag/v24.0.3mob).
Leave the archive packed.

```sh
git clone --depth 1 --branch Release-7.10.0 https://github.com/Xyce/Xyce.git "$sources/Xyce"
curl -fL https://github.com/OpenVAF/OpenVAF-Reloaded/releases/download/v24.0.3mob/openvaf-r-v24.0.3mob-linux-x86_64.tar.gz -o "$sources/openvaf.tgz"
```

For a compiler already on disk, add `--openvaf PATH` to the CMG build.
The builder verifies the archive and extracted executable by SHA-256.
If you have the exact generic library generated by the
[CMG build](../models/osdi/README.md), use `--osdi PATH` instead. That
path skips Xyce and OpenVAF. The combined build still requires the ngspice
device sources and OSDI header. A hash
mismatch means the file differs from the pinned artifact. Rebuild from
the pinned inputs or follow the lower-level model guide for other builds.

### Pin a build on a trusted host

A different system linker or LLVM library can change the output bytes of
the pinned OpenVAF compiler. If you trust this host's toolchain, libraries
and build directory, you can opt into a fresh local CMG 111 build.

```sh
python3 tools/models.py --local-build --sources out/model-sources
out/mirch --record models/mixed/buffer.cir
python3 tools/models_check.py
```

You can also use `--fetch` to obtain the inputs. Each `--local-build` checks
the original source and compiler digests and recompiles. It rejects
precompiled `--osdi` inputs. Both the installed and the portable solver
include the resulting SHA-256 in the executable and check the library on
first use. The example must pass with that binding before activation.
The portable manifest records the result under `artifacts["bsimcmg.osdi"]`.
Editing that file cannot change the executable's pin.

Use `make` for ordinary solver edits. It retains the build setting in
`out/.cmg-sha256`. Protect the build tree just like your compiler and
sources. Running the installer without `--local-build` requires the
release digest again. See [PDK setup](pdk.md#use-the-corresponding-compiled-model)
for the separate CMG 107 and PSP103 workflow.

## What is installed

Use `out/mirch --version`. Append `--json` for one `mirch.version.v1` object.
`sha256` identifies the bytes of the running executable, including
debug data. A launcher reports its `bin/solver` digest. The report works
outside a checkout and includes the compiler, selected interface features
and compiled model support. `models.bsim4` indicates the linked level 54
evaluators. `models.osdi` indicates support for trusted OpenVAF OSDI 0.5
libraries. CMG 107 and PSP103VA require an explicit trusted module. The executable hash excludes that file, the launcher,
Python helpers and system libraries.

Linux hashes `/proc/self/exe` using the OpenSSL 3 runtime
(`libcrypto.so.3`). The macOS build uses CommonCrypto and
hashes the file at the resolved image path. Keep it in place during a run. An unreadable executable or unavailable hash returns
`E_HASH` on stderr with exit code 1. Ordinary solves skip this work.
Check the selected models and executable identity with
`python3 tests/version/check.py out/mirch`.

### Portable examples

Setup also exports a self-contained snapshot under `out/models/` for
the combined build, or its `bsim4/` and `cmg/` subdirectories for the
individual families. Keep its files together on a compatible host. Its
POSIX shell launcher, for example `out/models/mirch`, runs the bundled
circuit by default. A normal `make` leaves this copy frozen.

Each example includes a `manifest.json` with input revisions and file digests.
New builds also record `mirch_source_sha256` for the snapshotted implementation.
Each launcher uses `bin/solver` with the `tools` directory beside `bin`.
The combined installation includes `buffer.mi` and its `cards` directory,
so both the switching and frequency response experiments travel with the
executable. The portable solver verifies and loads the pinned CMG module
on first use. Explicit `--osdi FILE` options take precedence whether they
precede or follow the command. The combined build also supports stationary
[compact device noise](../models/bsim4/README.md#stationary-device-noise)
from BSIM4 and the selected OSDI module in the same AC circuit.

The BSIM4 adapter compiles only the device units against a hosted GNU C
profile. It verifies an aggregate digest over 235 ngspice source and
header files. The CMG adapter uses the OSDI interface header from the
same ngspice revision, plus the eight verified Verilog-A files from Xyce.
No external source tree is modified. Run `python3 tools/models_check.py`
after installation to check the public CLI, Python client, study replay,
module selection, relocation and recovery from a failed rebuild.

See the [BSIM4 revision and card guide](../models/bsim4/README.md),
[CMG device and reference checks](../models/osdi/README.md) and
[synthetic cell checks](../bench/cell/README.md). The UC Berkeley BSIM
Research Group developed both model families. Review upstream terms
before redistributing a linked executable or model. Prebuilt public
packages remain a release goal. Process-specific predictions still
require a suitable process card.

## What compilation buys

A compact model supplies equations. A model card supplies numbers for a particular process. A transistor instance adds geometry and connections. During a solve, the simulator tries terminal voltages and needs currents, charges and their slopes. For example, the slope of drain current against gate voltage tells the Newton solver how strongly a change at the gate affects the drain.

A compiler can turn a Verilog-A description into executable functions and generate those derivatives automatically. [OpenVAF](https://openvaf.semimod.de/docs/help/faq/) does this ahead of time. [ngspice can load the result through OSDI](https://ngspice.sourceforge.io/osdi.html). Mirch could do that work at release time. Compare generated and hand-tuned implementations on accuracy, build cost, portability and [end-to-end time](experiments.md) before choosing. Test whether reusing geometry-dependent calculations pays off when bias changes often but width changes rarely.

## Candidates for comparison

Choose the simplest model that can answer the question. A basic MOS device can expose wiring errors. A claim about a process needs evidence for the actual model revision and options in use. Bulk and multigate coverage can advance independently.

1. **Pin a target.** [BSIM4 4.8.3](https://www.bsim.berkeley.edu/models/bsim4/) covers bulk MOSFETs and includes C source and benchmarks. [BSIM-CMG 112.1.0](https://www.bsim.berkeley.edu/models/bsimcmg/) describes common multigate devices such as FinFETs in Verilog-A. Record source URL, checksums, patches, build flags, card and include hashes, defaults and notices. Check [Berkeley's terms](https://www.bsim.berkeley.edu/agreement-for-bsim-use/) and each package and card separately before redistribution.
2. **Find a matched reference.** Record actual revisions and enabled features in ngspice and Xyce. For example, try CMG 111.2.1 through [Xyce level 111](https://xyce.sandia.gov/files/xyce/Release_Notes_7.9.pdf#page=2) and an independent Verilog-A build in ngspice. Report 112.1.0 coverage separately. A shared evaluator tests integration only. Check equations against an independent implementation or published vectors, following [CMC guidance on comparing outputs](https://si2.org/cmc-releases-coding-standard-guidelines-for-verilog-a-model-code/) where applicable.
3. **Isolate the device.** Sweep bias through cutoff, turn-on and source/drain reversal at several temperatures. Compare terminal currents, charges and operating points with declared absolute and relative tolerances. Check conservation and verify slopes by step-refined finite differences in smooth regions. Preserve the smallest failing card and bias point.
4. **Exercise reuse.** Cross a BSIM4 width bin boundary in both directions and change temperature, then restore the original inputs. Compare every point with a fresh run. Repeat with CMG fin count. Measure [mirror current, loaded inverter rise and fall delays and supply energy](workloads.md). Run the same vectors on scalar and optimized paths across supported targets.

Publish coverage by revision, analysis and option. Track multiplicity, fingers, internal nodes, layout effects, noise, self-heating and non-quasi-static behavior separately. Prioritize further [BSIM families](https://www.bsim.berkeley.edu/models/) by blocked designs, including BSIM-BULK for charge-based bulk modeling, BSIM-SOI for silicon on insulator and BSIM-IMG for independent gates.

## Compatibility decisions

Resolve family and revision explicitly. Keep vendor aliases and defaults in the [selected dialect](interface.md). For an unsupported parameter, identify the instance, include chain, source span, model revision and known remedy. Never silently drop a parameter or load executable extensions on a deck's authority alone.

[XSPICE](https://ngspice.sourceforge.io/xspice.html) adds behavioral blocks and digital events synchronized with analog simulation. Count unique blocked designs per block in the compatibility corpus. Reduce one analog limiter and one mixed-signal feedback loop to tests. Compare clipping, transition times and event order before deciding which blocks translate directly and which require event scheduling.
