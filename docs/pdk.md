# Start a design from a process corner

A process design kit (PDK) can include transistor models, cell libraries,
layout rules, extraction data and other technology files. Mirch uses
**the electrical models for specific device families**. Three things have
to agree before the first DC solve.

1. The model implementation supplies the equations for a particular revision.
2. A process card supplies coefficients, sometimes in several geometry ranges.
3. The circuit supplies connections, dimensions, operating conditions and
   layout-dependent quantities. The defaults of a foundry wrapper can differ
   from those of a bare transistor.

The [process tool](../tools/pdk.py) runs outside the solver. It resolves a
selected corner from known files. The resulting text library works in both
[checked designs](language.md) and [native decks](native.md). Neither the
design nor its includes get to run code or select a shared library.

## Make an inverter your own

Start with a [BSIM4 build](models.md). A bare `out/mirch` can prepare
the files. Enable the optional models to run them. A fresh project
directory protects your edits.

```sh
m=out/mirch
"$m" pdk list
"$m" pdk init sky130 out/my-cell --corner tt --fetch
"$m" run out/my-cell/inverter.mi
"$m" run out/my-cell/inverter.mi load.value=10fF pull_down.w=800nm
"$m" inspect out/my-cell/inverter.mi pull_down
"$m" pdk verify out/my-cell
```

Start another directory with `pdk init gf180 out/my-io --corner typical --fetch`
for a 3.3 V circuit. Examine the widths, lengths and **body connections** in
`inverter.mi` before reusing a design at a different voltage. The example
has an ideal input and zero drawn junction areas and perimeters for the
bulk wrappers. It computes both delays, settled levels and energy delivered by
the supply for one cycle. Supply energy excludes the energy of the ideal driver.
The wires and loads of your own design belong in your circuit.

- `process.inc` contains native cards. In a different design, use
  `models process from "process.inc"` and a `MOS` with the qualified model
  name, or use `.include process.inc` and a positional M card. Both paths
  resolve files relative to the referring source. Leave the generated bin
  policy in place. Inspect the selected card at geometry cuts.
- `process.json` records the kit, process corner, revisions, input hashes,
  engine requirement and the exact library hash. `pdk verify` rebuilds the
  electrical library offline and compares **both** files. Change the circuit
  as often as you want. Verification deliberately ignores circuit edits.
  Use [`run --record`](stream.md) to also identify the circuit, solver,
  requested measurements and bound module in an actual run.
- Only `init --fetch` downloads missing pinned files. The default cache is
  `$XDG_CACHE_HOME/mirch/KIT` or `$HOME/.cache/mirch/KIT` when unset.
  Use `--cache DIR` on both `init` and `verify` to select your own source
  directory. Keep third-party inputs, generated cards and modules outside
  version control. A finished design runs offline without its source cache.

## Bind GF180 resistors, capacitors and transistors

Use the same pinned cache as `pdk init gf180`. Start with the
[biased receiver](../bench/gf180/biased.cir) or put GF180 X calls into
a native deck of your own. The command writes a complete deck to stdout.

```sh
m=out/mirch-bsim4
"$m" pdk gf180 bench/gf180/biased.cir --cache "$cache" > "$cache/receiver.cir"
"$m" run "$cache/receiver.cir"
"$m" pdk gf180 bench/gf180/biased.cir --cache "$cache" --mos fs --res ss --mim ff > "$cache/edit.cir"
"$m" inspect "$cache/edit.cir" Xcap.C_cap
```

Supply one literal `.temp` in Celsius. Write each call on one line
with both drawn dimensions in metres, optionally using m, u, n or p.
Each corner defaults independently to `typical`. MOS allows ff, ss, fs
and sf. Passives allow ff and ss.

```text
Xwire in mid rm1 r_length=2000u r_width=.5u
Xpoly mid rc bulk ppolyf_u_1k r_length=20u r_width=1u
Xcap rc ref mim_1p5fF c_length=30u c_width=40u
Xn out rc 0 0 nmos_3p3 w=1.2u l=280n
```

Other supported names are `rm2`, `rm3`, `ppolyf_u_2k`, `mim_1p0fF`
and the other four GF180 MOS families below. Layout, multiplicity and
local temperature offsets use the pinned wrapper defaults. Statistics
are off. The MIM uses [differential capacitance](physics-ir.md#five-checks-by-hand)
at the instantaneous plate voltage. The host evaluates geometry and passive
temperature factors once. **Regenerate after changing temperature, geometry
or corner.** Pure passive decks record the consumed temperature in a comment
and use the default solver temperature for the resulting numeric elements.
Use a BSIM4 build for MOS devices. This command resolves calls in the
specified file. It does not traverse includes or import a general SPICE deck.

## Run one design at several corners

With the [combined build](models.md#build-the-example-once), prepare
one `process.lib` containing every transistor corner of the selected kit.
The command below downloads missing pinned inputs and runs the verified
compiler. See [module setup](#use-the-corresponding-compiled-model) for
trust and offline options.

```sh
m=out/mirch
"$m" pdk init asap7 out/fins --all-corners --build-module --fetch
"$m" pdk verify out/fins
"$m" --osdi out/fins/process.osdi run out/fins/inverter.mi process.section=ss
"$m" --osdi out/fins/process.osdi --stream --reuse --record <<'CASES'
nominal out/fins/inverter.mi
slow - process.section=ss
fast - process.section=ff
again -
CASES
```

For this 700 mV RVT inverter with three fins per transistor and a 5 fF
load, only the transistor model section changes. Delays are relative
to the matching input transition at 350 mV.

| Case | Section | Falling delay | Rising delay |
|---|---|---:|---:|
| nominal | tt | 29.376 ps | 33.854 ps |
| slow | ss | 34.219 ps | 40.177 ps |
| fast | ff | 25.597 ps | 28.962 ps |
| again | tt | 29.376 ps | 33.854 ps |

`--corner` selects the starter's default. The declaration
`models process from "process.lib" section tt` makes `process.section`
available to the caller. Every row starts with that declaration and
the original parameters. Inspect `record.experiment.model_imports.process`
for the resolved section and file, `record.inputs` for the source hashes
and `record.osdi` for the loaded module. The [study runner](../tools/study.md#replay-a-process-sweep)
can save and replay the plan.

Use the same `--all-corners` option with `sky130` or `gf180` and omit
`--build-module` and `--osdi`. FreePDK45 needs an explicit
[compatibility choice](#academic-bulk-models).
In a native deck use `.lib "process.lib" ss`. The
[extracted mux](../examples/asap7/README.md#does-the-answer-survive-a-corner-change)
uses one shared circuit with a small file per section.

## Wire a standard cell by name

Build two checked libraries for the ASAP7 cells you need. These commands
use a [combined build](models.md#build-the-example-once) and a fresh
directory. Rebuild an older installation to pick up the new command.

```sh
m=out/mirch
"$m" pdk init asap7 out/logic --all-corners --build-module --fetch
"$m" pdk cells out/logic MUX2x1 INVx1 --fetch
"$m" pdk cells out/logic MUX2x1 INVx1 --verify
cp examples/asap7/path.mi out/logic/
"$m" --osdi out/logic/process.osdi run out/logic/path.mi plateau=5ps
"$m" --osdi out/logic/process.osdi run out/logic/path.mi
```

The [path](../examples/asap7/path.mi) connects a multiplexer to an inverter.

```text
components cells from "cells-rvt/extracted.mi"
```

```text
mux = cells.MUX2x1(S=select, B=vdd, A=0, Y=mux_out, VDD=vdd, VSS=0)
sink = cells.INVx1(A=mux_out, VSS=0, Y=recv, VDD=vdd)
```

At 5 ps the receiver output crosses 350 mV twice. The last command
uses the default 4 ps plateau and exits 1. The mux reaches 572 mV but
the receiver stays above 423 mV. Change just the import to
`"cells-rvt/schematic.mi"` to see both crossings at 4 ps.
[Compare the measurements](../examples/asap7/path.md) against the
original pin lists in two other simulators.

- Omit the cell names to list all 273 signatures. Use `--json` to read
  the inventory from a script. Use `--flavor lvt`, `slvt` or `sram` for
  another threshold option. Each gets its own directory. Use
  `--name my_lib` for a new selection without overwriting an earlier one.
- The two files share case-sensitive pin names, even when extracted and
  schematic pin orders differ. The generated components expose all pins
  including supply and ground. Edit the circuit, load or stimulus in
  `path.mi`. An internal name such as `mux.MN_inv.nfin` identifies a
  particular transistor. Internal names and finger counts can differ
  between views.
- With `--all-corners`, pass `cells.process.section=ss` to change the
  section for that import. A second namespace has its own setting.
  Each module resolves the project's process library relative to itself.
  A single-corner project works too, with a fixed section.
- `pdk cells` verifies the process before converting. Source files go
  under `cells/` in the ASAP7 source cache. Pass the same `--cache DIR`
  as for `init`. Only `--fetch` downloads missing files. Repeat the same
  selection with `--verify` to check both generated libraries and their
  `cells.json` against those inputs offline. `pdk verify` alone checks
  only the process. Both views retain the source license.

### Keep the body terminals on SKY130 HD

Use the same command with a verified SKY130 project to obtain a
schematic library. The example connects two supplies to a level shifter
and checks whether a pulse returns low before 6 ns.

```sh
m=out/mirch
"$m" pdk init sky130 out/shift --all-corners --fetch
"$m" pdk cells out/shift lpflow_lsbuf_lh_isowell_tap_1 --fetch
"$m" pdk cells out/shift lpflow_lsbuf_lh_isowell_tap_1 --verify
cp examples/mi/sky130/shift.mi out/shift/
"$m" inspect out/shift/shift.mi dut.X5
"$m" run out/shift/shift.mi
```

Read the body of `dut.X5`. It connects to `LOWLVPWR` even though `VPB`
is available. Moving it to `VPB` shifts the rising edge by only 2 ps
but loses the falling edge entirely in this window.
[Try the wiring change and a startup test](../examples/mi/sky130/shift.md).

The [HD reader](../bench/pdk/skyhd.py) supports **425 MOS schematics**
at the [pinned SkyWater revision](https://github.com/google/skywater-pdk-libs-sky130_fd_sc_hd/tree/ac7fb61f06e6470b94e8afdf7c25268f62fbd7b1).
It rejects nine empty fill or tap definitions, `diode_2`, `conb_1`
and `macro_sparecell`. Omit cell names to list the supported pins.
Use `components hd from "cells-hd/schematic.mi"` and
`hd.process.section=fs` with an all-corners project. The high-density
library has no extracted view in this adapter. It keeps the X instance
names and replaces `#` in internal node names with `_hash`.

The first `pdk cells --fetch` here downloads a roughly 78 MiB archive.
The reader verifies it and keeps just `LICENSE` and the 437 SPICE files
under `hd/` in the SKY130 process cache. For offline setup place the
unmodified upstream tree there. The reader checks the sorted list of
file names and hashes against the same pin in both cases. The
generated library includes the license, the source revision and the
wrapper defaults used when converting geometry.

## Bring your own electrical library

When an existing library already uses supported SPICE cards, skip the
kit adapters. Here is a complete local example with a synthetic level 1
MOS transistor. Put the two sections in `views.lib`.

```spice
.lib typical
.model n nmos level=1 vto=.4 kp=200u
.endl typical
.lib slow
.model n nmos level=1 vto=.6 kp=200u
.endl slow
```

Use an explicit section in a checked design. Save the following text in
`bias.mi` next to the library, then run `out/mirch run bias.mi`.

```text
models process from "views.lib" section typical
net drain
supply = V(drain, 0, 1V)
dut = MOS(d=drain, g=drain, s=0, b=0, model=process.n, w=1um, l=1um)
bias = op()
current = bias.i(supply.p)
```

The supply current is −36 µA. Use
`out/mirch run bias.mi process.section=slow` for −16 µA.
The equivalent [SPICE-style](native.md) deck is

```spice
.lib "views.lib" typical
Vd drain 0 1
Md drain drain 0 0 n w=1u l=1u
.op
.measure current i(Vd)
```

Section names ignore ASCII case. A bare `.endl` also closes a section.
The selected body may include other files or reference another section.
Inactive bodies are never loaded as circuits and their include paths
are never opened. The snapshot retains the entire source file, so an
edit to another section can still invalidate a cached import. Missing or
ambiguous selections, cyclic references, nested definitions and declarations
outside the sections fail explicitly. Put shared material in a separate
file and include it from each appropriate section.

The checked `models` declaration admits model cards, parameters, bin
policies and imports. Native selections use the ordinary deck grammar.
Neither mode adds support for arbitrary expressions, random functions,
vendor-specific device equations or simulator commands. If the library
needs special translation, keep that in an explicit adapter. See the
[section checks](../tests/sections/check.py) for live corner changes,
frozen requests and diagnostics.

## What the adapters cover

| Kit | Process choices | Device scope and engine |
|---|---|---|
| `sky130` | tt, ss, ff, sf, fs | Eight [SkyWater families](../bench/pdk/SKYFAMILY.md), 807 BSIM4 cards per corner. Regular, low and high threshold options, high-voltage devices and a native device with discrete sizes. |
| `gf180` | typical, ff, ss, fs, sf | Five [GF180MCU families](../bench/gf180/README.md), including 3.3 V and 6 V, with 36 BSIM4 cards per corner. Use [pdk gf180](#bind-gf180-resistors-capacitors-and-transistors) for mixed passive and MOS decks. |
| `asap7` | tt, ss, ff | [Four threshold options](../bench/asap7/README.md) of each polarity, BSIM-CMG 107. This is a [predictive research kit](https://asap.asu.edu/). Use fin counts. |
| `sg13g2` | tt, ss, ff, sf, fs | [IHP PSP103VA](../bench/ihp/README.md) low-voltage pair. The card equations depend on geometry. Widths are fixed at 1 µm NMOS and 2 µm PMOS, both 130 nm long. Other sizes require regeneration. |
| `freepdk45` | nom, ff, ss | Four MOS pairs, including thick oxide. Requires `--ngspice47`. |
| `ptm-22hp` through `ptm-130` | nom | Nine bulk model sets. Each has its own nominal NMOS and PMOS. Requires `--ngspice47`. |

`pdk list --json` reports the available adapters, input families and
required engines. Use `--version --json` to check the engines in the current
executable. A kit name alone says nothing about models outside this table.
Coverage excludes random process draws, layout checks, extraction, foundry
qualification and arbitrary wrapper programs. A generic PDK directory or a
private model deck cannot be imported by changing the name of a kit.

## Academic bulk models

The [FreePDK45 and PTM cards](../bench/academic/README.md) declare BSIM4
4.0. The `--ngspice47` option explicitly selects the 4.5.0 equations
used for those cards by ngspice 47. Omit the option and setup refuses
the conversion. The library header and `process.json` disclose the
mapping. The manifest also records repeated fields and the values
retained. `pdk verify` regenerates this information along with the cards.

```sh
m=out/mirch
"$m" pdk init freepdk45 out/free45 --all-corners --ngspice47 --fetch
"$m" run out/free45/inverter.mi process.section=ss
"$m" pdk verify out/free45
"$m" pdk init ptm-22hp out/hp22 --ngspice47 --fetch
"$m" run out/hp22/inverter.mi
```

The FreePDK45 starter uses the VTG devices at 1 V. The 22 nm HP example
uses 0.8 V. Each example has a 5 fF load. Treat PTM nodes and high
performance or low power variants as separate model sets. Their intended
geometries and example supply voltages differ. Use `pdk list` to see
the full names. These examples exclude multigate PTM and BSIM3.

## Use the corresponding compiled model

OSDI modules are executable code. Build the expected module from verified
inputs and pass its path explicitly. The default BSIM-CMG 111 library
is a different revision. Put `--osdi` before the command to select the
process module.
With `--build-module`, `init` can fetch the pinned source and compiler
inputs, verify them, execute the verified compiler and check the resulting
module against its expected hash. This path targets Linux x86-64.
`pdk verify` checks the module offline without executing it.

```sh
solver=out/mirch
"$solver" pdk init asap7 out/rvt --build-module --fetch
"$solver" pdk verify out/rvt
"$solver" --osdi out/rvt/process.osdi run out/rvt/inverter.mi
"$solver" --osdi out/rvt/process.osdi run out/rvt/inverter.mi pull_up.nfin=5
```

For this 5 fF example the last edit reduces rising delay from 33.85 ps to
25.60 ps. The delivered supply energy rises from 2.528 fJ to 2.549 fJ. For
a less ideal load, try [ASAP7 standard cells with extracted
parasitics](../examples/asap7/README.md).

Use `sg13g2` in the same initialization command for the IHP low-voltage
pair. Omit `--fetch` to stay offline after the first build. To use existing
build inputs, pass `--sources DIR` containing `openvaf.tgz` and, for
ASAP7, the `Xyce/` checkout. `--cache` selects the PDK input directory
independently. The [offline build guide](models.md) describes the Xyce
7.10.0 source and OpenVAF Reloaded archive. To share a module across
multiple designs, build it separately as follows. Use the full Xyce
checkout from the [manual download steps](models.md) in this example.
The smaller BSIM-CMG 111 cache alone lacks the 107 sources.

```sh
sources=../mirch-references
solver=out/mirch
"$solver" pdk init asap7 out/standalone --corner tt --fetch
python3 models/osdi/build107.py "$sources/Xyce" "$sources/openvaf.tgz" out/cmg107.osdi
"$solver" --osdi out/cmg107.osdi run out/standalone/inverter.mi pull_down.nfin=4

cache=out/sg13-source
"$solver" pdk init sg13g2 out/low-voltage --cache "$cache" --fetch
python3 bench/ihp/build.py "$cache" "$sources/openvaf.tgz" out/psp
"$solver" --osdi out/psp/psp103.osdi run out/low-voltage/inverter.mi
```

The [round-trip checks](../tests/pdk/roundtrip.py) generate each corner in
a new directory, change the load, compare both edges, check the simulation's
library hash and reject tampered libraries even if the local manifest was
also edited. This tests the workflow. For physical comparisons use the
individual adapters' reference checks. Mirch and ngspice can share device
equations, so agreement between them cannot establish silicon accuracy.

## Add a process family

First try a [named section](#bring-your-own-electrical-library). If a
wrapper needs translation, isolate that translation in a reader. A public
kit adapter supplies the following pieces.

1. Identify the exact model equation revision and the external terminals.
   Check the nominal device, a reversed bias and a second geometry against
   an independent simulator using the original wrapper. A parser accepting
   a parameter is insufficient evidence that the evaluator uses it.
2. Follow [the ASAP7 reader](../bench/asap7/cards.py) for the ordinary
   `SOURCES`, `DEVICES`, `CORNERS`, `files` and `library` interface. Keep
   the returned library deterministic, including source order at bin
   boundaries. Give it a trailing newline for section assembly. Unsupported
   features that could affect the result need a diagnostic.
3. Register the starter in [the process tool](../tools/pdk.py), including
   rail, terminal names, dimensions and limits. Include the reader and
   checksum lists in [the installer](../tools/models.py). Keep fetched
   files separate. Preserve explicit opt-in for equation changes.
4. Add the kit to the [workflow check](../tests/pdk/roundtrip.py).
   Compare a standalone card file, a live section, a frozen section and
   the return to the default after a geometry edit. Verify the selected
   section in the run record. Run the [relocation check](../tools/models_check.py)
   after rebuilding the three solver variants.

A replay with local caches can select only the kits under development.
For example, with the caches from `pdk init` at their default locations,

```sh
cache=${XDG_CACHE_HOME:-$HOME/.cache}/mirch
python3 tests/pdk/roundtrip.py out/mirch --show \
    --sky130 "$cache/sky130" --asap7 "$cache/asap7" out/fins/process.osdi
```

## Drive your own experiment

A host script can send a new geometry or stimulus to [the stream](stream.md)
and consume named measurements. For example, an external
[FPGA routing study](../bench/fpga/README.md) builds candidate switch boxes
and scores them in Python. Mirch sees transistors, sources and load networks.
It returns crossings, voltages and charge. The host chooses the next circuit.
An independent [shared select experiment](../bench/pdk/SELECT.md) shows
why the number of active lanes can reverse the decision. A
[generated switch circuit](../examples/coffe/README.md) shows the effect of
recalculating wire parasitics after a width change.
