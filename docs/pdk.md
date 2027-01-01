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

Use `pdk init` for a new project. The [SKY130 benchmark](../bench/pdk/README.md)
uses its own checkout layout. The [ASAP7 cell examples](../examples/asap7/README.md)
generate their own includes. The [small SKY130 reader example](../examples/mi/sky130/README.md)
selects a limited set of bins. Follow each replay's setup instructions
before using its decks. For your own files, start with a [local profile](#keep-a-local-process-with-your-project).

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

## Check a SKY130 wire and MIM load

Will the far end reach 1.71 V within 500 ps of the input midpoint?
Start with the [settling example](../bench/pdk/settle.mi). It uses a 50 Ω
driver, 240 µm of metal 1 and a 20 × 18 µm MIM capacitor. The core build
can fetch and run this project without any MOS models.

```sh
m=out/mirch
cache=out/sky130-sources
"$m" pdk init sky130 out/analog --analog-only --all-corners --fetch --cache "$cache"
"$m" run out/analog/settle.mi
"$m" run out/analog/settle.mi fab.section=hh width=285nm
"$m" sensitivity out/analog/settle.mi fab.section=hh --wrt width --json
"$m" pdk verify out/analog --cache "$cache"
```

The 240 nm wire reaches 1.73537 V at TT and only 1.65845 V at HH.
At HH, 284 nm misses by 270 µV and 285 nm clears by 601 µV.
[Check the poles, gradients and device comparisons](../bench/pdk/SKYFAMILY.md#wire-settling).
This is a lumped design exercise. It does not establish layout legality
or production margin.

Use `--analog` instead of `--analog-only` to include the BSIM4 families
and start with `inverter.mi`. Either option adds four foundry sections.
In LL, HH, HL and LH the first letter selects resistance, the second
selects capacitance, and the transistors use TT. TT, SS, FF, SF and FS
use typical interconnect. Without `--all-corners`, select one section with
`--corner hh` and use `components fab from "process.inc" spice`.

The same `components` import exposes global model cards and subcircuits.
Use `R` or `C` with a qualified `model=` for the interconnect cards.
Call the MIM, diffusion and PNP wrappers by name to keep the plate
resistance, end junctions and substrate connection. Use physical lengths
such as `w=20um` in checked designs and `w=20u` in native decks. Generated
libraries use SI geometry throughout. The source libraries' global micrometre
scale does not apply.

## Charge an IHP SG13G2 MIM capacitor

This [detector](../bench/ihp/detector.mi) holds the peak of a 450 mV
pulse. A two-cell Schottky array drives the top plate. The 100 kΩ
load discharges it. The core solver can run this design.

```sh
m=out/mirch
cache=out/ihp-sources
"$m" pdk init sg13g2 out/detect --analog-only --all-corners --fetch --cache "$cache"
"$m" run out/detect/detector.mi
"$m" run out/detect/detector.mi fab.section=dio_ff
"$m" pdk verify out/detect --cache "$cache"
```

At 27 °C expect 203.220 mV at 6 ns and 143.730 mV at 11 ns.
Changing only the diode corner to `dio_ff` raises these to 213.245 mV
and 151.058 mV. Use the Schottky model below substrate breakdown.
The export uses an additive 1 fA avalanche current at BV. See the
[parameter mapping and independent checks](../bench/ihp/analog.md).

Use `--analog` for the same six components alongside the fixed-geometry
PSP103VA pair. The combined starter is `inverter.mi`. Independent
`models` and `components` imports let the capacitor and the active
transistors select the same section or separate ones.

### Heat one arm of a divider

`--r3` adds the three R3_CMC resistors to the analog-only library.
The solver needs a separate native module. On Linux x86-64 try

```sh
"$m" pdk init sg13g2 out/heated --r3 --all-corners --build-module --fetch --cache "$cache"
"$m" --osdi out/heated/process.osdi run out/heated/divider.mi
"$m" --osdi out/heated/process.osdi run out/heated/divider.mi upper.sw_et=0
"$m" --osdi out/heated/process.osdi sensitivity out/heated/divider.mi --wrt upper.l --json
```

The upper resistor heats by 2.401 K, moving the tap from 599.999 mV
to 601.657 mV. Increasing its length by 1 nm changes the tap by about
−96.86 µV locally. The model includes a body terminal and a separate
thermal state per instance. Use `--module FILE` for a trusted prebuilt
module. The [cross-build instructions](../bench/ihp/analog.md#other-targets)
cover Windows x64 and Linux ARM64.

## Add SKY130 junctions

```sh
out/mirch pdk init sky130 out/pads --junctions --all-corners --fetch
out/mirch pdk verify out/pads
```

The optional `--junctions` adds eight [level 3 diode](../tests/diode/README.md#process-junctions)
cards alongside the MOS bins. Each corner supplies its own bottom and edge
capacitance factors. Save this as `out/pads/pad.mi` and run
`out/mirch run out/pads/pad.mi process.section=ff`.

```text
models process from "process.lib" section tt
net pad
feed = V(pad, 0, 0.55V)
part = D(pad, 0, model=process.sky130_fd_pr__diode_pw2nd_05v5, area=6[um^2], pj=10um)
bias = op()
current = bias.i(feed)
```

At TT and 27 °C the supply current is about −220.185 nA. Use explicit
geometry. The upstream cards take numeric area and perimeter in µm² and
µm. The adapter converts densities, contact resistance, knee and breakdown
currents together. The equivalent native instance in a **generated** library
uses `area=6p pj=10u`. Raw upstream cards take `area=6 pj=10`.

[Replay the comparison](../tests/pdk/skyjunction.py) with
`python3 tests/pdk/skyjunction.py out/mirch "$cache" --ngspice "$NGSPICE"`.
It checks DC and complex AC at 0.55 V for all eight devices across five
corners and three temperatures against the pinned raw cards. The 120
points exercise forward bias. They do not characterize reverse breakdown.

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
with drawn dimensions in metres, optionally using m, u, n or p.
Bipolar cells have a fixed layout. Each corner defaults independently
to `typical`. MOS allows ff, ss, fs and sf. Passives, `--diode` and
`--bjt` allow ff and ss.

```text
Xwire in mid rm1 r_length=2000u r_width=.5u
Xpoly mid rc bulk ppolyf_u_1k r_length=20u r_width=1u
Xcap rc ref mim_1p5fF c_length=30u c_width=40u
Xtune rc ref nmoscap_3p3 c_length=20u c_width=5u
Xn out rc 0 0 nmos_3p3 w=1.2u l=280n
Xnpn out bias 0 sub vnpn_10x10
Xpnp 0 0 sense vpnp_0p42x10
```

Select junctions by their model name, for example
`D1 pad vss np_3p3 area=6p pj=10u`. Use `--diode ss` independently
of `--res`, `--mim`, `--moscap` and `--mos`. The [device grid](../bench/gf180/README.md#device-grid)
covers these families alongside the five BSIM4 MOS families below.

| Device | Supported names |
|---|---|
| Three-terminal poly | `ppolyf_u_1k`, `ppolyf_u_2k`, their `_6p0` variants, `ppolyf_u_3k`, `npolyf_s`, `npolyf_u`, `ppolyf_s`, `ppolyf_u` |
| Three-terminal diffusion and well | `nplus_u`, `pplus_u`, `nplus_s`, `pplus_s`, `nwell` |
| Metal | `rm1`, `rm2`, `rm3`, `tm6k`, `tm9k`, `tm11k`, `tm30k` |
| MIM | `mim_1p0fF`, `mim_1p5fF`, `mim_2p0fF` |
| MOS capacitor | `nmoscap_3p3`, `pmoscap_3p3`, `nmoscap_6p0`, `pmoscap_6p0` and their `_b` variants |
| Level 3 junction | `np_3p3`, `pn_3p3`, `np_6p0`, `pn_6p0`, `nwp_6p0`, `dnwpw`, `dnwps`, `sc_diode` |
| Vertical PNP, C B E | `vpnp_0p42x10`, `vpnp_0p42x5`, `vpnp_10x10`, `vpnp_5x5` |
| Vertical NPN, C B E S | `vnpn_10x10`, `vnpn_5x5`, `vnpn_0p54x16`, `vnpn_0p54x8`, `vnpn_0p54x4`, `vnpn_0p54x2` |

Try [two emitter current densities](../bench/gf180/README.md#bipolar-devices)
with `mirch pdk gf180 bench/gf180/ptat.cir --cache "$cache" --bjt ss`.
Use one call per physical device. The pinned bipolar wrapper's `par`
enters the statistics and does not multiply the collector current. The
deterministic adapter accepts `par=1 dtemp=0`.

MOS capacitor voltage is the first plate relative to the second. Mirch integrates
the instantaneous capacitance from 0 V to obtain [stored charge](devices.md#nonlinear-charge-and-flux).
Select `--moscap ff` for 0.9× or `--moscap ss` for 1.1× nominal capacitance.
These two-terminal wrappers work with the core binary.

The third terminal retains the substrate capacitance or junctions. Separate
contacts keep their own temperature response. The MIM uses
[differential capacitance](physics-ir.md#five-checks-by-hand) at the instantaneous
plate voltage and the 2 fF/µm² model includes leakage. The host binds
geometry and MIM temperature coefficients once. **Regenerate after changing
temperature, geometry or corner.** A pure capacitive deck records the consumed
temperature in a comment. Resistors and junctions retain ambient temperature.

The pinned `nwp_3p3` has zero breakdown voltage with nonzero breakdown current
and is rejected on use. The adapter reports any knee current disabled by the
pinned ngspice distribution's `1e-28` cutoff. This rule is local to GF180.
Statistics are off and X calls use the wrapper defaults for other fields.
Use a BSIM4 build for MOS devices. The adapter resolves literal calls in one
file. It respects explicit local declarations and does not traverse includes.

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

### Run an unmodified SKY130 HD schematic

For [native decks](hierarchy.md#global-supply-nets), use the original
SPICE file with the [two MOS wrappers](../examples/mi/sky130/hd.inc)
and the same resolved process cards. This [level shifter](../examples/mi/sky130/shift.cir)
reads the high and low supply nets through a parent instance. The cache
path is relative to that deck.

```sh
m=out/mirch
"$m" pdk init sky130 out/shift-native --all-corners --cache out/skyhd-cache --fetch
"$m" pdk cells out/shift-native --cache out/skyhd-cache --fetch > out/skyhd-cells.txt
cp examples/mi/sky130/hd.inc examples/mi/sky130/shift.cir out/shift-native/
"$m" run out/shift-native/shift.cir
```

Expect the 0.9 V crossings at about 1.305 ns and 4.226 ns. The wrappers
apply the upstream micrometre scale once, so `w=650000u` becomes 650 nm.
Use them only for these HD X calls with the published dimensions and
layout defaults. Do not apply them to SI geometry. You can include the
full library in a simulation. Unused empty tap and fill definitions
are legal, and an attempt to simulate one reports `E_SUBCKT`.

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
Closing labels must match when opening or closing the requested section.
A different label on an unrelated inactive section is descriptive only.
The selected body may include other files or reference another section.
Inactive bodies are never loaded as circuits and their include paths
are never opened. The snapshot retains the entire source file, so an
edit to another section can still invalidate a cached import. Missing or
ambiguous selections, cyclic references, nested definitions and declarations
outside the sections fail explicitly. Put shared material in a separate
file and include it from each appropriate section.

The checked `models` declaration admits model cards, parameters, bin
policies and imports. Native selections use the ordinary deck grammar.
Both support [seeded statistical parameters](native.md#statistical-parameters).
Keep any translation of other vendor expressions, device equations
and simulator commands in an explicit adapter. See the
[section checks](../tests/sections/check.py) for live corner changes,
frozen requests and diagnostics.

### Keep a local process with your project

Start with the [local profile](../examples/mi/local/profile.json) and its
two synthetic level 1 wrappers. The checked example uses a 1.8 V supply
and a 5 fF load. The two subcircuits list their terminals in different
orders and take dimensions in micrometres.

For a statistical wrapper, add `"sampling": "ngspice47"` to the top level
of the local profile. Initialization and verification inspect each selected
corner at seed 0 and record the policy in `process.json`. The generated
library contains `.require_sampling ngspice47`. A run with the wrong
policy stops with `E_STOCHASTIC` even after relocation. Use
`out/mirch run PROJECT/inverter.mi --sampling ngspice47 --seed 17`
or pass `sampling="ngspice47", seed=17` to a Python study.
Use `"sampling": "native"` to require native sampling. Omit the field
to leave the choice to callers. [Sampling scope](native.md#choosing-the-sampling-scope),
geometry bin selection and model version mapping are independent choices.

```sh
m=out/mirch
profile=examples/mi/local/profile.json
"$m" pdk init local out/custom --profile "$profile" --all-corners
"$m" pdk verify out/custom --profile "$profile"
"$m" run out/custom/inverter.mi process.section=slow pull_down.drawn=1.2um --record
"$m" run out/custom/mirror.mi --experiment dc output.drawn=3um
"$m" run out/custom/mirror.mi --experiment small
"$m" noise out/custom/mirror.mi --experiment small --input current --band 1kHz 1MHz 4
```

The mirror holds its output at half the rail. The 10 µA reference sets
a gate voltage of 0.716228 V at nominal and 0.916228 V at slow. Each
NMOS uses two parallel fingers. In saturation with zero channel length
modulation the output supply reads −20 µA for twice the reference width
and −30 µA for three times. The 1 A AC test current makes the magnitude
in amperes numerically equal to the current gain.

- Set `engine` to `MOS1` or `BSIM4` and use a build with that engine.
  Map each corner name to a relative `file` and optional `section`.
  The first is the default. Use `--corner slow` for another initial
  selection. Omit `--all-corners` to lock just one.
- Map each transistor's `d`, `g`, `s` and `b` to the wrapper's pin names.
  Use `w` and `l` for the names of the width and length arguments and
  `units` for their native scales. `1m` means metres. `1um` passes a
  checked 650 nm width as 0.65. If the device cards also need SPICE
  geometry scaling, add `"scale": "1um"`. Omit `length` and both `l`
  mappings for wrappers with fixed length.
- For bare cards omit `units` and `scale`. Set each transistor to an
  object such as `{"model": "nf", "width": "1um"}`. The checked
  [models import](language.md#reuse-model-cards) exposes file-scope cards
  even when the section also declares subcircuits. Always specify the
  supply and physical dimensions with units.
- For a numbered BSIM4 family that needs the
  [ngspice 47 boundary rule](../tests/parser/README.md#follow-ngspice-47-boundaries-for-one-family),
  use `{"model": "nf", "width": "1um", "bin_rule": "ngspice47"}`.
  Set this separately on `nmos` and `pmos`. Initialization writes
  `.bins nf ngspice47` into each selected corner of the generated library
  and checks the binding. For direct checked imports, see the
  [fixed and switchable examples](language.md#set-bin-rules-without-editing-a-library).
  Omit the field to keep the library's own rule
  or Mirch's native default. Duplicate rules fail. This option only
  changes geometry selection and leaves the BSIM4 equations unchanged.
  Inspect the generated device with `mirch inspect inverter.mi` or use
  [recorded bindings](stream.md#sweep-geometry-through-a-model-family)
  to follow named devices across width and corner edits.
- Initialization inspects each selected corner with four distinct nets
  to catch switched body pins even where the example ties body to source.
  This supports directly connected MOS devices, including parallel
  fingers. The profile width means total drawn width, summed across
  fingers with multiplicity. Mirch checks that geometry and each declared
  length against the primitive fields in both starters, including the
  mirror output. The output defaults to twice the NMOS width. Set the
  optional top-level `"mirror_width": "1.5um"` for another ratio or to
  stay inside a model bin. Mirch follows the edit dependencies to catch
  swapped arguments even when width and length are equal. Use a direct checked
  import for internal series nodes, multiple polarities or different
  geometry conventions. Run the circuit to establish convergence.
- Use trusted, readable libraries with relative includes below the profile
  directory. Mirch opens active includes during inspection. It copies
  the original files byte for byte to `inputs/` and inspects the relocated
  library again. No download or compiler is involved. Treat the entire
  project as private when using a private process.
- Keep the profile and originals for verification. The manifest stores
  hashes and relative paths. Verification regenerates the bindings and
  checks both the originals and the project copies. The two editable
  designs stay outside the lock. A relocated project runs offline without
  the originals. Use the design path instead of a frozen `-` request when
  switching to a corner that requires files outside the initial snapshot.

A thousandfold width error in both branches can give the expected
−20 µA. Try changing just `drawn` in the profile's `units` to `1nm`.
Initialization catches the 1 mm total instead of 1 µm before solving.
For a verified project use the [Python interface](stream.md) to check
the actual recorded dependencies of each section, including nested files.

```python
from mirch import ProcessCorners, study

with study("out/custom/mirror.mi", mirch="out/mirch", experiment="dc", record=True) as design:
    corners = ProcessCorners.bind("out/custom", design.ask())
    changed = corners.ask(design.edit("output.drawn", "3um"), "slow")
    print(changed.value("output_current", "A"))
```

### Challenge a plausible current match

After preparing the public source caches above, run the optional
[local comparison](../tests/pdk/local_public.py) with a BSIM4 build.
Pass either cache or both. No downloads are required.

```sh
cache=${XDG_CACHE_HOME:-$HOME/.cache}/mirch
python3 tests/pdk/local_public.py out/mirch --ngspice out/references/bin/ngspice-47 \
    --sky130 "$cache/sky130" --gf180 "$cache/gf180" --show --keep out/local-replay
p=out/local-replay/sky130
out/mirch pdk verify "$p/project" --profile "$p/source/profile.json"
out/mirch run "$p/project/inverter.mi" process.section=slow load.value=10fF
out/mirch run "$p/project/mirror.mi" --experiment dc process.section=slow output.w=975nm
```

Use a new directory for `--keep`. Omit it to discard the temporary projects.
The profiles and active electrical inputs are sufficient for offline replay.
Keep these copies of third-party files outside version control.

The SKY130 test uses the original 1.8 V NMOS and high-threshold PMOS
wrappers and their nested files with micrometre arguments and geometry
scale. For GF180 the [pinned adapter](../bench/gf180/gf180.py) evaluates
the deterministic cards. The test wraps those cards with the verified
layout defaults. ngspice 47 receives the original X calls in both cases.
The GF180 statistical library itself needs separate handling.

| Process and edit | Fall | Rise | Delivered charge | Output source current | 1 MHz current gain |
|---|---:|---:|---:|---:|---:|
| SKY130 TT, 5 fF, 2× width | 30.355 ps | 56.305 ps | 10.914 fC | −18.959 µA | 1.811 |
| SKY130 SS, 10 fF, 1.5× | 57.249 ps | 124.805 ps | 20.221 fC | −21.021 µA | 1.851 |
| GF180 typical, 5 fF, 2× | 36.781 ps | 39.280 ps | 25.969 fC | −25.875 µA | 2.228 |
| GF180 SS, 10 fF, 1.5× | 63.558 ps | 67.647 ps | 43.091 fC | −17.977 µA | 1.606 |

The first three measurements use the inverter. The mirror uses 10 µA
at the reference and half the supply at the output. **Removing the
GF180 wrapper defaults** changes the nominal mirror output by less than
1 pA. It moves falling delay to 41.018 ps and delivered charge to
30.158 fC. A DC check alone misses the geometry error.

Local BSIM4 starters explicitly select BDF. On the initial implementation
based on `47fcc29`, forcing `tran.method=auto` on the SKY130 TT example
stopped at 500 ps with a body current residual of 20.75 pA against a
5 pA limit. The [junction charge fix](history/bsim4.md#at-zero-body-junction-bias)
also lets the [mixed-library replay](../bench/verify/README.md#model-scope-in-a-mixed-library)
run with the default method. With BDF, all eight edge times agreed within 0.4 fs with
linear interpolation of ngspice's accepted points at 0.5 ps maximum
step. Supply charge agreed within 0.001% with trapezoidal integration.
The measurements cover just these four cases at 27 °C.

The test also compares signed DC currents, AC gain and four sampled
one-sided output current noise densities from 1 kHz to 1 MHz. The
SKY130 TT value at 1 kHz was 4.503 × 10⁻¹⁹ A²/Hz. Both implementations
warned about resetting contact conductances during the SKY130 noise
calculation. Its stability report was unknown. Agreement checks
bindings and shared device equations, leaving stationary operation and
silicon accuracy open.

One offline run from an empty project took 0.21 s for SKY130 and 0.10 s
for GF180 through source preparation and initialization. The six recorded
stream requests per kit took another 0.22 s and 0.090 s respectively,
including startup and result decoding. Two Python studies per kit took
0.31 s and 0.15 s. Each opened a corner, asked for DC, resized the mirror
for DC and AC, then restored the initial DC result. These timings exclude
reference runs, verification, saving the projects and noise. The file
cache was warm.

## What the adapters cover

| Kit | Process choices | Device scope and engine |
|---|---|---|
| `sky130` | tt, ss, ff, sf, fs and [analog options](#check-a-sky130-wire-and-mim-load) ll, hh, hl, lh | Eight [SkyWater families](../bench/pdk/SKYFAMILY.md), 807 BSIM4 cards per corner. Regular, low and high threshold options, high-voltage devices and a native device with discrete sizes. |
| `gf180` | typical, ff, ss, fs, sf | Five [GF180MCU families](../bench/gf180/README.md), including 3.3 V and 6 V, with 36 BSIM4 cards per corner. Use [pdk gf180](#bind-gf180-resistors-capacitors-and-transistors) for mixed passive and MOS decks. |
| `asap7` | tt, ss, ff | [Four threshold options](../bench/asap7/README.md) of each polarity, BSIM-CMG 107. This is a [predictive research kit](https://asap.asu.edu/). Use fin counts. |
| `sg13g2` | tt, ss, ff, sf, fs | [IHP PSP103VA](../bench/ihp/README.md) low-voltage pair. The card equations depend on geometry. Widths are fixed at 1 µm NMOS and 2 µm PMOS, both 130 nm long. Other sizes require regeneration. [Analog devices](#charge-an-ihp-sg13g2-mim-capacitor) have separate diode, PNP, plate and resistor corners. |
| `freepdk45` | nom, ff, ss | Four MOS pairs, including thick oxide. Requires `--ngspice47`. |
| `ptm-22hp` through `ptm-130` | nom | Nine bulk model sets. Each has its own nominal NMOS and PMOS. Requires `--ngspice47`. |

`pdk list --json` reports the available adapters, input families and
required engines. Use `--version --json` to check the engines in the current
executable. A kit name alone says nothing about models outside this table.
The generated corner libraries exclude random process draws. Use the
[original GF180 statistical library](../bench/gf180/README.md#does-mismatch-shrink-as-the-square-root-of-area)
to sample that process. Coverage excludes layout checks, extraction,
foundry qualification and arbitrary wrapper programs. A generic PDK directory or a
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

On Windows x64 and Linux ARM64 or x86-64, `--module FILE` can install an existing
generic library instead of running the compiler. For example, after
[preparing the ARM64 libraries](models.md#linux-arm64), run on ARM64

```sh
out/mirch pdk init asap7 out/fins --module out/arm64/bsimcmg_107.osdi --all-corners --fetch
out/mirch pdk init sg13g2 out/ihp --module out/arm64/psp103.osdi --all-corners --fetch
out/mirch pdk verify out/fins
out/mirch --osdi out/fins/process.osdi run out/fins/inverter.mi process.section=ss
```

For Windows, [cross-compile the module](../packaging/maintainers.md#windows-x64)
on Linux using `--model cmg107` or `--model psp103`. Transfer the resulting
files to Windows. With the wheel active, try

```powershell
mirch pdk init asap7 fins --module .\bsimcmg_107.osdi --all-corners --fetch
mirch pdk verify fins
mirch run fins\inverter.mi --osdi .\fins\process.osdi process.section=ss
```

`init` checks the native format and the expected module digest for the
selected process and architecture before copying the bytes. If using a
different build, supply `--module-sha256 HASH` from a trusted builder to
`init` and again to `verify` or `cells`. Mirch never takes that pin from
the project's editable `process.json`. These commands check the bytes
without loading the library. Only run a solver with code you trust.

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

If a trusted host's linker or LLVM library produces different bytes, add
`--local-build` to `pdk init --build-module` and to later `pdk verify` or
`pdk cells` commands for that project. This works for ASAP7 and SG13G2.

```sh
out/mirch pdk init asap7 out/local-rvt --build-module --local-build --fetch
out/mirch pdk verify out/local-rvt --local-build
out/mirch --osdi out/local-rvt/process.osdi run out/local-rvt/inverter.mi --record
```

Initialization records the output digest in `process.json`. Local verification
rebuilds offline from pinned inputs and compares that digest with both
`process.osdi` and `process.json`. It executes the verified compiler and
never loads the project module. Retain the same toolchain and inputs,
including `--sources DIR` if used. A changed toolchain may require a new
project. Without the switch, verification still requires the release
module. Passing `--osdi` explicitly always authorizes native code execution.

The [round-trip checks](../tests/pdk/roundtrip.py) generate each corner in
a new directory, change the load, compare both edges, check the simulation's
library hash and reject tampered libraries even if the local manifest was
also edited. This tests the workflow. For physical comparisons use the
individual adapters' reference checks. Mirch and ngspice can share device
equations, so agreement between them cannot establish silicon accuracy.

### Compare builds across machines

The [optional module sweep](../tests/pdk/modules.py) starts a fresh solver
for every process corner at 248.15, 298.15 and 373.15 K and 2, 5 and 15 fF.
For these inverters both delays and the energy drawn should increase with
load. The test also checks rail settling, supply charge and model identity.
After the two `--module` examples above, run

```sh
cache="${XDG_CACHE_HOME:-$HOME/.cache}/mirch"
python3 tests/pdk/modules.py out/mirch asap7 "$cache/asap7" --module out/fins/process.osdi --sweep >out/asap7.json
python3 tests/pdk/modules.py out/mirch sg13g2 "$cache/sg13g2" --module out/ihp/process.osdi --sweep >out/sg13g2.json
```

Match `library_sha256` and compare each point by section, temperature and
load. The module and solver hashes identify the native builds. On revision
`4020a1b` with GCC 13, the largest x86-64 versus ARM64 delay difference
across all 72 points was 0.083 fs. Relative to x86-64 the largest differences
were 2.13 ppm in delay and 0.344 ppm in energy. These observations check portability
for two particular builds. They do not bound model error.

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
