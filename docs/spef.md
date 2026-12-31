# Simulate routed wires from SPEF

Since 0.3.0, `mirch spef` reads distributed resistance and capacitance,
including coupling to nearby wires. Supply the cell models, loads,
stimulus and measurements in your circuit.
The importer uses Python 3.10+ and the standard library.

## One pair, two arrival times

In the standalone archive, run `bin/mirch run examples/pair.cir`.
From a source checkout, regenerate the wiring first. For an installed
wheel substitute `mirch` for `out/mirch` and skip `make`.

```sh
make -j4
out/mirch spef examples/spef/pair.spef --net 'lane[0]'
out/mirch spef examples/spef/pair.spef --emit pair > out/pair.inc
cp examples/spef/pair.cir out/pair.cir
out/mirch run out/pair.cir
```

In the [testbench](../examples/spef/pair.cir) the second line falls as
the first rises. The receiver crosses 0.5 V at **149.13 ps**. Change
`pulse(1 0` to `pulse(0 1` on Vb. The crossing moves to **79.82 ps**.
Both wires have 1 kΩ series resistance and 100 fF to ground. The
[50 fF between them](../examples/spef/pair.spef) carries no current for
equal motion. With complementary motion the voltage across it changes
twice as fast, doubling the effective time constant from 100 to 200 ps.

The [generated include](../examples/spef/pair.inc) exposes each `*P`
port and `*I` instance terminal in file order. Its comments identify
each pin. For example, `Xbus a y b z pair` connects `a` to A, `y` to
top/rx:D0, `b` to B and `z` to top/rx:D1. Connect your transistor
drains and receiver gates in place of those nodes. Remove the original
ideal connection between each driver and load or it will bypass the wire.

## Insert wiring into a transistor deck

The [two-receiver path](../examples/spef/path.cir) contains ordinary
inverters. Both receivers still say `mid`. The generated include
separates those terminals when the hierarchy is expanded.

```sh
mkdir -p out/path
cp examples/spef/path.cir out/path/
out/mirch spef examples/spef/path.spef --corner typ --stitch wires > out/path/path.inc
out/mirch run out/path/path.cir
out/mirch run out/path/path.cir Xwires.R33.r=2k
```

With ideal wiring (omit the include), both outputs rise through 0.5 V at
150.74 ps. The [extraction](../examples/spef/path.spef) gives these
crossings. The delay difference comes from the two branches of the tee.
The transistor models and stimulus stay fixed.

| RC column | Driver falls | Near output rises | Far output rises |
|---|---:|---:|---:|
| min | 155.09 ps | 227.45 ps | 270.28 ps |
| typ | 156.00 ps | 235.28 ps | 308.97 ps |
| max | 155.44 ps | 237.36 ps | 375.53 ps |

`--stitch NAME` emits the subcircuit **and** its
[checked connections](hierarchy.md#split-an-ideal-net-at-cell-terminals).
Do not add a second X call. Pass `--json` for `include`, `bindings` and
`host_nodes`. Probe `v(Xpath.mid)` at the driver or `v(Xwires.p1)` at
the far gate. The original measurement names and device edit paths still
work. The [test](../tests/spef/stitch.py) compares all three columns to
a manually wired tee and checks that a failed rebind cannot poison reuse.

For a name such as `path/far:A`, the default target is
`Xpath.Xfar.A`. The declared hierarchy divider separates instances.
The last delimiter separates the formal pin. A single top-level port
keeps its testbench node. Otherwise the sole output pin keeps the old net
name, including for existing voltage measurements. Use `--bindings FILE`
to override those choices with JSON. Supply only entries you use.

```json
{
  "nets": {"path/mid": "Xcore.clock"},
  "instances": {"path/tx": "Xcore.Xdrv", "path/near": "Xcore.Xtap"},
  "pins": {"path/far:A": "Xcore.Xload.IN"},
  "cells": {"inv": "inverter"},
  "anchors": {"path/mid": "path/tx:Y"}
}
```

A `pins` entry supplies the full target, including the formal pin.
A `cells` entry translates the expected `*D` type. Use `anchors` for
internal nets without a unique output. Native names are case insensitive.
Map names containing escapes or punctuation outside the native subset
explicitly. Unknown, repeated or unused mapping keys are errors.

```python
from mirch.spef import read_spef

network = read_spef("examples/spef/path.spef", corner="typ").extract()
link = network.stitch("wires")  # also accepts bindings=... and instance=...
print(link.nodes["path/far:A"])  # Xwires.p1
print(link.deck)
```

Stitching needs explicit X instances, one or more instance pins per
net and at most one external port. For a cut with independently driven
external plates use `--emit` and supply the plate voltages explicitly.

For a transistor-level example with public extraction data, see
[which flip-flop captures the new data](../bench/spef/README.md#which-flip-flop-captures-the-new-data).
The first clock input arrives only about 1 ps ahead of the last one.

## Connect dies and an interposer

[Join three SPEFs](spef-assembly.md) at exact pins, choose each die's
corner and account for shared pad capacitance. Try
`out/mirch spef --assemble examples/spef/stack/package.json --stitch link`.
Switching the other lane in reverse moves the receive edge by 403 ps.

## Find a victim and its neighbors

```sh
out/mirch spef chip.spef.gz --list
out/mirch spef chip.spef.gz --net 'req_msg[17]' --json
out/mirch spef chip.spef.gz --net 'req_msg[17]' --net 'req_msg[23]' \
    --boundary ground --emit bus > out/bus.inc
```

These two nets come from the [public GCD example](../bench/spef/README.md).
The [clock example](../bench/spef/README.md#did-every-clock-receiver-make-it)
shows why checking the first receiver can miss seven late pins.
Copy names exactly from `--list`. SPEF spelling, including backslashes,
hierarchy and case, distinguishes nets. The reader expands `*NAME_MAP`
references such as `*42:A` using the declared `*DELIMITER`. It generates
short local identifiers to avoid SPICE name collisions.
Internal connections use [explicit local names](hierarchy.md#global-supply-nets)
such as `./n1`, so a host declaration like `.global N1` cannot tie a
wire to a supply. The manifest and probes use `n1` and `v(Xbus.n1)`.

- With no `--net`, emission selects every distributed net. Repeat `--net`
  to select a set. `--hops 1` adds all neighbors reached by a nonzero
  coupling capacitor. Growth uses both directions even for one-sided records.
- Emission refuses to cut a coupling capacitor by default. Include its
  neighbor, or use `--boundary ground` to hold the omitted endpoint at
  zero volts. This approximation can miss a glitch. The include reports
  how much was grounded. JSON identifies every affected record.
- With `--boundary ports`, retain the capacitors and expose one extra pin
  per distinct outside node, after the selected terminals. Connect those
  pins to known waveforms or to the rest of the network. The JSON
  `outside` map gives each far endpoint's owning net, or `null` for a
  missing network. When connecting two cuts, include a shared capacitor
  on **one side only**. Two copies would double its current.
- Add `--json` to `--emit NAME` for the definition, source lines, original
  element indices, SI values and node mapping. A resistor recorded on line
  32 becomes `R32`. Edit it with `Xbus.R32.r=2k` on the example circuit,
  or measure its current with `i(Xbus.R32)`. Regenerate the mapping after
  editing the SPEF file.
- Use `--corner min`, `--corner typ` or `--corner max` for triplets.
  This selects a column in file order, independently of transistor corners.
  Scalar entries apply to every column. Use `-` for plain text on stdin.

## Reuse a large extraction

```sh
out/mirch spef chip.spef.gz --index out/chip.spefi
out/mirch spef out/chip.spefi --corner typ --net clk
out/mirch spef out/chip.spefi --corner max --net clk --hops 1 --boundary ports --emit wires
```

Build once for repeated queries or when the RC records will not fit in
memory. Each `.spefi` is a standalone snapshot. It includes all columns
and both directions of coupling, including one-sided declarations.
Queries never consult the original file. Use a new destination after
editing the layout. The JSON field `text_sha256` identifies the decoded
SPEF text (UTF-8, BOM removed and line endings normalized for files).

```python
from mirch.spef import index_spef, read_spef

index_spef("examples/spef/pair.spef", "out/bus.spefi")
with read_spef("out/bus.spefi") as bus:
    cut = bus.extract("lane[1]", boundary="ports")
print(cut.outside)  # {'top/rx:D0': 'lane[0]'}
```

The builder reads all records once and uses temporary disk space for
ownership and coupling joins. It keeps the name map, port header and a
net at a time in memory. Queries decode the header and selected nets.
An extraction without a net list still loads the whole design. Direct
reading can be faster for a single pass. See the
[scale check](../bench/spef/README.md#query-a-large-die) for both costs.
Treat the index as a local build product and retain the original SPEF.
Rebuild if the format changes.

## Bind by pin name in Python

```python
from mirch.spef import read_spef

design = read_spef("examples/spef/pair.spef")
print(design.neighbors("lane[0]"))  # Farads by neighboring net
w = design.extract("lane[0]", hops=1)
print(w.subckt())
print(w.instance({"A": "a", "B": "b", "top/rx:D0": "y", "top/rx:D1": "z"}))
```

`read_spef` accepts a path or open text stream. Reuse the parsed design
across selections. `instance` requires every terminal exactly once.
Give open loads distinct external node names. Reusing a node ties those
pins together. Use `w.manifest()` for the mapping and `w.summary()` for
physical element totals.

## Reproduce a glitch with an external aggressor

```sh
out/mirch spef examples/spef/pair.spef --net 'lane[0]' --boundary ports --emit victim > out/victim.inc
```

The third pin is the far plate of the 50 fF capacitor, `top/rx:D1`.
Run this circuit beside the include. The ramp injects 5 mA for 10 ps
into the parallel combination of 1 kΩ and 150 fF. Expect
5 V × (1 − exp(−10/150)) = **322.47 mV** at the end of the ramp.
Grounding the omitted endpoint would give zero. Mirch can evaluate
this example directly, including the current injected at both changes
of slope. Asking for the source current as well selects time integration.

```spice
.include "victim.inc"
Xv 0 quiet far victim
Va far 0 pulse(0 1 10p 10p 10p 2n 5n)
.tran to=250p
.measure peak v(quiet) at=20p
```

The voltage here is imposed **at the capacitor plate**. Driving that
pin with a waveform measured at the other end of a long wire can give
a different answer. Keep both nets when their loads interact.

## Shrink a terminal circuit

Use `--compact` with `--emit` or `--stitch` when only the pins matter.
It preserves ideal shorts across exposed terminals, combines parallel R
or C, removes unloaded resistor stubs and joins series resistors. Even
the smallest nonzero capacitor keeps its junction. This changes the
available probes and edit handles. Keep the original SPEF for debugging.
The transformations preserve terminal behavior in exact arithmetic.

```sh
out/mirch spef chip.spef.gz --compact --emit wires > out/wires.inc
```

In Python call `network.compact()`. To also try the band-limited model
below, use `network.compact(band_hz=25e9, error_f=1e-18)` or add
`--reduce-hz 2.5e10 --error-f 1e-18`. Mirch splits at the exposed pins
and keeps each interior block exact unless a successful projection
reduces both device and unknown counts. This can mix long coupled wires
and many short local ones. Inspect `compaction` in JSON for the models
used, counts retained by reason, and the first refusal. Fewer devices
can still take longer to solve. [Compare both paths](../bench/spef/README.md#when-does-compaction-help).

## Reuse a wire with nonlinear drivers

A long, finely segmented interconnect may have only a few pins. For a
sweep of driver sizes or launch times, build a passive terminal model
once and keep the transistor circuit around it. Ask for a frequency band
in Hz and an absolute admittance tolerance divided by angular frequency,
in farads. Full extraction is the default.

```sh
out/mirch spef examples/spef/path.spef --corner typ --stitch wires \
  --reduce-hz 2.5e10 --error-f 1e-18 --json > out/terminal.json
```

```python
from mirch.spef import read_spef

wire = read_spef("examples/spef/path.spef", corner="typ").extract()
model = wire.reduce(25e9, error_f=1e-18)
print(model.report)          # order, bounds, model size and source summary
print(model.stitch().deck)   # also supports subckt() and instance()
```

The generated model retains the pins, DC conductance, instantaneous
capacitance and low-frequency capacitance moment. The projection controls
the largest singular value of the terminal admittance error divided by
`2πf` across the entire requested band. For example, `1e-18` F at 25 GHz
corresponds to 157 nA of current error for a 1 V excitation vector of
unit length. JSON reports the truncation bound in exact arithmetic and
a separate floating-point allowance estimate. Neither covers a boundary
approximation, simulator rounding or integration error.

The bound uses the electrically distinct pin coordinates of the exported
model. If your testbench subsequently ties `m` pins to one source, their
currents add. For a bound in these new coordinates, divide `--error-f` by
the largest such multiplicity. Shorts inside the SPEF are already included.

Choose a band covering the fastest edge. A bound on linear terminal
currents alone cannot guarantee a nonlinear delay, a latch decision or a
narrow glitch. Replay close calls on the full circuit. Use that circuit
also for internal probes, original component edits or individual noise
contributors. The model uses ordinary R, C and paired controlled sources
to couple modes to the pins. On short wires these extra devices can
**increase** runtime. See the [size crossover and error checks](../bench/spef/README.md#sweep-a-coupled-bus-with-nonlinear-drivers).

`--max-order` limits the projection (default 24, maximum 64). Insufficient
order, more than 64 electrically distinct pins or excessive graph fill
returns a diagnostic. Increase the order, select fewer nets or omit
`--reduce-hz` and `--error-f` to use the full network.

## How bad can the glitch get?

A simultaneous switch can miss the worst case. With one voltage
`max` or `min` and PWL or PULSE drives, try
`out/mirch skew deck.cir --all 0:150p --gap 1u --limit 125m`.
This checks a continuous family of shifts and returns a concrete
schedule in seconds. Group sources that must move together.
In the [GCD replay](../bench/spef/window.md), shifting 72 neighbors
raises the peak from 117 mV to 132 mV.
See [limits and exit codes](../tests/skew/README.md#contract).

## Which parts need a transient solve?

For passive networks with prescribed drives, Mirch can solve the
[observed RC modes](../bench/spef/README.md#isolate-work-behind-an-ideal-driver)
directly. Zero timesteps means Mirch evaluated a continuous response.
In JSON, `stats.active_states` counts the free wire nodes retained.
Check `stats.method` to see which calculation ran.

The reference pin of a voltage source can itself be driven. Follow
the chain back to ground through independent DC, PWL or PULSE sources.
For example, `Vbias ref 0 1.2` and `Vin in ref pwl(0 0 10p 1)` move
`in` from 1.2 to 2.2 V. Mirch keeps the offsets separate from the
ramp slopes. A floating source with neither end prescribed, or a loop
of ideal voltage sources, still needs the general solver.

A floating RC branch attached at just one junction can be skipped for
voltage measurements outside it. Any imposed current still flows through
the junction. A ground capacitor counts as a second connection, as does
a coupling back into another wire. Asking for an internal voltage
[retains the path to that probe](../bench/spef/README.md#isolate-work-behind-an-ideal-driver).
Mirch checks every DC return before applying this rule.

- `ladder-pwl` uses the fixed-open sine modes of a uniform single
  wire. It needs equal series resistances and equal grounded capacitors
  at all of the taps. There is a separate `ladder-periodic` path for
  long pulse trains and `ladder-grid` for a discharged wire driven
  by a constant voltage.
- `rc-forest` diagonalizes up to 48 nodes per measured component.
  Automatic selection requires an unobserved region on these small
  trees, except for settling queries and capacitors tied directly to
  prescribed drives. Use `--extract` to try it on fully observed ones.
- `rc-krylov` handles larger components, including many nets joined
  by mutual capacitance. It [checks the projected response](../bench/spef/README.md#project-a-coupled-network)
  against the original network. Opposite and repeated ramps reuse a
  projection. The dispatch message gives the largest order used.
- `rc-snapshot` shares the state across many probes at a few common
  `at=` times. For example, [read all 646 receivers](../bench/spef/snapshot.md)
  at the instant of a crosstalk violation or [sample current in every
  wire](../bench/spef/snapshot.md#all-taps-of-a-distributed-bus).
  A trace, peak or crossing
  also needs the trajectory between those observations.
- `rc-mesh` and `rc-mesh-krylov` handle loops and resistive terminations.
  This includes [supply grids with switching current loads](../bench/spef/README.md#check-a-distributed-supply-and-return).
  Use PULSE, PWL or DC for the voltage and current sources. Each free
  junction needs a resistive path to ground or a prescribed voltage.

### Find the glitch

```sh
out/mirch run examples/spef/quiet.cir --extract --ask 'replay v(y) at=149.130061111p'
```

On the [quiet wire](../examples/spef/quiet.cir), a 1 ps ramp on the
neighbor drives the receiver above 120 mV at 112.667 ps. The maximum
is 124.99974 mV at 149.130 ps (`stats.extremum_at.bump` in seconds).
It falls back below the limit for good at 193.758 ps. The peak time
is a witness you can replay. The voltage error bound alone cannot
tell you how precisely the peak was timed. To plot that interval, use a
[uniform probe trace](trace.md#sample-a-passive-rc-waveform) or
[read it into NumPy](../lib/README.md#in-memory-waveforms).

For receiver timing, add `.measure ready v(y) settled lower=.5`
beside the first rise. The RC methods search for the last entry that
holds through the end of the window. A pulse entirely between input
knots can invalidate an early arrival. A grazing contact may return
`uncertain_settling` instead of a timestamp.

### Follow the current

```sh
out/mirch run examples/spef/quiet.cir --extract \
  --ask 'drive i(Vb) min' --ask 'wire i(Xbus.R42) max' \
  --trace out/drive.csv --trace-points 1001 --trace-probe drive --trace-probe wire
```

At 11 ps the pad delivers 996.26 µA. The source reads negative and
the resistor reads positive. They cancel at every sample because R42
is the pad's only load. Try `--ask 'charge i(Xbus.R42) integral'` for
the charge in coulombs. Only the original include preserves the names
and currents of individual resistors.

To [account for charge on a particular net](../bench/spef/snapshot.md#where-did-the-charge-go),
replay the skew witness with `snapshot.py --charge-net`. Add `--wires-csv`
for signed currents and resistive losses keyed by SPEF line.

On irregular RC trees and meshes you can measure a resistor or a
voltage source in a prescribed supply tree. The source current includes
all resistors crossing the cut made by removing that source. A resistor
between two child rails cancels at their common parent. A capacitor or
current source crossing the cut requires the general solver. A meter follows its signed share of a parallel bundle and does
not prevent unloaded series wires from collapsing. In an initially
relaxed branch with just one connection and no injections, every node
follows that junction. A meter inside reads exactly zero, even with
mutual capacitance inside the branch. A shunt to ground or a load can
invalidate that deduction. Direct capacitor
or current-source connections at a measured pad need the general
solver. Omit `--trace-points` to allow that fallback.

### Transient projection

The transient projection tries up to 262,144 free nodes per measured
component after trimming. In large components it combines unloaded
[series resistances](../bench/spef/irregular.md#change-the-extraction-granularity)
while retaining every requested voltage, current injection and capacitor
plate. Mesh fill, workspace and error checks can set a lower
limit. See [long wires](../bench/spef/irregular.md#refine-a-distributed-route)
and [supply grids](../bench/spef/README.md#check-a-distributed-supply-and-return)
for the circuits and independent checks. With many independent
launches and many probes, Mirch can project once per input pattern or
[solve from the receivers](../bench/spef/README.md#stagger-the-neighbors).
The large-network solver chooses the smaller set and consumes each
receiver projection before building the next. Repeated measurements of
the same quantity share the projection.
The reciprocal path handles resistive drives, current loads and
prescribed outside plates. It checks the charge delivered by those
plates separately. The projection can also handle
[irregular floating capacitor islands](../bench/spef/README.md#mix-plates-pads-and-current-pulses)
with instantaneous voltage changes on the resistive nodes.
Either calculation falls back if the estimated error exceeds its share
of `tran.atol` (scaled by 1 mA/V for currents). Excessive fill during
elimination or an unsupported source or probe can also change the
method. Use `tran.method=bdf` for an independent
numerical replay.

## Scope and checks

This is a line-oriented distributed RC subset. One record goes on each
line. Resistance units are OHM or KOHM. Supported capacitance units are
F, NF, PF and FF. Each scale must be positive. Ground capacitors return
to SPICE node 0. Neither the `*D_NET` total nor pin load metadata `*L`
adds a second capacitor. Check `design_flow` and the extractor's pin
capacitance policy before adding device loads. Header totals can follow
different coupling conventions and are reported separately.

Parallel elements survive. For two-sided coupling, both nets must list
the same multiset of values between the same nodes across all columns. Only the first
copy is emitted. A zero-ohm resistor becomes an ideal 0 V source. For
voltage observations, the RC and skew solvers can combine nodes tied
by these branches. Asking for a branch current keeps the original
circuit. In the importer, additional shorts closing a short-only loop,
self-loops and zero capacitors are
counted as omissions. Every selected net needs pins and a resistive path
between its terminals and internal storage nodes. A declared `*N` belongs
to that net, even on a one-sided coupling. A used `*PORTS` entry must
have a matching `*P`. The JSON retains `*C` coordinates in source units.

The reader rejects unsupported sections such as reduced `*R_NET` models
and inductance, unresolved map entries, duplicate ownership and malformed
elements. Connections across files require explicit joints. The reader does
not infer missing cell connections, import logic or compare geometry with a layout.
Both readers validate ownership and coupling across the whole design.
Only selected nets undergo connectivity checks and emission. Run `python3 tools/test.py spef` for the small checks.
