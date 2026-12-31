# Hierarchical circuits

Use [mirch spef](spef.md) to generate a subcircuit from extracted RC wiring.

A single deck can instantiate the same circuit many times, measure a
private node and change one component from the command line. For example,
save this divider as `out/div.cir` after [building Mirch](../README.md).

```text
V1 rail 0 1
.subckt divider pos neg params: top=1k bottom=1k
Vsense pos a 0
Rtop a mid {top}
Rbottom mid neg {bottom}
.ends divider
Xleft rail 0 divider
Xright rail 0 divider top=2k
.op
.measure delta v(Xleft.mid,Xright.mid)
.measure right i(Xright.Vsense)
```

```sh
out/mirch out/div.cir
out/mirch out/div.cir Xright.top=3k
out/mirch --inspect out/div.cir Xright.top=3k Xright.Rtop.r=4k
```

The first run gives 1/6 V and 1/3 mA. With a 3 kΩ top resistor on the
right, the results are 1/4 V and 1/4 mA. Inspection shows the direct device
override at 4 kΩ.

## Names and scope

- Write `.subckt NAME ports... [params:] key=value ...` and close it with
  `.ends` or `.ends NAME`. An X call lists actual nodes in formal port order,
  then the definition name and optional arguments. Each terminal needs a
  distinct formal name. Calls can short two terminals or connect either to
  ground. Node `0` is global.
- A definition can contain private `.subckt` and `.model` declarations.
  X calls can precede definitions. Lookup for a subcircuit starts in the
  definition containing the call and moves outward through enclosing
  definitions to the global deck. A nearer declaration shadows an outer
  name. Duplicating a declaration in the same scope is an error.
- A relative `.include` or [selected library section](pdk.md#bring-your-own-electrical-library)
  resolves from the file containing it. Its contents inherit the current
  scope. Each file must balance its own `.subckt` and `.ends` delimiters.
  Keep groups, analyses and measurements outside definitions. Calls and
  declarations each nest up to 64 levels. Unused definitions defer device
  binding. Simulation decks may include unused layout-only cells with an
  empty body. Instantiating one fails with `E_SUBCKT`. Recursive calls
  and expansions above four million devices fail.
- X arguments evaluate in the caller. Only declared header parameters can
  be supplied on an X line. Inside a definition, local `.param` aliases
  and header defaults see local names first. A **nested** definition can
  also read parameters from active caller instances back to the enclosing
  top-level instance. A top-level definition falls back directly to global
  parameters. To make a dependency explicit, write e.g.
  `Xr p q rail pair load={tail}`. See [native scalar arithmetic](native.md).
- [Scalar functions](native.md#scalar-expressions-and-functions) follow
  the same lookup chain. A local `.func` can shadow a global helper.
  Each actual argument evaluates where the call appears. Names in the
  function body resolve from its defining instance, so two instances can
  use the same function with different local parameter values.
- Paths are case insensitive. Dots separate instances, private nodes and
  device fields. In hierarchical decks keep dots out of local device and
  node identifiers. Global model names can contain dots. Probe internal
  nodes with `v(Xcell.Xstage.mid)` and branches with `i(Xcell.Vsense)`.
  Probe a formal terminal by its connected parent node.
- Command-line parameter overrides beat X arguments and defaults. Direct
  device overrides win over parameters. Every override must bind. Batch
  reuse keeps source snapshots and rebinds hierarchy for each case.

### Global supply nets

Declare shared nodes with `.global VDD VSS` at deck level, including in an
included file or selected library section. Free references to those names
connect directly to the top-level nets through any number of instances.
Declarations can follow their uses. Repeated names and `0` are harmless.
A declaration in a top-level `.if` applies only when its arm is selected.
Supply the voltages separately. For example, `Vg VSS 0 0` ties VSS to
ground. A `.parallel` group must still list each shared nonzero rail.

An explicit port connection takes priority in native decks. With
`.global VDD`, a `.subckt div VDD out` containing a pair of equal resistors
from `VDD` through `out` to ground, and `X1 VLO y div`, a 0.3 V VLO gives
0.15 V at y. With the top-level VDD at 1 V, ngspice 47 instead gave 0.5 V.
Mirch `--legacy` rejects this ambiguity. Pass VDD explicitly to share it,
or rename the formal port and its uses to accept a different supply.
Keep `.global` outside definitions and checked model or component imports.

Within a subcircuit, use `./mid` on a device pin or as a child X argument
to insist on a private node even when a caller declares `.global mid`.
For example, `R1 in ./mid 1k` and `R2 ./mid out 1k` inside instance X1
always meet at `v(X1.mid)`. Use the prefix on every such connection.
An unprefixed `mid` still follows the ordinary lookup rules. The private
name cannot be ground, a formal port or a path into another instance.

## Split an ideal net at cell terminals

The [SPEF generator](spef.md#insert-wiring-into-a-transistor-deck)
can emit these native cards. For example, suppose `Xtx` and `Xrx` inside
`Xpath` share the local node `mid` through pins Y and A respectively.

```spice
.subckt wire near far
Rtrace near far 120
Cload far 0 25f
.ends
.stitch Xroute wire Xpath.mid near=Xpath.Xtx.Y(inv) far=Xpath.Xrx.A(inv)
```

This places one `Xroute` of type `wire`. The first assignment keeps
the logical node `Xpath.mid`. The second moves the receiver terminal
to `Xroute.far`. Probe either node or edit `Xroute.Rtrace.r`. For a
top-level input `clk` driven by a voltage source, use e.g.
`.stitch Xroute wire clk near=port far=Xrx.A(inv)` instead.
Only a `port` anchor admits direct top-level device connections.

Use one row per logical net. Repeat the instance and definition for
additional rows of the same coupled subcircuit. Every formal of the
wire must occur once. A suffix like `(inv)` checks the target cell's
type. Port order inside either definition is immaterial. Connections
are checked after conditional instance selection and before simulation.
A missing or unused pin, changed cell, wrong original net or additional
unlisted load can invalidate the annotation. Fix the indicated source
line before trusting its timing.

These declarations are top level in native decks. Ground, global nodes,
`.parallel` replicas and legacy input are excluded. An included file
uses the same lookup as the surrounding deck.

## Select a circuit at elaboration

Use `.if` to choose which elements exist for a given set of parameter
values. A nonzero result selects the first matching arm. Later `.elseif`
tests and nested tests in rejected arms do not evaluate. The optional
`.else` supplies a fallback. Selection happens again for each instance
and on each edited binding in a [reuse session](stream.md). It stays
fixed during the solve. Keep experiment loops and decisions in the caller.

```text
V1 n 0 1
.param fast=1 alternate=0
.if (fast)
Rload n 0 1k
.elseif (alternate)
Rload n 0 4k
.else
Rload n 0 2k
.endif
.op
.measure supply i(V1)
```

At 1 V the supply delivers −1 mA by default, −0.5 mA with `fast=0`
and −0.25 mA with `fast=0 alternate=1`. Arms may reuse a device,
model or parameter name. Only selected cards bind. An edit or probe
of a skipped device fails. Inspect the chosen devices with `--inspect`
to see the original file, line and instance path.

- Tests use [scalar parameter arithmetic](native.md). Unconditional
  parameters can be declared later. Declare a conditional parameter
  before the first test that needs it. Device and model fields evaluate
  after selection. Conditions can depend on local arguments, aliases
  and scalar functions. Keep `.func` declarations outside the arms.
  To sample a selector, declare a named parameter such as
  `.param draw='aunif(0,1)'`, use `.if (draw > 0)` and supply
  `--seed 3`. With native sampling every read of `draw` in this scope
  sees the same value. With [per-use sampling](native.md#choosing-the-sampling-scope)
  add `.param held={draw}` and test `.if (held > 0)`.
- Select devices, X calls, `.param` and `.model` cards. At top level
  you can also select whole `.subckt` definitions and `.bins` rules.
  Keep includes, private definitions, groups, analyses and measurements
  outside choices. An X call inside `.parallel` can still make a local
  choice for each distinct set of edits.
- Each file and definition must balance its own delimiters, even in
  inactive sections. Conditions nest up to 64 levels. A malformed block
  reports `E_CONDITIONAL`. An active expression or device error keeps
  its ordinary diagnostic.

[Two strapped measurement inputs](../examples/range.cir) both see a
1 V step. The unity-gain input has a 500 Ω source. The divided input
has a 0.5 V Thévenin source with 1 kΩ resistance. Both drive 1 nF.
At 1 µs the capacitor law predicts `1 − exp(−2)` V and
`(1 − exp(−1))/2` V. Swapping straps swaps the readings and leaves
the total source current unchanged.

```sh
out/mirch examples/range.cir
out/mirch examples/range.cir Xlow.divide=1 Xhigh.divide=0
python3 tests/hierarchy/check.py out/mirch
```

At base `47fcc29` the first `.if` gave `E_DIRECTIVE`. With selection,
the readings were 0.864664717 V, 0.316060279 V and −612.640427 µA.
For an independent transient check, keep the example through the X calls
and replace the analysis and measurements with these ngspice lines.

```text
.tran 1n 10u uic
.meas tran low_at_1u FIND v(low) AT=1u
.meas tran high_at_1u FIND v(high) AT=1u
.meas tran source_at_1u FIND i(Vstep) AT=1u
.end
```

ngspice 47 (`-n -b`) gave 0.864665 V, 0.316060 V and −612.640 µA.
This checks ideal RC networks and fixed straps. It excludes switching
transients, converter sampling currents and component tolerances.

## Two packages with the same private name

[Four dividers](../tests/hierarchy/nested.cir) each have a 1 kΩ load.
The [first package](../tests/hierarchy/nested/package.inc) calls a wrapper
which uses a [private leg](../tests/hierarchy/nested/leg.inc) declared
in a relative include. The package supplies the leg resistance through
`r`. A second package declares its own `leg`. The global `leg` uses 7 kΩ.

```sh
out/mirch run tests/hierarchy/nested.cir --ask 'a v(a)' --ask 'b v(b)' --ask 'c v(c)' --ask 'd v(d)'
out/mirch inspect tests/hierarchy/nested.cir Xfirst.Xcall.Xtop.Rprivate
out/references/bin/ngspice-47 -n -b tests/hierarchy/nested.cir
```

At a 1 V supply, the 2, 3, 4 and 7 kΩ legs predict 1/3, 1/4, 1/5 and
1/8 V respectively. At base `d355db6` the nested definition was rejected.
With private definitions enabled, Mirch and ngspice 47 gave these four
voltages to the precision printed by ngspice. The
[checks](../tests/hierarchy/check.py) also exercise a caller that shadows
`r`, two packages including the same file, per-instance diode models,
a recursive private call and a file attempting to close its caller.

## One outlier in a synchronized bank

[The example](../tests/hierarchy/bank.cir) drives one million independent
[six-stage chains](../tests/hierarchy/chain.inc). Increase the load on just
the last chain and inspect the retained devices.

```sh
out/mirch --logic tests/hierarchy/bank.cir 'Xbank[999999].tail=40f'
out/mirch --inspect tests/hierarchy/bank.cir 'Xbank[999999].tail=40f'
out/mirch --logic tests/hierarchy/bank.cir 'Xbank[999999].Xr.Xlast.Cload.c=40f'
```

Quote brackets in the shell. Indices start at zero with no leading zeros.
`Xbank.tail=30f` changes the whole bank. A specific index overrides the
same key. Probe `v(Xbank[42].out)` to follow that exact copy through edits.
The unindexed spelling `v(Xbank.out)` addresses the unedited representative,
which disappears if every copy has an indexed override.

An indexed current such as `i(Xbank[3].R1)` also follows **one copy**.
With 1 V across 2 kΩ it reads 0.5 mA, even when a matching edit to
copy 2 or 4 lets Mirch solve them together. The unindexed
`i(Xbank.R1)` sums the copies without indexed overrides. Probe the
external supply for the whole bank, including any other loads on that supply.

Indexed edits require one X call inside a
[validated synchronized group](../tests/parser/README.md). Every actual
port must be ground or a declared rail driven by an external ideal voltage
source to ground. Put all private connections inside the subcircuit.
A second X call that shares a hidden node with the first would invalidate
the independent-copy argument. Wrap the whole coupled network in a single
definition or spell out the interacting copies.

The [expander](../src/hierarchy.cpp) partitions the edited indices by sorted
field suffixes and exact binary64 values. Equal edits in different argument
orders share one synchronized state. A one-bit value difference separates
them. An indexed probe maps to its representative without adding a state.
For each class of size N, scaling all local currents and charges by N
preserves its local balance. Because shared rail voltages are imposed, the
classes interact only through the sum of rail currents. These assumptions
exclude independent noise, distinct latch states and shared supply impedance.
`--inspect` shows representatives with scaled device parameters. An
indexed current question divides the representative current by its group
size before measuring events, integrating charge or saving the signal with
`--trace-probe`. A full state trace still contains one set of unknowns
per representative.

## Measurement and stress tests

For the external comparisons, follow the [reference setup](references.md).

```sh
python3 tests/hierarchy/check.py out/mirch
python3 tests/hierarchy/reference.py out/mirch out/references/bin/ngspice-47
python3 tests/hierarchy/sweep.py out/mirch out/references/bin/ngspice-47
python3 tests/hierarchy/sweep.py out/mirch out/references/bin/ngspice-47 --edits 65536
```

The [checks](../tests/hierarchy/check.py) cover nested relative includes,
case folding, invalid syntax and replay after a failed override.
[Coupled-cell checks](../tests/hierarchy/indexed.py) compare edited and
explicit circuits, reject hidden shared nodes and check the last bit of a
resistance. The [reference](../tests/hierarchy/reference.py) drives two flat
chains in ngspice 47 KLU with separate ideal supplies. For K edited
chains in a bank of N, the expected charge is
`(N − K) Q20f + K Q40f`. We interpolate both crossings and integrate
each current on the returned grid. The level 1 reference sets MOS junction
IS to 10⁻³⁰ A and GMIN to 10⁻²⁰ S. It uses explicit load capacitors.

At 1 ps and 0.25 ps maximum reference steps, the largest crossing change
was 2.43 fs and the largest per-chain charge change was 23.4 ppm. For
2, 10⁶ and 10⁹ chains with one outlier, both Mirch methods were within
1.21 fs and 5.29 ppm of the finer reference. The limits are 100 fs and
200 ppm. Agreement inside the reference refinement spread does not
establish femtosecond absolute accuracy.

The [sweep](../tests/hierarchy/sweep.py) times a fresh Python worker from
launch through generating edits, launching Mirch, processing all results
and shutdown. A single `--batch --reuse` session reads the deck and
rebinds snapshots for 0, 1, K, 1, 0 outliers among 10⁹ chains. Only the last
load changes from 20 to 40 fF. The final repeated cases must match exactly.
The two methods used `tran.atol=1e-6`, `rtol=1e-5` and 10 ps maximum steps.
Three alternating trials of each used GCC 13.3 with default Makefile flags,
Python 3.12 on x86-64 Linux, warm filesystem caches and concurrent system
load. Solver revision `f3c464e`, harness `fd1ee59`. All 60 cases passed.
Peak child RSS includes memory inherited from Python. ngspice supplied
the accuracy check outside the timer.

| K | Mirch method | Median script ms | Range ms | Peak child MiB |
| ---: | --- | ---: | ---: | ---: |
| 4,096 | logic-radau | 45.63 | 29.91–46.07 | 12.75 |
| 4,096 | sdirk2 | 830.11 | 829.93–1007.59 | 12.75 |
| 65,536 | logic-radau | 172.57 | 133.92–172.97 | 36.92 |
| 65,536 | sdirk2 | 1305.74 | 1128.27–1445.55 | 37.13 |

Both paths retained 10 or 16 unknowns. Increasing K still cost time to
generate, parse and group 1.51 MB of overrides at K = 65,536. These
measurements apply to synchronized cells and these settings.

## Failure cases

- With 10⁹ copies, generic SDIRK at default absolute tolerance hit one
  million steps near 1.025 ns on revision `c8eec72`. Replay with
  `out/mirch --generic tests/hierarchy/bank.cir copies=1000000000 'Xbank[999999].tail=40f'`.
  The default branch-current tolerance is 10⁻¹¹ A on the aggregate source.
  Explicit `tran.atol=1e-6` allowed the comparison to finish. The logic
  method passed at default tolerances.
- Verify the meaning of nested X multipliers in a reference engine.
  `out/references/bin/ngspice-47 -n -b tests/hierarchy/nested-m.ng`
  ran the [small reproducer](../tests/hierarchy/nested-m.ng) and reported
  −2 mA. Its expanded listing contained two 1 kΩ loads without leaf
  multipliers. Five copies would draw 10 mA. This is why the independent
  comparison uses flat chains and explicit current summation.
