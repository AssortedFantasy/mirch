# Synchronized replicas

[Mirch input](../../docs/native.md) can describe a repeated circuit without
listing every copy. In [the million-branch example](../../examples/million.cir),
999,999 branches share one design and the last uses a different resistance.
The external source sees all one million branches.

```text
Vin rail 0 1
.param copies=999999
.parallel {copies} rail
Rcell rail common 1Meg
Ccell common 0 1p ic=0
.endparallel
Redit rail edited 2Meg
Cedit edited 0 1p ic=0
.tran to=5u init=given
.measure typical v(common) rise=1 level=0.5
.measure edited v(edited) rise=1 level=0.5
.measure rail_current i(Vin) at=1u
```

Run from the repository root after `make`.

```sh
out/mirch examples/million.cir
out/mirch examples/million.cir copies=15 Rcell.r=3Meg
out/mirch --inspect examples/million.cir
out/mirch examples/million_inverters.cir
python3 tests/parser/check.py out/mirch
python3 tests/parser/parallel.py out/mirch
```

## Contract

- Use `.parallel N rail1 rail2 ...` and `.endparallel`. N is a positive
  integer through 2,147,483,647, optionally a parameter. Ground is implicit.
  Each named rail must be used and driven externally by an ideal voltage
  source connected to ground. Either source polarity works.
- Use only resistors, capacitors, exponential diodes and level 1 MOS devices
  in the block. Put model cards, includes, analyses, parameters and probes
  outside. Groups cannot nest. Names follow the usual case-insensitive rules.
- Each internal node belongs exclusively to one group. An external controlled
  source or transistor sensing a local node is also a connection and is
  rejected. A probe is allowed because it does not alter the circuit.
- All replicas have identical parameters, initial conditions and stimuli.
  Overrides apply to each replica before scaling. To edit one instance of
  a flat group, reduce N and write a separate copy with distinct internal
  node and device names. A bank declared by one X call supports indexed edits.
- `v(common)` observes one synchronized replica. `i(Rcell)` measures the
  sum across all synchronized copies of the resistor. For a single copy
  use an [indexed subcircuit](../../docs/hierarchy.md#one-outlier-in-a-synchronized-bank)
  such as `i(Xbank[3].Rcell)`. `i(Vin)` includes
  all copies and all external loads. `--inspect` shows effective parameters after
  scaling. Statistics count the retained system. The grouping applies even
  with `--generic` because it is part of elaborating this input.

## Why this works and where it fails

At identical terminal voltages, every replica has the same local current
balance and the same charge derivatives. Multiply **every** local and port
contribution by N. This leaves each local equation's roots unchanged and
preserves aggregate terminal currents. The shared
[scaling rules](../../src/multiplicity.hpp) divide R by N and multiply C,
diode IS and MOS KP, CGS and CGD by N. Capacitor voltages, geometry and MOS
thresholds stay unchanged. Both stored charge and DC conduction must scale.

This describes the synchronized solution. A bistable circuit could instead
occupy distinct states in different copies. Use explicit instances to model
that situation, mismatches, noise, coupling or separate histories. Scaling
can change numerical conditioning, adaptive steps and Newton's choice of DC
root. The solver can still fail. Do not infer the stability of a symmetric
state from convergence.

The [checks](parallel.py) require the expected RC time constants and signed
rail current for both direct and adaptive runs. They check diode current
against its exponential law and MOS drain and gate phasors against the
saturation slope and capacitances, including an unscaled extra transistor
sharing the model card. The [CMOS example](../../examples/million_inverters.cir)
switches two million idealized MOS devices in lockstep. Its five unknowns
include one representative output. Comparing against one explicit inverter
tests invariance of both crossings and total charge divided by N.
This is a consistency test, with independent cell checks available
[separately](../../bench/cell/check.py).

## Cost of generating all the copies

```sh
python3 tests/parser/scale.py out/mirch --copies 1
python3 tests/parser/scale.py out/mirch --copies 999999
```

[The script](scale.py) times a fresh Python worker from launch through
generation, temporary file I/O, a fresh simulator process, JSON consumption
and shutdown. It alternates the two orders for three runs each and scores
the results outside the timer. It prints one JSON record per run. Allow
about 1.1 GiB of RAM for the million-branch explicit deck. The Linux child
peak RSS includes memory inherited at launch from the Python worker and can
overstate use by a small solver.

On x86-64 Linux, GCC 13.3 with the default Makefile flags and Python 3.12.3,
the two forms gave these results with ordinary warm filesystem caches.
The run used the parser branch at `a39a1db`, equivalent feature commit
`f2ca23a` on the integration branch. Both used Mirch's direct RC path.
The last branch was always edited. Only the two crossings and total current
were requested.

| Total branches | Form | Deck bytes | Median script ms | Range ms | Peak child MiB |
| ---: | --- | ---: | ---: | ---: | ---: |
| 2 | Explicit | 250 | 23.43 | 23.20–23.69 | 13.75 |
| 2 | Synchronized | 280 | 23.72 | 22.90–24.92 | 13.50 |
| 1,000,000 | Explicit | 51,555,726 | 2488.98 | 2460.63–2680.02 | 1055.89 |
| 1,000,000 | Synchronized | 285 | 23.29 | 22.00–40.06 | 13.75 |

All 12 runs completed. Maximum relative error was 1.12 × 10⁻¹⁴ or less
against a limit of 10⁻¹² for each result. The predicted crossings are
ln(2) and 2 ln(2) µs. At 1 µs the current into the source in amperes is
−[N exp(−1) + 0.5 exp(−0.5)] × 10⁻⁶.

This measures the benefit of expressing symmetry at input within Mirch.
Expanding the netlist first incurs linear work even when a later reduction
can recover the same solution. At small N driver startup dominates.
Comparisons against other simulators would need equally compact input
and the same assumptions about synchronized state.

## A width cut that changes the model

The [bin selection test](bins.py) uses two synthetic BSIM4 cards with
distinct threshold voltages. The first spans 0.5–1 µm and the second spans
1–2 µm. With 1 V on drain and gate, length 180 nm and width exactly 1 µm,
their predicted drain currents differ by a factor of about 59. A batch that
mutates the transistor width without looking up the bin again can produce
a plausible current for the wrong model.

By default, native selection is independent of declaration order.

- An exact model name wins, including an explicit suffix such as `fn.1`.
  If `fn` has no exact match, `fn.1`, `fn.2` and other cards with a final
  dot followed by decimal digits form a family. Automatic selection requires
  level 54, one polarity, increasing nonnegative `lmin`, `lmax`, `wmin`,
  `wmax` and explicit positive W and L. Units are metres.
- Selection uses **total drawn W and L after overrides**. At an exact shared
  edge, the interval starting at that edge takes precedence. A final upper
  edge still belongs to its bin. At a corner, prefer the candidate touching
  fewer upper edges. Reject ties, overlapping interiors at the requested
  geometry, missing bounds and uncovered geometries.
- The rules deliberately differ from ngspice 47 near boundaries. Reversing
  the order of the two cards at 1 µm changes its selected model from
  `fn.2` to `fn.1` and the current magnitude from 4.23025 µA to 249.607 µA.
  Mirch selects `fn.2` in either order by default.

### Follow ngspice 47 boundaries for one family

In a resolved level 54 deck or [imported model library](../../docs/language.md#reuse-model-cards),
preserve declaration order and add one line per family that needs this rule.

```spice
.bins fn ngspice47
.model fn.2 nmos (level=54 wmin=1u wmax=2u lmin=100n lmax=300n vth0=.8)
.model fn.1 nmos (level=54 wmin=500n wmax=1u lmin=100n lmax=300n vth0=.3)
```

For a device naming `fn`, the **last matching declaration** wins, including
overlapping interiors. Each dimension must fall inside its interval or be
less than 1 nm from an endpoint. At L = 180 nm, W = 1000.99 nm selects
`fn.1` above, while W = 1001.01 nm selects `fn.2`. Explicit `fn.2` pins
that card across edits. The family must exist, have valid bounds and one
polarity, and have no exact card named `fn`. Duplicate rules fail, even
across includes. Other families and other library namespaces retain their
own policy.

Like ngspice 47's `inpgmod.c` with default `wnflag=0`, the comparison
uses total drawn width, independent of finger count and multiplier.
Supply resolved lengths in metres. The rule applies to binary64 values
after conversion. With a decimal offset of exactly 1 nm, parsing and
wrapper scaling can round the distance differently in the two engines.
Check `--inspect` against ngspice `show` and name the numbered card
explicitly when a particular choice is required. Mirch rejects `wnflag=1`.

Check the binding independently of current agreement. With `--inspect`,
each automatically selected device reports its `model` and `bin_rule`
(`native` or `ngspice47`). With `--record`, `record.experiment.model_bins`
counts devices by model name and rule after edits. Explicit card names
are excluded. The list is absent when no family was selected automatically.
The same counts appear under `model_bins` with `--inspect --experiment-only`.

Use `record.model_bindings` for the device names on each BSIM4 card.
Each group includes the declaration's `model_origin`, declared `version`
and `evaluator_version`. An explicit card has `bin_rule: null` here.
For example, if two instances trade bins, the counts can stay identical
while the device names change. If a scoped and a global card share a
dotted display name, `--inspect` lists both under
`compact_models[name].variants`. Match the device's `model_origin`.

Run after [building the BSIM4 executable](../../models/bsim4/README.md).
The optional second command also reproduces the order sensitivity in the
pinned reference at and around the cut. The first compares automatic and
explicit card selection, fresh processes, a width and temperature batch,
and a checked AC stream using two policies on the same cards. The stream
retunes frequency, crosses a bin and recovers after an out-of-range edit.
All four revisions also compare mobility fits with an intercept outside
(0, 1] against a fixed U0 of 0.0625 m²/(V·s). Enlarging the device makes
the fitted value invalid and must fail before solving. Mirch and the
reference both use the ngspice model implementation.

For the external comparisons, follow the [reference setup](../../docs/references.md).

```sh
python3 tests/parser/bins.py out/mirch-bsim4
python3 tests/parser/bins.py out/mirch-bsim4 --ngspice out/references/bin/ngspice-47
```
