# Reading an inherited ngspice deck

Start by finding out what the file asks for. From the repository root, inspect
[the sensor example](../../examples/import_spice/sensor.cir) with Python 3.10+.

```sh
python3 -m tools.import_spice examples/import_spice/sensor.cir
python3 -m tools.import_spice examples/import_spice/sensor.cir --emit J1
```

The first command shows the title, intended standalone analyses, line numbers,
original statements and proposed interpretations. The second prints a native
deck. Nothing in the input runs. The reader opens only the named file
(or standard input with `-`) and any files **you** supply with
[`--include`](#inspect-a-part-or-package). It never searches directories,
opens a path from the input, invokes ngspice, runs a shell command, or
writes a requested output file.

If the file has a control block, **stop at the inventory**. Its lines remain
inert. Work out which parameter changes, analyses and outputs you want.
Put those operations in the calling program. Deleting the block can change
the experiment or remove every analysis. Check the source of models and
include files independently before choosing how to represent them.
For declarative AC and DC grids, see [reviewed host sweeps](#keep-a-reviewed-sweep-in-the-caller).

Use `--json` for the entire plan, including the original text of unresolved
statements. Exit 0 means a native recipe is ready for review. Exit 1 means an
incomplete plan or missing job. Usage and input errors exit 2.

| Plan | Meaning |
| --- | --- |
| `ready` | Inspect a standalone job by ID, or a library with `--emit LIB`. |
| `partial` | There is an untranslated output request. No deck can be emitted. |
| `blocked` | The circuit, analysis or file contents need review. No deck can be emitted. |

## Inspect a part or package

A library provides definitions without inventing a circuit or analysis.
With the [pinned part files](../../bench/macromodel/README.md) available,
set `parts` to their directory and inspect the translated definitions.

```sh
parts=out/model-sources/ngspice/examples/optran/models
out/mirch import "$parts/TL072.301"
out/mirch import "$parts/TL072.301" --emit LIB
out/mirch import "$parts/TL072-dual.lib" --include "TL072.301=$parts/TL072.301" --emit LIB
```

Use `--library` for an untitled file starting with a declaration on line 1.
`--emit LIB` implies it. A file beginning with a blank or `*` comment
line whose first and last statements are `.subckt` and `.ends` is also
recognized automatically. JSON reports `library: true`, no jobs, and a
`fragment` only when ready. Inspect the pin order and local models.
Use the fragment inside a native circuit with an explicit experiment.

For an exact `.include NAME` or `.inc NAME`, supply
`--include NAME=FILE` once per distinct input. Names are literal and
case-sensitive. Each binding expands in place once, including within a
package. Unused or repeated bindings, unbalanced definitions, controls
and analyses inside supplied files block emission. A statement's
`source` names the binding and its line numbers are local to that input.
In Python pass the same data as text. No file is opened by `plan`.

```python
from pathlib import Path
from tools.import_spice import plan

parts = Path("out/model-sources/ngspice/examples/optran/models")
package = plan((parts / "TL072-dual.lib").read_text(), library=True,
               includes={"TL072.301": (parts / "TL072.301").read_text()})
print(package.native("LIB"))
```

## Run an experiment from Python

After reviewing the recipe, check it with a local build. A successful parse
does not establish convergence or accuracy.

```sh
make -s out/mirch
python3 -m tools.import_spice examples/import_spice/sensor.cir --emit J1 | out/mirch --check -
python3 -m examples.import_spice.sweep
```

[The sweep](../../examples/import_spice/sweep.py) reads a reviewed source once.
It passes the native deck as standard input, varying only the load capacitance.
The 1 nF load reaches half voltage around 0.8032 µs. The 10 nF load misses
the threshold in the 5 µs window. Its voltage at 2 µs is still available.

```python
from pathlib import Path
from tools.import_spice import plan

project = plan(Path("examples/import_spice/sensor.cir").read_text(encoding="utf-8"))
for job in project.jobs:
    print(job.id, job.analysis, job.line, job.status)
print(project.native("J1"))
```

Calling `native()` without an ID requires exactly one job. The method raises
`ValueError` for incomplete plans. There is no automatic execution step.

## Carry a rise time through a refactor

A 2 kΩ pull-up charges 150 pF from a rail that ramps to 3.3 V in 1 ns.
How long does the bus spend rising from 30% to 70%? Inspect
[the paired measurement](../../tests/import_spice/pullup-pair.cir) first.

```sh
python3 -m tools.import_spice tests/import_spice/pullup-pair.cir
python3 -m tools.import_spice tests/import_spice/pullup-pair.cir --emit J1 | out/mirch -
```

Read `duration`, `duration.trig` and `duration.targ` in seconds. Both events
occur after the rail finishes ramping. The remaining voltage decays as
an exponential, so the unknown starting amplitude cancels. The prediction
is (2 kΩ)(150 pF) ln(0.7/0.3) = **254.189358 ns**. The
[literal deck](../../tests/import_spice/pullup.cir),
[scoped capacitor](../../tests/import_spice/pullup-subckt.cir) and
[parameterized resistance](../../tests/import_spice/pullup-param.cir) use
two WHEN measurements. Subtract `low` from `high` for those three.

At base `cbc5735` only the literal deck had a ready plan. With these
changes all four gave 254.189358 ns in Mirch and about 254.189 ns in
ngspice 47. To change the design, edit `rp` in the source and rerun the
importer. At 3 kΩ expect 381.284037 ns. The recipe also keeps the
parameter available as a native override.

**Which rise?** In [two separate measurements](../../tests/import_spice/second.cir)
and [a trigger and target](../../tests/import_spice/second-pair.cir), 20%
to 80% takes **2.4 ns** on rise 2. Rise 1 would give 0.6 ns. Both
simulators gave 2.4 ns. The two edge numbers count independently from time
zero. Keep the second trigger and change only the target to rise 1 for
−9 ns. A missing third target leaves a successful trigger and an
unavailable duration. See [native paired measurements](../../docs/native.md#measuring-the-time-between-crossings).

Try replacing the first peak `2n 1 3n 1` with `2n 0.2 3n 0`. The drive
now touches the lower threshold and turns back. The planner reports
`partial` on the TRIG line. Review whether a touch should count before
choosing the measurement. Mirch can count an arrival where ngspice
requires a crossing. The planner can flag endpoints and extrema on
directly driven nodes, including a source grounded through an X call.
A crossing at either pin of a waveform source with a non-ground
reference requires review. The planner cannot predict every contact in a
solved waveform. Inspect event times and refine critical runs.

Run the offline checks with `python3 tools/test.py import_spice`.
To repeat the rise and parameter comparisons with a [reference install](../../docs/references.md),
run the optional checker. It invokes both simulators on these fixtures only.

```sh
python3 tests/import_spice/reference.py out/mirch out/references/bin/ngspice-47
```

## Keep formulas editable

Changing the sheet resistance of a divider changes both arms. The
[trim fixture](../../tests/import_spice/trim.cir) uses `lower={sheet / 2}`
and a local `upper={sheet * squares + trim}` in two instances. At 1 V,
the left divider gives 1 kΩ / (4.2 kΩ + 1 kΩ) = **0.192308 V**. The
right divider gives **0.3125 V**. Editing one instance to three squares
changes only its reading to **0.138889 V**.

Inspect the recipe before starting a [study](../../docs/stream.md).
The importer emits [native arithmetic](../../docs/native.md) in the
original scopes. Keep the named parameter edits in the caller.

```sh
out/mirch import tests/import_spice/trim.cir --emit J1 > out/trim.cir
out/mirch run out/trim.cir Xright.squares=3
```

Use braces around formulas, especially if they contain spaces.
A single-token `.param lower=sheet/2` also transfers. The reader recognizes
names, numbers, unary signs, parentheses and `+`, `-`, `*`, `/` only.
Each formula is limited to 4096 characters and 32 nesting levels.
Scales are converted to SI. Arithmetic on these scalar values performs
no dimensional analysis. The planner checks nominal formulas, including
subcircuit defaults. The solver checks actual instance bindings and edits.
A zero denominator stops that request before solving.

The [XSPICE gain example](../../tests/import_spice/offset.cir) uses
`gain={1 + top / bottom}` and `in_offset={bias * 1m}`. A zero nominal
offset still needs its source because a later edit can change it.
At base `d381c6c` the importer blocked both examples. With these changes,
Mirch and ngspice 47 agreed on the divider readings above and on **0.75 V**
at zero offset and **0.78 V** at `bias=10`. The offline checks edit a
frozen study, trigger a division by zero, then restore the original
result. Compare critical cases with the originating simulator, especially
where roundoff might change an event decision.

## What transfers

Line 1 is the title even if it looks like a device. Check it before trusting
an unfamiliar file. The planner expects a complete file ending in `.end`,
explicit ground `0`, simple names and ordinary ngspice scale
rules. **1M means 0.001**, **1F means 1e−15** and **1A means 1e−18**. Compare the
original with the normalized SI values. A capacitance of `1nF` becomes `1E-9`.
Deck comments and adjacent `+` continuations are supported. There is no
startup-file configuration or dialect detection.

- R, C, L, independent V and I, and linear E, G, F and H sources are supported.
  F and H sense the signed current through a named independent V source
  in the same scope. Use a scalar gain for F and ohms for H.
  [Affine POLY sources](../../docs/native.md) need one constant and one
  coefficient for each of 1 to 1024 controls. E and G use voltage pairs,
  F and H use V sources. Higher powers and omitted terms block emission.
  Sources accept ordinary DC, real AC, three explicit SIN arguments
  (offset, amplitude, Hz), seven explicit PULSE arguments with positive
  ramps and width, or a strictly increasing PWL starting at zero. A leading
  DC value must match the waveform at zero. AC amplitudes are real.
- `.param` accepts literals, aliases and [scalar arithmetic](#keep-formulas-editable),
  including local declarations. Declare parameters before using them
  in top-level waveforms or analyses. A waveform inside a subcircuit still
  needs literal arguments. Functions, powers and implicit source or device
  multipliers require manual review.
- `.subckt` definitions support ordered ports including `IN+` and `IN-`,
  literal parameter defaults, named X arguments, nested definitions
  and nested calls. The
  [divider example](../../tests/import_spice/scoped.cir) connects three
  instances with independent settings. See the [native scope rules](../../docs/hierarchy.md).
  A free parameter might resolve to a caller's local in ngspice and a
  global in Mirch. The planner blocks this ambiguity. Declare a formal
  and pass the intended value explicitly. Spell ground as `0`.
- Diodes and [level 1 NJF and PJF](../../docs/native.md#local-models-and-junction-fets)
  use global or local model cards. A nested definition sees its enclosing
  declarations. Separate calls can have distinct local parameters. A model
  in an unrelated caller that would override this lookup blocks translation.
  D accepts `IS N EG XTI TNOM`. J also accepts
  `LEVEL VTO BETA LAMBDA CGS CGD PB FC TCV BEX` and a positive positional
  area on the device. Other fields need review including series resistance.
- A standard XSPICE `gain` model with voltage ports (bare nodes, `%v node`,
  `%vd(a,b)`) maps to a linear E source and, when needed, offset supplies.
  Review the assumed equation `Vout = out_offset + gain * (Vin + in_offset)`.
  Defaults are zero offsets and unity gain. Internal nodes and supplies
  appear in the native recipe. Probes still use original pins. Noise terms,
  current ports, name collisions and unknown model fields block emission.
- `.op` reports top-level node voltages and branch currents, or explicit simple
  `.print op` probes. `.ac lin 1 f f` reports real and imaginary node voltages.
  Choose the frequency grid in Python for sweeps.
- `.tran step stop [0 [maxstep]]` starts at bias. The default step cap is the
  smaller of `step` and `stop/50`. This choice uses the imported values.
  If the cap would need a parameter expression, specify `maxstep` explicitly.
  Re-import after changing timing or waveform values to repeat the checks.
  The numerical method, accepted grid and
  interpolation can differ from ngspice. There is no promise of a uniformly
  sampled trace. A transient without scalar observations needs a separate
  recording or observation request.
- Named `.meas tran` and `.measure tran` requests support FIND AT, MIN, MAX,
  INTEG and WHEN with an explicit RISE or FALL index. Use `v(a)`, `v(a,b)` or
  `i(Vsource)`. WHEN requires a single-ended voltage or source current.
  Source current is positive into the first terminal.
  Private voltage paths such as `v(Xstage.mid)` work. Use the parent
  node when probing a formal port.
- TRIG and TARG each require `v(node)` or `i(Vsource)`, `VAL=level` and a
  positive explicit `RISE=N` or `FALL=N`. Review TD, CROSS, LAST,
  differential endpoints and omitted or repeated fields manually.
- Other expressions and models, UIC, unresolved options, multi-frequency
  grids and unsupported outputs stay visible for manual review. A successful
  recipe says nothing about the original deck's external dependencies or
  the fidelity of an unmodeled device.

The [offline checks](../../tests/import_spice/check.py) compare native results
with circuit equations and try incomplete and side-effecting inputs.

## Keep a reviewed sweep in the caller

A legacy script can change topology, discard earlier results or depend on
state across runs. The inventory remains blocked. For a file with a single
standalone AC or DC grid, a Python caller can **define a new experiment**
with [review_sweep](host.py). It takes the exact source bytes, the previously
reviewed file's digest, and the caller's account of what will happen to each
output statement and each complete control block. Use the opening line of
each block. Review the whole block, including any loops and changes of state.
A missing, blank or extra decision, changed file, incomplete block, dependency,
unsupported device or unresolved circuit option prevents translation.

Use the [reference setup](../../docs/references.md) to populate
`out/model-sources/ngspice` or substitute your own ngspice 47 checkout.
For the pinned [bandpass example](../../bench/first_use/profiles.sha256),
line 8 asks for a plot. Lines 9–12 run and display a logarithmic view. This
experiment keeps the full grid, including points outside the display limits.

```python
from pathlib import Path
from tools.import_spice.host import review_sweep

source = Path("out/model-sources/ngspice/examples/wave/rcsim.cir").read_bytes()
grid = review_sweep(
    source,
    expected_sha256="55d33d81c779e5ea44124b1dc24ee8e3ba03db9534f1536f2f67b790d6a19430",
    external={8: "Collect both parts of v(3).",
              9: "One solve per frequency, calculate dB in Python, omit display."},
)
print(grid.native)
for hz, edit in zip(grid.points, grid.edits(), strict=True):
    print(hz, edit)
```

`grid.inventory` preserves the original plan and all inert statements.
`grid.native` describes one operating point or AC frequency. The caller owns
the order, repetition, overrides, observations, output files and comparisons.
`external` contains notes for reviewers. The reader cannot verify that the
caller fulfilled those decisions. Store a reviewed hash separately from the
deck. Computing the expected hash from each fresh input would defeat the
edit check.

The AC forms are LIN with both endpoints and at least two samples, or DEC
and OCT spanning whole decades and octaves. A single DC voltage or current
source can sweep in either direction with an explicit step landing exactly
on the endpoint. Each solve starts afresh. Grid points are derived from
decimal inputs and rounded independently, so a legacy loop accumulating
roundoff can differ. The default cap is 100,000 points. Set `max_points` to
bound the work for your script. Check result status and units before using
a sample. If the deck requires warm starts, conditional operations or an
unavailable physical model, an independent grid can answer a different
question.

## Challenge the migration on the pinned examples

Run [the replay](../../examples/import_spice/replay.py) against the same
[531-file manifest](../../bench/first_use/README.md). It checks the manifest
before solving. Only newly generated native recipes and explicit caller
edits reach Mirch. Omit `--details` for a silent check.

```sh
python3 -m examples.import_spice.replay out/model-sources/ngspice/examples --details out/import-study.json
```

At `10c703a` with the new reader, 7 standalone files produced recipes,
522 remained blocked and 2 could not decode as UTF-8. The previous reader
at `ddd5f11` produced none on the same manifest. All seven are related
standard XSPICE voltage gain examples. Several are syntax variations.
They provide no scalar observations. We added 129 evenly spaced voltage
samples per observed node in the host. The worst absolute error against circuit equations across the seven was 41.89 µV at the
default tolerances and 0.423 µV with `tran.rtol=1e-7 tran.atol=1e-10`.
Two cases include a DC offset, AC coupling and a 3.9× inverting gain.
Their reference subtracts the RC low-pass startup response from the drive,
then applies the gain, offset and any output attenuation. These checks
compare against the intended equations, without running ngspice or any
model library.

Three **additional blocked files** are useful after explicit host decisions.
The [caller](../../examples/import_spice/replay.py) imports their physical
cards and standalone grids, then tests the following choices.

| Reviewed file | Host choice | Independent check |
| --- | --- | --- |
| `various/param_sweep.cir` | Repeat the source grid at ten R1 values and retain all readings in memory. | 110 divider voltages within 1 pV of the DC ratio. |
| `wave/rcsim.cir` | Retain the full complex output and calculate dB for the 1 V excitation. | 50 complex voltages within 0.1 nV of series and parallel impedance reduction. The sampled peak is 160 Hz. |
| `probe/ac-test.cir` | Insert an ideal ammeter in R2 alone. Keep its parallel capacitor between the original nodes. | 16 complex impedance estimates within 0.1 µΩ of 1 kΩ, with voltages and current checked separately. |

This deliberately small set has no automatic conversion rate for control
scripts. Full CIDER device equations, mixed digital code models, arbitrary
behavioral sources and vendor libraries remain open work.
