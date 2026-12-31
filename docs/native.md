# SPICE-style input

Use positional cards for existing generators, conventional terminal
order and compact model files. For unit-checked expressions such as
`1nF` and named experiments, see the [checked language](language.md).
Both feed the [same circuit and solver](core.md).

[First netlist](#a-first-netlist) · [Devices](devices.md) · [Behavioral sources](devices.md#behavioral-sources) ·
[Hierarchy](hierarchy.md) · [More cards](#more-cards) · [Expressions](#scalar-expressions-and-functions) ·
[DC sweeps](#dc-source-sweeps) · [Transient and options](transient.md) · [Measurements](measure.md) · [Trace files](trace.md)

Run `out/mirch --help native` for a complete RC circuit you can paste
into a shell. The example uses the executable path you invoked.

```sh
out/mirch check examples/cell/chain.cir
out/mirch inspect examples/cell/chain.cir x6
out/mirch run examples/cell/chain.cir C6.c=40f --ask 'early v(x6) at=1.1n'
out/mirch examples/cell/chain.cir C6.c=40f
```

The first command checks the input silently. The last one prints a single
JSON object. `run` uses engineering units for a terminal. Add `--json` for
machine output, `--explain` for a method summary on stderr, or `--ask`
for one more measurement. A [stream](stream.md) can issue different
questions for each edit. For a deck with [`.step` parameter or temperature
declarations](step.md), use `out/mirch step DECK` to run the cases.

For a quick reading, repeat `--ask` with just the probes, for example
`--ask 'i(V1) at=1u' --ask 'v(out) at=1u'` on the circuit below. Each
result key is the probe text with outer whitespace removed. Use
`--ask 'load v(out) at=1u'` for a short key or a stable name across
different sample times. Names must be distinct even ignoring case.
In `--ask 'dc i(V1)'`, `dc` is the name. To specify the analysis too,
write `--ask 'dc draw i(V1)'` on a DC sweep. Deck measurements always
require names.

Use `.lib "views.lib" typical` to select a named [process
section](pdk.md#bring-your-own-electrical-library) or `.include "cards.inc"`
to read the full file. Relative paths use the directory of the source
that contains the directive. Standard input has no source directory, so
write an absolute path for each direct include or library on stdin. Files
read through those paths can still use relative includes.

## Coming from SPICE or checked input

| If you want to… | Use this in a native deck |
|---|---|
| Start with a title | Prefix it with `*`. Line one otherwise counts. `--legacy` consumes it **and** changes scale rules. |
| Set a scale | `1m` means milli, `1Meg` means mega. Write `1n` for a capacitor. Checked input uses `1nF`. |
| Change a value | Override a declared parameter with `load=2k` or a device with `R1.r=2k`, `C1.c=1n`, `V1.dc=1` or `Mn.w=4u`. Inspect the device first. |
| Measure an AC response | Write `.measure gain v(out) mag`. For a [band reduction](measure.md#measure-a-frequency-response), put the grid in the deck and add `.meas ac g find vdb(out) at=1k`. |
| Include a particular stop frequency | `dec` and `oct` stop on the grid. Use `lin` with at least two points or solve at `.ac freq=5G` for the endpoint alone. |
| Read supply current | Positive current enters the first pin. A supply delivering power at positive voltage has negative current. |
| Pipe a deck | Use an absolute path for each direct include on stdin. |
| Translate ngspice | `mirch import DECK` inventories a titled deck. `--emit J1` writes native SPICE-style text for a ready job. Use [checked input](language.md) separately. |

## A first netlist

```text
V1 in 0 1
R1 in out 1k
C1 out 0 1n ic=0
.tran to=5u init=given maxstep=50n rtol=1e-5 atol=1e-8
.measure time v(out) rise=1 level=0.5 from=0 to=5u
.measure sample v(out) at=1u
.measure current i(V1) at=1u
.measure peak v(out) max
.measure low v(out) min
.measure charge i(V1) integral from=0 to=5u
.end
```

One analysis per deck. Transient defaults to init=op. Also support `.op` with `.measure bias v(out)`,
and `.ac freq=1Meg` with `.measure gain v(out) mag` (or real, imag, phase in degrees).
Use `ac.freq=100k` to override a single AC frequency in Hz, including when the deck
takes it from a parameter. Other uses of that parameter keep their own value.
For a [frequency grid](stream.md#sweep-a-frequency), use `.ac dec 20 1k 1Meg`
for 61 points, `.ac oct 4 1k 8k` for 13, or `.ac lin 11 1k 2k` for 11.
The same phasor measurements apply at every point.
For a [Bode measurement](measure.md#measure-a-frequency-response), try
`.meas ac peak max vdb(out)` or `.meas ac lag find vp(out) when vdb(out)=0`.
Mirch reports phase in degrees.

In [linear RLC networks](../tests/ac/README.md#when-dc-has-many-solutions)
a floating capacitor voltage or a free DC winding current can coexist with
a unique AC response. Mirch checks that the DC source constraints agree.
Use `.op` to check whether the DC values themselves are determined.

Voltage differences use `v(a,b)`. Windowed transient operations default
to [TSTART, stop], with [TSTART](transient.md#transient-steps-and-initial-state)
normally zero. Use fall=1 for the first falling edge.

For the RC filter above, `.measure ready v(out) settled lower=.9 upper=1.1 to=5u`
asks for the earliest time after which the output stays within the
inclusive bounds through 5 µs. Expect about 2.303 µs. Supply one or both bounds, and use a
positive-duration window. See [settling and uncertain contacts](../tests/settled/README.md).

### CMOS inverter

```text
VDD vdd 0 1.8
Vin in 0 pulse(0 1.8 1n 100p 100p 2n 5n)
Mn out in 0 0 nmod w=1u l=180n
Mp out in vdd vdd pmod w=2u l=180n
.model nmod nmos (level=1 vto=0.45 kp=200u lambda=0.04)
.model pmod pmos (level=1 vto=-0.45 kp=100u lambda=0.04)
Cload out 0 20f
.tran to=6n maxstep=10p
.measure edge v(out) fall=1 level=0.9
```

## Independent sources

Sources support DC, AC (e.g. `V1 in 0 0 ac 1`), PWL(t0 v0 t1 v1 ...) starting at 0,
`PULSE(low high [delay [rise [fall [width [period]]]]])` and
`SIN(offset amplitude Hz [delay [damping [phase_deg]]])`.
The SPICE source waveforms `EXP`, `AM` and `SFFM` are unsupported.
The scalar function `exp(x)` remains available in DC expressions.

PULSE defaults to zero delay, one nominal step for each missing edge
and a high interval lasting the stop time. Omit the period for a single
pulse. During transient analysis `inspect` shows the one-shot as PWL
knots for the segments intersecting the run. This avoids inventing a
new cycle at the stop time.

The positional `.tran TSTEP TSTOP [TSTART [TMAX]]` uses TSTEP
for the edges even with a smaller TMAX. For `.tran to=100n maxstep=4n`
the nominal step is 4 ns. Omit `maxstep` on the named card to use one
fiftieth of the stop time. A
`tran.maxstep=` run override refines the solve without changing these
edges. For example, `PULSE(0 1 5n)` on the 4 ns card reaches 0.5 V
at 7 ns and stays high from 9 ns onward. Explicit rise and fall times
must be positive. A supplied period must cover rise, width and fall.

For a positive frequency `f`, let `u = max(0, t − delay)`. The source is
`offset + amplitude × exp(−damping × u) × sin(2π f u + phase_deg × π/180)`.
Delay (s) and damping (1/s) must be nonnegative. All three optional
arguments default to zero. For example, `SIN(.2 1 1k 100u 500 60)` holds
1.0660254 V through 100 µs, including the DC operating point. At 350 µs
it gives 0.64124845 V. AC excitation still uses the separate AC magnitude.
Use TONE for harmonic balance.

At the delay a derivative can jump. An exact-time sample returns the
arriving value, including for an ideal inductor voltage or capacitor current.
A topology requiring an unavailable instantaneous derivative at a corner
can fail explicitly. While a sine is active the solver caps the step at
1/16 of a period or less. The delay is a breakpoint, so waiting for the
trigger does not require sampling the inactive carrier.

[Check the one-sided limits](../tests/import_sin/check.py) with
`python3 tests/import_sin/check.py out/mirch`. Append `auto bdf` for
36 pairs of parallel RL paths spanning both winding polarities. The test
eliminates one current by KCL and compares 21 voltages per pair against
the forced response plus free decay. Its 40 µV budget at `rtol=1e-6`
tests these circuits only.

Linear inductors use `ic=` for current. To model saturation, use
[`L1 mid 0 l0=10u isat=10m lsat=2u rser=1`](physics-ir.md#five-checks-by-hand).
The high-current inductance `lsat` and series resistance `rser` each
default to zero. Saturating coils require a bias solve and cannot be
coupled with K.

G and E use p n cp cn gain. Diodes use `D1 p n model` and `.model model d (is=1e-14 n=1)`.
MOS parameters also include gamma, phi, cgs and cgd (constant F per device).
Add `delvto=8m` to a MOS line or edit `Mn.delvto=8m` to shift only that
device's signed threshold by +8 mV. See [model conventions](models.md#shift-one-transistors-threshold).

For reflection and transmission, use [`mirch ports`](ports.md) on an AC
deck without independent AC drive. It returns the full scattering matrix
at each frequency. [Connect Touchstone networks](ports.md#connect-a-measured-channel)
with `--network` and write Touchstone 2.0 with `--touchstone`.

## More cards

| Task | Syntax and worked circuit |
|---|---|
| Choose a subcircuit branch at elaboration | [`.if (divide)`, `.else`, `.endif`](../examples/range.cir) with [scope rules](hierarchy.md#select-a-circuit-at-elaboration) |
| Share rails across hierarchy | [`.global LOWLVPWR VPWR`](hierarchy.md#global-supply-nets) |
| Select a model bin policy | [`.bins fn ngspice47`](language.md#set-bin-rules-without-editing-a-library) |
| Repeat identical branches | [`.parallel {copies} rail` through `.endparallel`](../examples/million.cir) |
| Observe or change a repeated AC section | [`.cascade bus in out sections=1000 r=1 c=1p`, `.tap bus 500 mid`, `.edit bus 500 r=100 c=200p`](../tests/ac/trillion.cir) |
| Measure a mixer product | [`.hb freq=100Meg harmonics=7 freq2=101Meg harmonics2=2`](../tests/rf/switch.cir) with `.measure beat v(out) mag k=-1 l=1` for 1 MHz. For one tone omit both second-axis fields and `l`. |

## Using the interface

The input grammar is intentionally small. A file contains exactly one
analysis and zero or more measurement requests. A missing analysis, unknown
parameter or trailing token is an error. A leading `*` starts a comment
line. Use a leading `+` on the next line to continue a statement. It
separates tokens like a space. Blank lines and comments can intervene.
Continuations stay within the same file and library section. LF and CRLF
work alike. Diagnostics use the first line of the statement.
The optional `.end` ends that file. A source on the first line is a
device. With `--legacy`, the first line of the top file becomes a title and
`M` means milli and `F` means femto. In this mode a `$` at the start of a
line or after whitespace outside quotes introduces a comment through the
end of that physical line. This handles layout annotations like
`R1 a b 1.5 $layer=M1`. A node named `n$1` keeps its full spelling.
See also the [global port conflict check](hierarchy.md#global-supply-nets)
and the [three-argument limit check](#scalar-expressions-and-functions).
Other syntax follows the native grammar.

When a native wrapper starts with a device and includes a vendor library
that needs SPICE scales, supply a title **outside** the wrapper. For example,
the following reads `tia.cir` and all of its includes with SPICE scales,
preserving every device.

```sh
printf '* TIA\n.include "%s"\n' "$PWD/tia.cir" | out/mirch --legacy -
```

For an inherited ngspice deck, start with `mirch import path.cir`. This
[read-only inventory](../tools/import_spice/README.md) treats the first line
as a title, names each analysis and flags unsupported statements. Inspect
`mirch import path.cir --emit J1` before passing the translated text to
`mirch check -` or `mirch run -`. Control blocks stay inert and block emission
by default. For [reviewed inputs](../tools/import_spice/README.md#use-a-reviewed-directory),
`--strip-control` omits whole blocks, including their edits and outputs.
`--follow-includes` permits relative file reads within the deck directory.

The native reader rejects `.print`, `.plot`, `.probe` and `.save`. The importer
can translate simple `.print op` and `.print dc` requests and some AC probes.
For a transient, choose the readings with `.measure` or `--ask` and request
`--trace FILE` for [CSV, SPICE raw or NumPy samples](trace.md).

Numbers are finite decimal SI quantities with an optional exponent and
one scale prefix. Write `1Meg` or `1e6` for a megohm and `1m` for a
milliohm. On a capacitor, write `1` for one farad, `1n` for one nanofarad
and `1f` for one femtofarad. Native input rejects `1F` because a legacy
deck would read it as 10⁻¹⁵ F. Explicit units such as `1nF` are unsupported.
Parameters accept literals, references and scalar arithmetic. For example,
`.param base=1k load={base}` allows `R1 in out {load}`. The command line
can override `base=2k` or target only `R1.r=2k`. Each override must
resolve exactly once. Device overrides take precedence over parameters.

### Scalar expressions and functions

```text
.param x=3 x-2=11 unit=1k
.func twice(z) {2*z}
.func parallel(a,b) {a>0 && b>0 ? a*b/(a+b) : 0}
.param y='twice(x)'
V1 in 0 {y}
R1 in 0 parallel(unit,unit)+500
.op
.measure supply i(V1)
```

The two parallel 1 kΩ values contribute 500 Ω. Another 500 Ω in
series gives 1 kΩ. At 6 V, the source current is −6 mA.
The same scalar syntax works in parameters, numeric model fields,
device values, X arguments, subcircuit defaults and waveform arguments.

- Use `{(x-2)}` or `'x-2'` to force subtraction. An exact declared name
  wins in `{x-2}`, so this deck gives 11 for that spelling. Removing
  `x-2=11` makes it a subtraction with result 1. The same rule applies
  to other operator characters, as in `{a/b}`.
- Whitespace or a comma at the top level separates values. Use braces
  or single quotes for `'sqrt(x) + 1'`. Bare `sqrt(x)+1` works too.
  `PWL(0 max(1,2)+1 2 max(3,4)+5)` has two points, (0,3) and (2,9).
  At the start of a source value use `dc sin(x)` for a scalar sine.
  A standalone `SIN(...)` there denotes a waveform.
- Expressions use binary64, decimal literals with scale prefixes and
  names beginning with a letter or underscore. Arithmetic nesting,
  including function bodies, is limited to 32 levels. A single expression
  can invoke up to 65,536 user functions. Division or remainder by zero
  and nonfinite intermediate results are errors.

From strongest to weakest, the operators are `!`, powers `** ^`,
unary `+ -`, products `* / %`, sums `+ -`, comparisons
`< <= > >= == != <>`, `&&`, `||` and `test ? yes : no`. Comparisons and
logical operations give 0 or 1. Any nonzero condition is true. The
conditional, `if(test,yes,no)`, `ternary_fcn(test,yes,no)` and logical
operators check syntax in skipped operands without evaluating them.
For example `x>0 ? sqrt(x) : 0` is valid for negative x.

SPICE parameter powers use the **magnitude** of the base and group
left to right, matching ngspice 47. Thus `(-2)^3` gives 8, `-2**2` gives
−4, `2^-2` gives 0.25 and `2**3**2` gives 64. The remainder follows the
dividend's sign, so `-5%2` gives −1. Use `pow(-2,3)` for the signed result
−8. `pwr(-2,3)` gives 8. As in behavioral expressions, `pwrs(x,y)` gives
`sgn(x)*pwr(x,y)`. Thus `pwrs(-4,.5)` gives −2 and `pwrs(0,0)` gives 0.
The [checked language](language.md) has its own
dimensional rules and groups chained powers from the right.

Scalar functions include `abs`, `sqrt`, `min`, `max`, `hypot`, `exp`, natural
`log` and `ln`, `log10`, trigonometric functions and `int` (truncate
toward zero). Use `clamp(x,a,b)` or `limit(x,a,b)` for clipping between
unordered bounds. Only two-argument `limit` requires a seed.

`pwrs` and three-argument `limit` are native parameter extensions.
ngspice 47 rejected `pwrs` and sampled `limit(5,1,10)` as `limit(5,10)`,
giving 15 in a test where clipping gives 5. Mirch `--legacy` rejects
three-argument parameter `limit` to flag this ambiguity. Use `clamp`
for clipping in that mode.

Declare `.func name(a,b) {expression}` globally, in an included model
library or inside a [subcircuit](hierarchy.md#names-and-scope). Calls can
precede declarations. By default arguments evaluate once in the caller. The body
sees its own arguments first, then the parameters and functions of the
defining instance. A global function sees global bindings unless
[expanded at the call site](#choosing-the-sampling-scope).
Function names are case insensitive. Local helpers can shadow outer
functions. Conditional and distribution names are reserved. Duplicate
arguments, wrong arity, missing free names and recursive calls are errors.
These functions run during binding. Use [behavioral sources](devices.md#behavioral-sources)
for voltage-dependent laws.

Numbered model cards inside a subcircuit form a geometry family for
each instance. Mirch resolves their values using the instance parameters
and checks exact names and families at each scope, starting locally.
A dot in a declared model name is part of that name.

### Statistical parameters

An active distribution call requires an explicit `--seed N` (an unsigned
64-bit decimal integer, including zero). Without one the diagnostic is
`E_STOCHASTIC`. Mirch checks the syntax of unused distribution parameters
and defers sampling until the first read. An inactive expression arm
consumes no sample. Calling a function with zero variation still requires
a seed.

```sh
out/mirch --seed 17 --record - <<'CIR'
.param sheet=gauss(1000,.06,3)
.subckt element p
.param r=agauss(sheet,5,1)
R1 p 0 {r}
.ends
Vleft a 0 1
Vright b 0 1
XA a element
XB b element
.op
.measure left i(Vleft)
.measure right i(Vright)
CIR
```

Each resistor sees the same lot value (mean 1000 Ω, standard deviation
20 Ω) plus its own 5 Ω standard deviation mismatch. The difference in
resistances therefore has standard deviation √2 × 5 Ω. One sample is
held across a solve, including every point of a sweep.

| Call | Sample with nominal value m |
|---|---|
| `agauss(m,a,k)` | m + (a/k) Z |
| `gauss(m,r,k)` | m + (m r/k) Z |
| `aunif(m,a)` | m + a U |
| `unif(m,r)` | m + m r U |
| `limit(m,a)` | m − a or m + a, with equal probability |

Z is standard normal and U uniform between −1 and 1. Use nonnegative
absolute variations a, fractional variations r, and positive sigma counts
k. Three-argument `limit(x,a,b)` clips without consuming a sample.
Other recognized distributions such as `bif` are unsupported.

With the default `--sampling native`, a named parameter captures its draw once. Local parameters, formal defaults
and X assignments use the instance path. Direct calls in model or device
fields belong to that named card. Native names ignore case. A checked
model import also uses the library path to distinguish independent libraries.
Changing names or moving an imported library can change its sample.
Synchronized `.parallel` copies and device multiplicity share a sample.
Use separate X calls for independent mismatch.

The key combines the seed, scope, definition kind and name, then counts
active calls within that definition. Unrelated parameters and evaluation
order across definitions do not affect it. Changing the active calls
within one expression can change subsequent draws there. The generator
uses 64-bit mixing and Box–Muller normal variates. Preserve the executable,
inputs and seed for replay. Other simulators use different sequences.

#### Choosing the sampling scope

Use `--sampling ngspice47` for SPICE libraries that expand a distribution
at each use. This applies to native decks and SPICE declarations imported
by a checked experiment. Supply `--seed N` as usual. Omitting the policy
selects `native`, including under `--legacy`.

```sh
out/mirch --sampling ngspice47 --seed 17 --record - <<'CIR'
.param draw=agauss(0,5m,1)
.subckt sensor a b
.param offset={draw}
V1 a 0 {offset}
V2 b 0 {offset}
.ends
Xa a b sensor
Xb c d sensor
.op
.measure within v(a,b)
.measure across v(a,c)
CIR
```

The two readings inside each sensor are identical. Across sensors the
difference has standard deviation √2 × 5 mV. Repeat with `--sampling native`
and the difference is always zero. Moving the call directly into the
definition of `offset` changes the result again.

| How a quantity is declared | `native` | `ngspice47` |
|---|---|---|
| Top-level `.param draw=agauss(...)` | One draw for the deck | Each use draws again |
| Local `.param` or formal default containing a distribution | One per instance | Each use draws again |
| `.param held={draw}` or a longer alias chain | Reuses the named value | Captures once where the alias binds |
| X argument `offset={draw}` | Reuses the named value | Captures once per assignment |
| `.func f(x) {agauss(x,...)}` | One draw per call | One draw per expanded call |
| `.param held=f(1)` | One per defining scope | One per defining scope |
| Call directly in a model or device field | One per bound field | One per bound field |

For shared process variation in compatibility mode, capture the draw in
a global alias. For mismatch, capture it in a local alias. A per-use
expression resolves geometry at the use site. Function arguments expand
at each reference, so `diff(x) {x-x}` applied to a draw can yield a
nonzero result. An inactive branch consumes no sample. Once bound,
device and model values stay fixed through Newton iterations, time steps,
linearization and source sweeps. Devices using the same model card share
its sampled fields. Multiplicity and finger count do not create new
draws. Use separate instances for independent mismatch.

This policy covers scalar sampling within Mirch's supported syntax.
Conflicting declarations, a local name hiding a global per-use draw
and ambiguous three-argument `limit` are rejected. Use `clamp` to clip.
For a random topology selector, capture a scalar alias before `.if`.
A per-use expression has no single editable derivative coordinate.
[Local PDK profiles](pdk.md#keep-a-local-process-with-your-project) can
require a policy. [Recorded studies](stream.md#repeat-a-statistical-sample)
retain it alongside the seed.

Run the [scope comparison](../tests/statistical/scope.py) with
`python3 tests/statistical/scope.py out/mirch "$NGSPICE"` using ngspice 47.
Two matched sensors share a 3 mV standard deviation process shift and
each has 4 mV independent mismatch. Their predicted correlation is
9/25. At differential gain 10, the predicted output standard deviation
is 56.57 mV. With seeds 0 through 2047, Mirch gave 56.16 mV and 781
outputs outside ±50 mV. In native mode this particular wrapper cancels
both contributions. The script also runs 512 independent reference
trials, checks six standard errors around the predictions and tests
the halving of mismatch as area quadruples. See the
[public GF180 qualification](../bench/gf180/README.md#does-mismatch-shrink-as-the-square-root-of-area)
for a real statistical library.

## Run and inspect a deck

Read standard input with `out/mirch -`. Includes from this stream must
be absolute. An included file can itself use paths relative to its own
directory. There is no startup file, executable control language or search
path. Use `--stream` (also `--batch`) with a case ID, quoted path
and optional edits per line. Cases bind afresh by default. With `--reuse`,
a named input is checked against disk and `-` selects the original frozen
snapshot. [Session semantics](stream.md) cover escaping and invalidation.

- `--check` parses and elaborates one case. Success is silent by default.
  `check DECK --json` returns `solve=not_run` with `status=ok` or
  `status=invalid` and an `error`. Convergence and connectivity are checked
  at solve time.
- `--inspect` prints device names, source locations, pins and effective
  values. Use [`inspect DECK ITEM --json`](stream.md#inspect-before-solving)
  to select one device, node or measurement.
  A crossing or settling query reports its time in seconds and
  gives the threshold unit in `signal_unit` (V, A or K).
  For [replicas](../tests/parser/README.md) it shows the scaled
  circuit. Use `examples/million.cir` to compare the two representations.
- `bias DECK [DEVICE]` solves the [DC operating point](bias.md) and shows
  node voltages, signed pin currents, charges and transistor slopes.
- `--trace FILE` creates a new [transient waveform](trace.md).
  Choose `.raw` for ngspice binary, `.npy` for a memory-mappable NumPy
  array or any other suffix for CSV. The first column is time in seconds.
  Tracing selects the ordinary transient integrator. Check the solve
  status before consuming the file. CSV can be partial on failure.
  Repeat `--trace-probe NAME` to save just the **signals** behind named
  primitive measurements, in that order. For instance, trace the raw output
  voltage and source current through a portion of a rise with
  `out/mirch run examples/filter.mi --experiment charge --trace rise.csv --trace-probe high --trace-probe charge_in --trace-window 1us 2us`.
  The window includes both ends and keeps only existing rows. A short
  interval can have no samples. Filtering never changes the step grid or
  inserts interpolated points. Use the deck’s time syntax, e.g. `1u 2u`
  for native input. Derived results such as elapsed times have no single
  signal. Select their inputs instead.
  Open the file in the [offline viewer](plot.md) or convert a sampled
  signal for [GTKWave](../tools/vcd.md) with
  `python3 tools/vcd.py rise.csv rise.vcd --logic 'high[V]=0.7,0.8'`.
- `--generic` disables the measurement shortcuts for AC and transients.
  DC initialization still uses its independently checked shortcuts.
  `--fold` tries [equal-voltage classes](../tests/quotient/coupled.md) and
  [repeated components](../tests/quotient/README.md) on transient decks.
  `--feed` tries [monotone CMOS forests](../tests/feed/README.md)
  and accepts mixed batches with operating points. `--logic`, `--memory`
  and `--extract` are additional solver preferences. Choose at most one.
  Only automatic and generic runs accept a full trace. Check the method
  and unknown counts to detect fallback.
- `--stage-charge` uses [both SDIRK stages](../tests/stage_charge/README.md)
  for full-window integrals of grounded independent voltage-source currents.
  This transient method rejects other current integration windows, prebias,
  lines, traces and sensitivity analysis. It keeps the ordinary voltage and
  point measurements. The selected method is `sdirk2-charge`.
- `sensitivity` returns [local derivatives](sensitivity.md).
  For a shared top-level `.param`, use `sensitivity --wrt NAME`. This
  follows the override through the whole native deck. Read
  [the stencil limits](../tests/gradients/shared.md) before sizing near a
  bin cut or a moving event.
  Use `--wrt M1.w` or `--wrt R1.r` for one resolved field. Available
  compact geometry is included by default. Check `refused_geometry` in
  JSON for omitted fields or use `--compact-geometry` to require them.
  `--no-compact-geometry` skips compact dimensions. For transient
  `max` and `min`, refine the time grid around a unique interior winner.
  [Piecewise-linear transmission lines](../tests/line/README.md#transient-sensitivities)
  use numerical perturbations for fixed transient samples and integrals.
  Request one flight-time derivative with `--wrt T1.td`.
  `compare` evaluates [constraints and tradeoffs](../bench/decision/README.md).
  The [evidence index](evidence.md) links to noise, skew, fault, tolerance
  and disturbance analyses with their own input restrictions.

## DC gain and port resistance

```text
Vin in 0 1
R1 in out 1k
R2 out 0 3k
.tf v(out) Vin
```

`.tf OUTPUT SOURCE` returns three named results directly. The divider
above gives `gain` = 0.75, `rin` = 4 kΩ and `rout` = 750 Ω. The output
test holds Vin fixed, leaving R1 and R2 in parallel. Keep the load for
loaded resistance or remove it to measure the amplifier alone.

Use `v(p)`, `v(p,n)` or `i(Vsense)` for the output. The input must be an
independent voltage or current source. `gain` is the signed derivative
of that output with respect to the source at the solved operating point.
Currents run from the first terminal to the second. Reversing a sense
source reverses current gain. Equal quantities give a dimensionless
ratio (unit `1`), voltage per ampere gives `Ohm` and current per volt
gives `S`. The AC amplitudes and phases have no effect.

For `rin`, Mirch divides incremental source voltage by current delivered
to the circuit. For `rout`, it applies a test current across the voltage
probe or varies the sensing voltage source itself. Other independent
sources keep their bias with zero increment. Feedback remains active.
An active circuit can have negative resistance. Zero incremental
conductance gives `zero_conductance` without a value. The row is
`incomplete` and retains the other results. A singular bias or linear
system fails the solve.

An unloaded, insulated BSIM4 gate draws no DC current even with
distributed gate resistance. For `rgatemod=3`, the transfer calculation
keeps the two series conductances separate at the gate midpoint to
avoid a spurious leakage path. A proposed common voltage on an idle
gate network must pass the original current balance check.

Try `out/mirch run tests/tf/amplifier.cir Vin.dc=.5`. Changing the gate
bias from 0.8 V to 0.5 V reduces the common-source gain magnitude from
4 to 1. The [checks](../tests/tf/check.py) also compare this derivative
against separate operating points. DC-equivalent T lines and settled
switch states are supported. A discrete switch at its active threshold
has no two-sided small-signal response. Move the bias away from it.
Use one `.tf` per deck without `.measure`, `--ask`, `.parallel` or `.cascade`.

At a bridge null, a tiny gain can change sign when one arm changes by a
single representable resistance step. For passive DC networks with up to
12 nodes and 12 resistive edges, Mirch can recheck that difference with
[weighted forest sums](../src/ac_null.cpp) before rounding. On larger
resistive meshes, proportional divider arms can still prove a zero
differential. Capacitors open and inductors short at DC.
This checks numerical balance only.
Include the actual resistor tolerances before assigning a trip polarity.

For an independent numerical check, run
`python3 tests/tf/bridges.py out/mirch`. It computes exact rational
two-port impedances on 3,072 resistor networks. The optional
[extreme cases](../tests/tf/bridges.py) include weak contacts where
Mirch can still report `E_RESIDUAL` on the original branch equations.

## DC source sweeps

```text
Vin in 0 0
R1 in out 1k
R2 out 0 2k
.dc Vin 0 1 0.05
.measure output v(out)
.measure supply i(Vin)
```

`.dc SOURCE START STOP STEP` sweeps one constant independent V or I
source in volts or amps. Use a negative step for a descending grid.
Both endpoints are included. Choose a nonzero step. If it does not
divide the interval, only the final step is shortened. For example,
`.dc Vin 0 .85 .02` returns 44 points ending at .84 and .85 V. Near
integer ratios allow for literal roundoff so the endpoint occurs once.
Interior values use a fused multiply-add of
the binary64 step and index with the start. The example gives 21
operating points with `v(out) = 2 v(in) / 3`. The sweep replaces the
nominal drive throughout the analysis. A direct `Vin.dc=` override
conflicts with that request. Parameters can set the three grid values.

Ask for an `.op` measurement, including via `--ask`. JSON returns one
case with `sweep.source`, `unit`, `start`, `stop`, `step`, `count` and
an ordered `sweep.points` array. Each point has its own `value` for the
drive and `results` for all measurements. There is no scalar case value.
A failed point stops the sweep. Check `solve` first. A partial series
contains only the preceding solved points, with `sweep.failed_point`
(one-based), `sweep.failed_value` and the usual `error`. Each case,
including a stream request, starts independently. Limit one sweep to
100,000 points and one million measurements plus reported free nodes.

For a [family of transistor curves](../tests/dc/family.cir), name a
second, distinct source and its grid on the same line.

```text
.dc Vd 0 1.2 .05 Vg 0 1.2 .2
```

The first source runs fastest. Here each gate voltage gets one row
of 25 drain points, always in the requested direction. The seven rows
share a flat `sweep.points` array in gate order. The first axis retains
its six fields, including `count` = 25. Read the same six fields for
the second axis in `sweep.outer` and its drive in each point's
`outer_value`. On failure, read `failed_outer_value` alongside
`failed_value`. The failure index and size limits cover the entire grid.
Either axis accepts a constant V or I source and its own signed step.

The first point uses the ordinary DC solve, including any `.nodeset`
hints (`seed` = `initial`). Within a row, warm starts use the preceding
solution, including internal device voltages (`previous`). Each new row
starts from the preceding row's **first** solution (`previous_row`).
An undetermined off-state stack discards that seed (`after_cutoff`).
If warm Newton stalls, Mirch can bisect the change in drive and retry
from an intermediate solution. Near a fold it can also add temporary
conductance toward a moving bias. Each point reports any
`dc_substep_attempts` (intermediate drives) and `dc_shunt_attempts`.
Only solutions of the original equations at requested drives appear
in the series.
**Different directions and step sizes can reach different equilibria.**
A DC sweep cannot certify stability or predict transient switching.
Try [the latch in both directions](../tests/dc/README.md#which-equilibrium).

### Sweep an existing operating point from a stream

Append `--dc SOURCE START STOP STEP [SOURCE START STOP STEP]` after
the edits and any `--ask` probes of an `.op` or checked `op()` case.
The same rules apply. Use literal values, with units for checked input.
This [current mirror](../tests/mi_device/mirror.mi) should draw the
bias current at zero offset. The last request returns to its nominal bias.

```sh
out/mirch --stream --reuse --record <<'CASES'
curves tests/mi_device/mirror.mi --experiment match --dc offset -20mV 20mV 20mV bias 10uA 20uA 10uA
nominal - --experiment match
CASES
```

The run record preserves the request words in `request.analysis` and the
actual grid in `experiment.sweep`. A conflicting direct override of the
swept source (`.dc` in native input, `.value` in checked input) is invalid.
