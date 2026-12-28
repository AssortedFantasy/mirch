# SPICE-style input

Use positional cards for existing generators, conventional terminal
order and compact model files. For unit-checked expressions such as
`1nF` and named experiments, see the [checked language](language.md).
Both feed the [same circuit and solver](core.md).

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
questions for each edit.

Use `.lib "views.lib" typical` to select a named [process
section](pdk.md#bring-your-own-electrical-library) or `.include "cards.inc"`
to read the full file. Relative paths use the directory of the source
that contains the directive.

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
Use `ac.freq=100k` to override the AC frequency in Hz, including when the deck
takes it from a parameter. Other uses of that parameter keep their own value.
Voltage differences use `v(a,b)`. Windowed operations default to [0, stop]. Use fall=1 for first falling edge.

`.measure ready v(out) settled lower=.5 upper=1.1 from=5.1n to=7n`
asks for the earliest time after which the output stays within the
inclusive bounds through 7 ns. Supply one or both bounds, and use a
positive-duration window. See [settling and uncertain contacts](../tests/settled/README.md).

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

Sources support DC, AC (e.g. `V1 in 0 0 ac 1`), PWL(t0 v0 t1 v1 ...) starting at 0,
PULSE with seven arguments and positive rise and fall, and `SIN(offset amplitude Hz)`.
SIN starts at its offset, uses positive frequency and limits the transient
step to at most 1/16 of a period. Phase, delay and damping arguments are
unsupported. A topology requiring an unavailable instantaneous derivative
at a corner can fail explicitly. L inductors use ic= for current.
G and E use p n cp cn gain. Diodes use `D1 p n model` and `.model model d (is=1e-14 n=1)`.
MOS parameters also include gamma, phi, cgs and cgd (constant F per device).
Add `delvto=8m` to a MOS line or edit `Mn.delvto=8m` to shift only that
device's signed threshold by +8 mV. See [model conventions](models.md#shift-one-transistors-threshold).

For a fixed resistor with a model, use `R1 in out quiet 1k` and
`.model quiet RES (T_ABS=-273.15 TCE=0)`. Absolute zero suppresses this
resistor's Johnson noise while retaining its conductance. Omit `T_ABS`
for ordinary thermal noise. Other fixed temperatures and nonzero
temperature coefficients are unsupported. With noiseless resistors
`noise` integrates the sampled spectra and declines equilibrium sample
differences.

For reflection and transmission, use [`mirch ports`](ports.md) on an AC
deck without independent AC drive. It returns the full scattering matrix
at each frequency. [Connect passive Touchstone networks](ports.md#connect-a-measured-channel)
with `--network` and write Touchstone 2.0 with `--touchstone`.

## Behavioral sources

Use a B source to impose a voltage between its first and second pins or
a current flowing from the first to the second. E and G accept the same
voltage and current equations with `VALUE=`. A floating PWM driver can
reference its switching node directly.

```text
.param gain=250
Bcmp gate sw V={LIMIT(2.5 + gain*V(ramp,cmd), 0, 5)}
Bload out 0 I={1m*PWR(V(out),2)}
Ebuffer drive 0 VALUE={2.5 + 2.5*tanh(100*V(ramp,cmd))}
Gclip 0 sense VALUE={IF(V(err)>0, 1m*V(err), 0)}
Gcurve 0 load TABLE {abs(V(ctrl))} = (0,0) (1,2m) (3,3m)
```

Use `V(node)` or `V(p,n)` for up to 32 distinct voltage pairs. Parameters
are local to the instance, with `TEMP` reserved for ambient °C. Use
`+ - * /`, parentheses, `abs`, `min`, `max`, `sqrt`, `exp`, `ln`, `tanh` and
`PWR(x,y)` for |x| raised to y. `LIMIT(x,a,b)` or `clamp(x,a,b)` clips x
between the two bounds, in either order. `IF(test,yes,no)` and
`test ? yes : no` accept `< <= > >=`, `&` and `|`. Nonzero is true.
Only the selected arm contributes to the result.

`table(V(ctrl),0,0,1,2m,3,3m)` uses the same curve as the G card above
for positive control voltages. Supply 2 to 256 pairs of signed literals
or parameter names in strictly increasing input order. The output holds
at each end and interpolates linearly inside.

Newton and AC use the active derivative. Small-signal noise analysis
uses this derivative to transfer noise and reports
`ideal_behavioral_source` for these noiseless equations.
TABLE and LIMIT take the
right-hand input slope at a corner. A hard comparator can jump and a
narrow pulse can fall between samples. These expressions do not schedule
events. For transient switching, use a finite-slope transition as in
`Bcmp` or `Ebuffer` and refine `maxstep` to check the measurement.
Read the output branch with `i(Bcmp)` or `i(Ebuffer)`. To measure a
behavioral current source, put a zero-volt V sensor in series.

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
Both endpoints are included. Choose a nonzero step that divides the
interval into whole steps. Interior values use a fused multiply-add of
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

The first point uses the ordinary DC solve, including any `.nodeset`
hints. Each subsequent warm solve uses the previous
solution, including internal device voltages. Read each point's `seed`
(`initial`, `previous` or `after_cutoff`). An undetermined off-state
stack discards the seed. A stalled Newton iteration can retry with
temporary conductance toward the last bias. Each point reports any
`dc_shunt_attempts`. Accepted points satisfy the original equations.
**Different directions and step sizes can reach different equilibria.**
A DC sweep cannot certify stability or predict transient switching.
Try [the latch in both directions](../tests/dc/README.md#which-equilibrium).

## Current-controlled sources

```text
Vdrive in 0 1
Rin in tap 1k
Vsense tap 0 0
Fmirror 0 copy Vsense 2
Rload copy 0 500
Hread out 0 Vsense -3k
.op
.measure copy v(copy)
.measure output v(out)
.measure mirrored i(Fmirror)
```

`Fmirror` sends twice the signed current of `Vsense` from its first pin
to its second. Here 1 mA flows into the first pin of the zero-volt
sensor, so the load receives 2 mA and `v(copy)` is 1 V. `Hread` sets
`v(out,0)` to that same **sensor current** times −3 kΩ, giving −3 V.
Swapping the sensor pins reverses both outputs. The H output has its
own branch current, measurable as `i(Hread)`.

Use a named independent V source, including forward references and
relative paths like `Xsense.Vread`. A subcircuit resolves its own local
devices first and cannot silently capture a source in a parent instance.
Inspection reports the resolved current in `control`. Both cards accept
signed scalar gains or parameter references. Try `Hread.gain=1k`.
Operating point, transient, AC and harmonic balance support these linear
cards. Noise and sensitivity do not accept F or H.

Use `POLY(n)` for a weighted sum with a constant term. In this example
the voltage follows the midpoint of two rails. The current is twice
the first sensor current minus the second, plus 1 µA.

```text
Eref mid 0 POLY(2) (vp,0) (vn,0) 0 .5 .5
Fsum out 0 POLY(2) Vfirst Vsecond 1u 2 -1
```

E and G read voltage pairs. F and H read voltage-source currents.
Supply exactly one constant followed by one gain per control. A missing
gain or higher-order term stops elaboration. Inspection shows the auxiliary
sources that form the sum. The named output retains its pins and its
total current. See the [TL072 checks](../bench/macromodel/README.md).

Try both cards in the [loaded amplifier](../examples/amplifier/README.md).
Its first band entry and overload recovery give opposite load rankings.

## Switches

```text
Vrail in 0 1
Vgate gate 0 pwl(0 0 10u 1 20u 0)
Sload in out gate 0 pass OFF
Rload out 0 100
.model pass SW(Ron=1 Roff=1Meg VT=0.5 VH=0.1)
.tran to=20u
.measure closed v(out) rise=1 level=0.5
.measure opened v(out) fall=1 level=0.5
.measure charge i(Sload) integral
```

The independent control ramp closes the switch at 6 µs and opens it
at 16 µs. `Sload` senses the voltage of its third pin relative to its
fourth. For current control, write `Wload in out Vsense pass` with
`.model pass CSW(Ron=1 Roff=1Meg IT=0.5m IH=0.1m)`. A W device senses
current into the first terminal of a named independent voltage source.

Both models use finite positive resistances. Defaults are 1 Ω on and
10¹² Ω off, with zero threshold and hysteresis. The switch closes above
`VT+VH` and opens below `VT-VH`, or `IT+IH` and `IT-IH` in amperes. The
half-width must be nonnegative. Inside the band, including equality, the
previous state holds. The last instance word selects the initial state,
`OFF` by default. The DC solve may change it to meet the control conditions.
Feedback without a consistent state can fail with `E_SWITCH`.

Discrete switches support `.op` and the general SDIRK2 transient path.
Both integration stages use the last accepted conductance. Mirch retries
a step at a detected control crossing, holds capacitor voltages and
inductor currents through the event, and solves for the outgoing algebraic
values. A point at the boundary reads the arriving limit. A jump contributes
zero area to a current integral. As with other sampled waveforms, refine
`maxstep` and tolerances if a control could cross and return between samples.
See the [feedback oscillator checks](../tests/switch/README.md).

Lines, prebias, moving storage, stage-charge quadrature and sensitivity
are unsupported with discrete switches. The event solve requires storage
that can be reimposed as initial conditions. It handles fixed MOS1 gate
capacitances and saturating inductors. A device with inaccessible internal
charge can fail at the first transition.

### Smooth voltage control

Use `Sload in out gate 0 pass` with
`.model pass VSWITCH(Ron=1 Roff=1Meg VON=1 VOFF=0)` for a continuous
transition. The four values shown are the defaults. `VON` and `VOFF`
must differ. Either ordering works. This model has no memory or initial
state. Between the endpoints, let u be the fraction of the control span
from `VOFF` to `VON`. The fraction of the change in log resistance is
3u² − 2u³. Outside the transition the resistance stays at the corresponding
endpoint value. At 0.5 V the example presents 1 kΩ.

Use `i(Sload)` in DC, transient and AC. The AC response includes both the
change in voltage across the channel and the change in conductance with
control voltage. See the [sign check](../tests/switch/README.md#small-signal-sign).

## Measuring the time between crossings

Measure the inverter's propagation delay at 900 mV by adding a crossing
pair to the inverter deck above.

```text
.measure delay trig v(in) rise=1 level=.9 targ v(out) fall=1 level=.9
```

Mirch reports three results in seconds. `delay.trig` and `delay.targ` give
the two event times. `delay` is the signed difference **target − trigger**,
using the same [elapsed time calculation](../tests/mi_derived/README.md)
as a checked experiment. All three names must be unique ignoring case.

Each side takes a voltage or current probe, `level`, either `rise=N` or
`fall=N`, and optional `from` and `to` limits. The two counts start at one
in their own windows. The target can come first. In the
[two-pulse example](../tests/trig_targ/edges.cir), the second rise is at
11 ns and the first fall is at 3 ns. Their difference is **−8 ns**.
Request the second fall to measure the 2 ns width of the second pulse.

```sh
out/mirch run tests/trig_targ/edges.cir \
  --ask 'second trig v(targ) rise=2 level=.5 targ v(targ) fall=2 level=.5'
```

If either event is missing or uncertain the interval has no value.
Uncertainty takes precedence over absence. Inspect the two event statuses
to see which one failed. The interval inherits the [crossing rules](#interpreting-a-result)
and numerical limits of both inputs. Check [sampling and confirmation
times](stream.md#line-protocol) before using a small
difference between late events.

## Local models and junction FETs

A `.model` inside a `.subckt` belongs to each invocation. A device can
refer to a later local declaration. Lookup walks from that instance
toward its parent instances, then to the global cards. Local declarations
can use subcircuit parameters, so two calls can give the same local
model name different values. Inspect the qualified name on the device.

Here a P-channel pair drives a voltage amplifier with unity feedback.
The ideal tail source supplies 1 mA. The difference between the two
1 kΩ drops drives the output through a gain of 1000. The small but
finite input error leaves the output at about −2.99788018 V.

```text
Vneg vn 0 -15
Vin in 0 -3
Iref 0 s 1m
Jin l in s pair
Jfb r out s pair
Rl l vn 1k
Rr r vn 1k
Eamp out 0 r l 1000
.model pair pjf (vto=-1 beta=1m is=1p)
.op
.measure output v(out)
```

Use `Jname drain gate source model [area]`. The optional positive area
multiplies channel current, gate junction currents and charge. Use
`NJF` or `PJF` level 1. Both polarities use a threshold in the normalized
N-channel frame, so a depletion-mode PJF also takes a negative `VTO`.
Drain and source may exchange roles. Inspect terminal currents, charges,
`vgs`, `vds` and the drain derivative `gm` with `bias --json`.

| Model fields | Defaults in order | Effect |
| --- | --- | --- |
| `VTO BETA LAMBDA` | −2 V, 100 µA/V², 0 V⁻¹ | Square-law channel with channel-length modulation |
| `IS N` | 10 fA, 1 | Gate junctions with a cubic reverse tail below −3 emission-scaled thermal voltages |
| `CGS CGD PB FC` | 0 F, 0 F, 1 V, 0.5 | Depletion charge with linear capacitance continuation above FC × PB |
| `TNOM TCV BEX` | 27 °C, 0 V/K, 0 | Subtract TCV × temperature change from VTO and multiply BETA by the absolute temperature ratio raised to BEX |
| `EG XTI` | 1.11 eV, 0 | Gate saturation-current activation energy and temperature exponent |

`.temp` also adjusts the junction potential and capacitances. Use
0 ≤ FC ≤ 0.95. Unrepresentable saturation current or a nonpositive
corrected potential for a charged junction fails with `E_RANGE`.
Series resistance, noise coefficients, instance temperature and
higher levels are unsupported. Use explicit resistors for series drops.
Use a DC or prebias start for transient analysis.

If direct DC and shunt continuation both fail, Mirch can retry with
zero drive on grounded voltage sources whose other node touches just
one additional terminal, ignoring ordinary capacitors and grounded
resistors in this count. It ramps those drives while keeping shared
rails fixed, then checks the original unshunted equations. For a circuit
with several stable states this procedure cannot specify a power-up
history. Use explicit stimuli when history determines the outcome.

Run `python3 tests/amplifier/check.py out/mirch --ngspice /path/to/ngspice`
to compare DC currents and complex gate-driven responses at −40, 27
and 125 °C, including cutoff, reversed polarity, swapped current
direction and a forward-biased junction beyond FC × PB.

## Linear transformers

```text
Vin in 0 ac 1
Rsource in p 10
Lp p 0 1m
Ls s 0 1m
Kcore Lp Ls 0.99
Rload s 0 100
.ac freq=10k
.measure output v(s) mag
.measure primary i(Lp) phase
```

At 10 kHz the loaded output is 0.892107 V. `Kcore` references two
constant linear inductors by name. Forward references, local names
in subcircuits and paths like `Xa.Lp` work. The first pin of each L is
dotted. With positive k, increasing current into that pin induces positive voltage
at the other dot. Reversing either winding or negating k reverses the
polarity. Override `Kcore.k=-0.99` to try it. Probe each winding current
by its L name. The K card has no terminals or branch current of its own.

Mutual inductance is `M = k √(Lp Ls)` in henries. Use one declaration
per distinct pair, with −1 ≤ k ≤ 1. An omitted pair has zero coupling.
Mirch checks the [complete energy matrix](../tests/magnetics/README.md)
before solving. Perfect coupling can constrain the initial voltages or
make the circuit singular. Coupling supplies no electrical return path.
For an [isolated AC secondary](../tests/magnetics/README.md#isolated-ac-windings),
use `Ls s r 1m`, `Rload s r 100` and measure `v(s,r)`. Ordinary AC can use
local voltage differences on floating groups of R, L, C, K and independent
sources. See `stats.ac_references` for the local origins. No ground path is
added. A probe such as `v(s)` without a shared reference has status
`undefined_reference`. DC bias, transient initialization and sensitivity
retain their separate solvability requirements.

Use K for operating point, AC, transient or harmonic balance in native
decks. Noise and DC or transient sensitivity reject K; AC sensitivity
differentiates `K.k` and the mutual-inductance contribution to each winding `L`.
Specify winding resistance separately. This model omits saturation, hysteresis,
remanence and core loss.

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
`M` means milli and `F` means femto. All remaining syntax uses the native grammar.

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
`mirch check -` or `mirch run -`. Control blocks stay inert and block emission.

Numbers are finite decimal SI quantities with an optional exponent and
one scale prefix. Write `1Meg` or `1e6` for a megohm and `1m` for a
milliohm. On a capacitor, write `1` for one farad, `1n` for one nanofarad
and `1f` for one femtofarad. Native input rejects `1F` because a legacy
deck would read it as 10⁻¹⁵ F. Explicit units such as `1nF` are unsupported.
Parameters accept literals, references and scalar arithmetic. For example,
`.param base=1k load={base}` allows `R1 in out {load}`. The command line
can override `base=2k` or target only `R1.r=2k`. Each override must
resolve exactly once. Device overrides take precedence over parameters.

Use `{(expression)}` for arithmetic. For example, `.param base=1k gain=2`
and `R1 in out {(base * gain + 50)}` give 2050 Ω. Editing `base=2k`
changes it to 4050 Ω. The outer parentheses distinguish `{(r-1)}`,
a subtraction, from `{r-1}`, a reference to the name `r-1`. Operands
are numbers and simple names beginning with a letter. Use unary signs,
parentheses, multiplication, division, addition and subtraction.
Multiplication and division have higher precedence than addition and
subtraction. Scalar functions include `abs(x)`, `sqrt(x)`, `min(x,y)`,
`max(x,y)` and `pwr(x,y)`. SPICE `pwr` raises **the magnitude** of `x`
to `y`, so `{PWR(-2,3)}` is 8. Braces can enclose expressions directly
when they contain parentheses or spaces, as in `{1.184*PWR(n,2)}`.
For `{2*width}` or `{a/b}`, an existing parameter named exactly like the
contents takes precedence over arithmetic. Use outer parentheses to
force arithmetic. Each operation uses binary64. Nonfinite intermediate values,
division by zero and nesting beyond 32 levels are errors. Use
[the checked language](language.md) for dimensional analysis.

For historical SPICE input, value fields also accept quoted arithmetic
(`'1e-9 + 2*x'`), bare parameter names (`w=width`), and scalar calls
such as `sqrt(9)`. Quote compound expressions containing spaces or a
function followed by another operator, for example `'sqrt(x) + 1'`.
Separate waveform arguments with whitespace or commas. `log` and `ln`
use the natural logarithm. `int` truncates toward zero. `pow(-2,3)`
returns −8 while `pwr(-2,3)` returns 8.

Numbered model cards inside a subcircuit form a geometry family for
each instance. Mirch resolves their values using the instance parameters
and checks exact names and families at each scope, starting locally.
A dot in a declared model name is part of that name.

A library can define an unused parameter with a distribution function
such as `AGAUSS` or `UNIF`. Mirch checks the syntax and defers evaluation
until the parameter is read. Reading it in a deterministic experiment
raises `E_STOCHASTIC`. Mirch never draws a sample or substitutes a mean.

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
- `--trace FILE` creates a new CSV file, with seconds followed by V and A
  columns. It selects the ordinary transient integrator. Check the exit
  status before consuming a trace, which may be partial on failure.
  Repeat `--trace-probe NAME` to save just the **signals** behind named
  primitive measurements, in that order. For instance, trace the raw output
  voltage and source current through a portion of a rise with
  `out/mirch run examples/filter.mi --experiment charge --trace rise.csv --trace-probe high --trace-probe charge_in --trace-window 1us 2us`.
  The window includes both ends and keeps only existing rows. A short
  interval can have no samples. Filtering never changes the step grid or
  inserts interpolated points. Use the deck’s time syntax, e.g. `1u 2u`
  for native input. Derived results such as elapsed times have no single
  signal. Select their inputs instead.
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
- `sensitivity` returns [local derivatives](../bench/gradients/README.md).
  `compare` evaluates [constraints and tradeoffs](../bench/decision/README.md).
  The [evidence index](evidence.md) links to noise, skew, fault, tolerance
  and disturbance analyses with their own input restrictions.

## Physical conventions

Voltages are node differences. Current is positive into the first pin.
Current **delivered** by a supply is `-i(VDD)`. The integral of current
has units C. The voltage integral uses V·s. AC uses real drive amplitudes
and exp(+jωt). Specify one frequency in Hz per case. A source with a
waveform uses its time-zero value for DC.

Use `i(name)` for solved branches such as V, E, H or L. In `.op` and `.tran`
you can also probe R, fixed C, voltage-dependent C, I, G, F, S, W and ordinary Shockley diodes directly.

```text
.measure peak i(Dclamp) max
.measure injected i(Dclamp) integral from=1u to=15u
.measure discharge i(Rbleed) at=15u
.measure stored i(Crail) integral from=1u to=15u
```

These [device currents](../tests/current/README.md) use the device law
at each accepted state. They add no circuit unknowns. Transient requests
select the sampled solver, which usually interpolates current and
integrates clipped trapezoids. For an ordinary diode, Mirch interpolates
the terminal **voltage** and applies the Shockley law on each segment,
including for crossings, settling and charge. See the [clamp ramp](../tests/current/README.md#can-a-parallel-load-move-a-diode-trip)
and the capacitor exception below. Check critical peaks on a finer grid.

For a fixed capacitor, `i(Crail)` is zero at DC. Its transient integral
is **C times the change in terminal voltage**. A window edge between
samples uses linear voltage interpolation. For a [voltage-dependent
capacitor](physics-ir.md), the integral is the change in Q(V) across
the window. Both charge measurements need no extra solve.

For instantaneous capacitor current, including `--trace-probe stored`,
Mirch solves KCL for the voltage slopes at each accepted state. This
supports fixed and voltage-dependent capacitors, R, L, K, V, I, G, ordinary diodes
and level-1 MOS without prebias. [Controlled voltage sources](../tests/corner/README.md#buffered-capacitors)
also work when their input slopes are determined by capacitor and
voltage source paths. At a slope change, an exact-time point
keeps the arriving current. A trace can show both limits. See the
[capacitor checks](../tests/current/README.md#capacitor-current-and-charge).

In ordinary `.ac`, probe R, fixed C, voltage-dependent C, G and VSWITCH directly.
For example, `.measure lead i(Crail) phase` gives degrees. With ΔV taken
from the first pin to the second, the signed phasors are ΔV/R for R and
jωCΔV for C. A voltage-dependent capacitor uses dQ/dV at its DC bias.
G uses its gain times the **control** voltage difference. These probes
select the full AC solve and support `real`, `imag`, `mag` and `phase`.
For other device laws, noise, harmonic balance or sensitivity, a series
0 V source may expose the branch current.

In a [synchronized bank](hierarchy.md#one-outlier-in-a-synchronized-bank),
`i(Xbank[3].R1)` measures one copy. The unindexed `i(Xbank.R1)` sums
the copies without indexed edits. The external supply sees every copy.

In `.op`, `.measure load i(Mout)` reads the current entering the MOS
drain as wired on the card. See [the mirror example](bias.md#use-the-drain-current-in-a-sweep)
for the sign convention and compact model checks.

The [Shockley diode](../tests/diode/README.md) uses IS at the reference
temperature TNOM. The full ordinary card defaults to
`.model junction d (is=1e-14 n=1 eg=1.11 xti=3 tnom=27)`. Set the operating
temperature with e.g. `.temp 125`. Both temperatures are in °C. EG is the
activation energy in eV. The default operating temperature is 27 °C.

Add `rth` in K/W to a diode model or resistor instance to enable
self-heating. For a [thermistor](physics-ir.md#self-heating-resistors)
try `Rntc in 0 10k rth=1k cth=1m beta=3950`. A
[shared case](physics-ir.md#shared-thermal-paths) such as
`Ycase Dload Rntc rth=20 cth=1m` lets the components exchange heat.
Measure `v(@Ycase[dt])` for the case rise above ambient in K.

The level 1 channel
uses signed VTO, KP in A/V² and W/L. It supports reversal, channel length
modulation and body bias. Forward body bias continues the square root by
its tangent and clips it at zero. The only gate charges are the declared
linear capacitors. The model excludes junction currents, intrinsic channel
charge and geometry-dependent capacitances. The
[compact build](models.md) adds BSIM4 level 54 and BSIM-CMG level 111.
See [bipolars](../tests/bipolar/README.md), [lossless lines](../tests/line/README.md),
[harmonic balance](../tests/rf/README.md) and [subcircuits](hierarchy.md)
for additional cards and model restrictions.

Use `.nodeset` to guide the DC search in a circuit with multiple operating
points. For example, try the [cross-coupled inverters](../tests/prebias/nodeset.cir).

```text
.nodeset v(q)=.1 v(qb)=.9
.op
.measure bit v(qb,q)
```

The initial nonlinear solve pulls each named node toward its hint through
1 Ω. Mirch removes those pulls before solving and checking the original
equations. If this seed solve stalls, Newton tries the voltage guesses
directly. There is no current ramp or clamp at time zero. A hint can
select a different equilibrium, including an unstable one. Check both
node voltages and try the opposite hints before assuming a stored bit.

Hints apply to DC bias, including `bias`, `.op`, small-signal bias and
`.tran init=op`. List each non-ground node once, on one or more cards.
Use explicit instances and choose one startup procedure. Combining
`.nodeset` with `.parallel`, `init=given` or `.prebias` is an error.
Inspect the requested voltages with `--inspect`, `--record` or
`stats.nodeset`. The solved voltages are available through measurements.

Transient `init=op` starts at the operating point. With `init=given`,
C and L use their stated initial voltage and current, defaulting to zero.
The initial solve imposes these constraints, including consistency around
capacitor loops. Explicit ICs require this mode. Use a DC or prebias
start for models with internal charge.

You can edit the starting voltage or current in a native transient with
`init=given`. Set `Cstore.ic=1.6` for +1.6 V from its first terminal to
its second, or `L1.ic=-3m` for −3 mA in the same reference direction.
The edit can replace an explicit value or the implicit zero. It also
works on a moving capacitor. A frozen stream restores the deck value on
the next row without that edit. Checked `.mi` designs put the initial
state in the [experiment](language.md).

Try a [lossless tank](../tests/cases/lc.cir) starting with 0.5 V and
−2 mA. A quarter cycle later the initial voltage alone sets the current.
Look for 5 mA, equal to 0.5 V times √(C/L).

```sh
out/mirch run tests/cases/lc.cir C1.ic=0.5 L1.ic=-2m
```

For example, prepare a [bipolar latch](../tests/prebias/bipolar.cir)
with the following transient settings.

```text
.tran to=100n init=prebias
.prebias v(q)=1.8 v(qb)=0.1 current_ramp=1n
```

The ordinary DC solve temporarily clamps each named node to its voltage.
The model evaluates its own stored charge at that bias. From time zero,
each clamp supplies its solved **current** ramping linearly to zero at
`current_ramp`. Node voltages are free to move throughout the ramp. The
ramp duration must be positive and shorter than the transient. Every
source, observation and integral uses the original time axis. Inspect
`stats.prebias.clamps[].amps_to_ground` for the signed initial currents.
See [limits and checks](../tests/prebias/README.md).

For [projected charge BDF](../tests/bdf/README.md), add `method=bdf` to
`.tran` or append `tran.method=bdf` when running an existing deck.
`method=auto` is the default. BDF uses the general transient circuit
and rejects incompatible solver options.

For the adaptive solver,
`maxstep` caps the interval in seconds, `maxsteps` caps accepted steps
(default 1,000,000), `rtol` defaults to 1e−5 and `atol` to 1e−8 V.
The branch current allowance in A is 0.001 times the voltage allowance.
These controls guide local error. Check a critical measurement by
refining both step size and tolerance. Analytical paths have no time grid.

## Interpreting a result

For an ordinary AC solve, read `stability.status` separately from
numerical success. A growing mode can hide from every measured gain.
For nonlinear devices the verdict is local to the DC solution used by AC.
See [identical spectra with opposite startup](../bench/noise/stability.md)
for the supported circuits and the meaning of `unknown`.

A measurement name is unique ignoring case. Its spelling in the output
matches the deck. The crossing number counts arrivals of the requested
direction inside the closed window, starting at one. The
[sampled meter](../tests/meter/README.md) linearly interpolates accepted
points and integrates clipped segments. For a sampled minimum or maximum,
JSON `stats.extremum_at` gives the earliest winning time in seconds and
`stats.sampling` gives its interpolation interval. A trace starting exactly at the
level has no incoming edge there. Analytical methods instead locate edges
on continuous solutions. The reported results can consequently differ.

When a voltage crosses a requested level, SDIRK2 can retry the step to
resolve the [local slope](../bench/gradients/README.md#crossing-slopes).
Adding a crossing request can therefore change the accepted grid and
slightly change other measurements. A saved trace keeps its original grid.

| Case status | Meaning |
| --- | --- |
| `ok` | All requested measurements returned finite values. |
| `incomplete` | Solve succeeded. A result has `no_crossing_in_window`, `uncertain_crossing`, `uncertain_extremum`, `unresolved_jump`, `undefined_reference` or `undefined_phase`. |
| `invalid` | Invalid request or deck. Solve was never started. |
| `failed` | The solver or trace writer reported a failure. |

For unloaded level-1 CMOS an internal [off-state stack](../tests/dc/README.md#a-floating-stack-can-still-have-a-determined-output)
can have a range of DC voltages. Measured operating points list these
nodes in `stats.dc_floating`. A voltage depending on one of them has
status `undetermined_dc` and makes the case incomplete. Where Newton
uses temporary shunts, `stats.dc_shunt_attempts` counts positive
conductance stages, including retries. The accepted bias is unshunted.

For a failed DC Newton solve, read `error.dc` for the stage and
[convergence checks](../tests/diagnose/README.md#which-newton-test-failed).
A small current imbalance can coincide with a large voltage correction.

Only `ok` results carry a value. Any unsuccessful case makes the process
exit nonzero, including in a batch. The stats timer covers parsing through
measurement, excluding process launch and JSON emission. Use the
[external benchmark clocks](experiments.md) for timing claims.

A continuous PWL or PULSE drive can cause a [jump](../tests/corner/README.md)
in inductor voltage or source current. On supported topologies SDIRK
computes both limits and keeps the arriving value at the exact corner.
On other topologies a point inside a restart interval with an exempted
algebraic jump can return `unresolved_jump`. An extremum or area can also
return that status if a window boundary still needs interpolation through
the jump. For complete affected intervals, voltage and branch current
integrals use the SDIRK stage weights when available. See
[corner measurements](../tests/corner/README.md#clipped-windows).
An affected threshold time
can return `uncertain_crossing`. The [sampled meter](../tests/meter/README.md)
also withholds small threshold contacts that cannot be distinguished from
numerical overshoot. Other probes retain their own statuses.
