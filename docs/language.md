# A checked circuit language

Use a `.mi` file or pass `--mi` explicitly. This is an experimental reader
for the same simulator as [native decks](native.md). It gives each physical
quantity a unit and each part a name independent of its kind. The grammar
is still open to change.

## Open an unfamiliar design

```sh
out/mirch outline examples/filter.mi
out/mirch inspect examples/filter.mi --experiment charge --experiment-only
```

The first command lists the experiments, observations, parameters and
component signatures in one file. Numbers on the left are line numbers.
It also shows direct imports without opening them, so you can look at a
[project](../examples/python/stages.mi) before installing its process kit.
The second command loads the libraries, checks units and binds one
experiment. Drop `--experiment-only` to see all the devices.

A script can use `outline FILE.mi --json` to find
`experiments[].name` without reading diagnostic text. A top-level analysis
has name `null` and needs no `--experiment`. A component library can list
no experiments at all. Treat this as a view of the declarations. A typo
in a component name or an invalid operating voltage can still pass the
parser. Use `check` on each experiment before trusting the bindings.
If reading or parsing fails, `outline --json` exits nonzero and returns
the requested `path`, `status` set to `"invalid"` and an `error` object
with `code` and `message`.

## Ask a small question

How long does a discharged one-farad capacitor take to reach half a volt?

```sh
out/mirch run --mi - <<'MI'
net src, out
drive = V(src, 0, 1V)
feed = R(src, out, 1kOhm)
store = C(out, 0, 1F)
step = tran(stop=feed.value * store.value, start=discharged)
half = crossings(step.v(out), rising=500mV).first
MI
```

The answer is about 693.147 seconds. Change `1F` to `1nF` for 693.147 ns
or `1fF` for 0.693147 ps. The stop time tracks the edited part because
resistance times capacitance has units of time. Both `1` and `1f` fail
on this capacitor. An unadorned number is dimensionless. A prefix alone
cannot specify a capacitance.

A scratch file needs no title, wrapper or terminator. Newlines separate
statements, except inside parentheses. A semicolon also separates statements.
Comments start with `#` or `//`. Names are case-sensitive and use ASCII
letters, digits and underscores, starting with a letter or underscore.
Use UTF-8 for quoted paths and unit symbols such as `Ω` and `µ`.
Diagnostic columns count bytes starting at one.

## Keep the circuit, change the question

[examples/filter.mi](../examples/filter.mi) wires a component once and
gives it different sources in two named experiments.

```text
component Filter(input, output, ref; r=1kOhm, c=1nF) {
    feed = R(input, output, r)
    store = C(output, ref, c)
}

param rail = 1V
net src, out
dut = Filter(input=src, output=out, ref=0)
```

Run both experiments. Then try tripling the capacitance without touching
the file.

```sh
out/mirch run examples/filter.mi --experiment charge
out/mirch run examples/filter.mi --experiment bandwidth
out/mirch run examples/filter.mi --experiment charge dut.c=3nF
out/mirch run examples/filter.mi --experiment bandwidth dut.c=3nF
```

| Question | 1 nF | 3 nF |
|---|---:|---:|
| Time from 10% to 90% | 2.197 µs | No 90% crossing by 5 µs |
| Output at 5 µs | 993.26 mV | 811.12 mV |
| Energy supplied through 5 µs | 993.26 pJ | 2.4334 nJ |
| Response to 1 V at the original corner | 707.11 mV | 316.23 mV |
| Phase at that frequency | −45° | −71.565° |

The third command exits nonzero. The solve succeeded, but two observations
are incomplete. The missing crossing and the rise time that depends on it
have no numeric value. Other results remain available. Omit `run` for JSON
with a status and unit per result.

Add another observation without editing the experiment. Repeat `--ask` to
ask several questions in one run.

```sh
out/mirch run examples/filter.mi --experiment charge \
  --ask 'half = crossings(step.v(out), rising=rail/2).first' \
  --ask 'drop = at(step.v(src, out), 1us)'
```

An analysis and its observations can sit at top level as in the scratch
file, or inside an `experiment name { ... }` block. Pick a name when there
is more than one. All blocks are parsed. Only the selected experiment and
the components it uses are bound. Check each experiment separately.

## Reading a binding

**Wires.** Declare nets explicitly. A misspelled connection must fail
at the pin instead of creating another node. Ground is the terminal
literal `0`. A zero source is `0V` or `0A`. A port is an electrical
connection with no enforced signal direction. In the filter, `out`,
`dut.output` and `dut.store.p` are three ways to observe the same node.
A probe can look inside an instance without wiring to its internals.
For example, `step.v(bank[1].sample)` can observe a private net. To attach
a load, expose a port and wire it in the caller. A spelling error reports
nearby names in the same scope. Mirch never guesses a different lane number
or array index.

**Components.** The signature lists ports before the semicolon and
parameters with defaults after it. The default fixes the dimension.
All arguments to a user component are named. Two-terminal primitives
allow the familiar positive pin, negative pin, value order. Named
arguments follow any positional ones. Each argument binds once.
Unknown or repeated fields are errors.

**Names.** Use `param` for a quantity such as `param bias = rail/2`.
Forward references between parameters are allowed. A reference cycle
is an error. Reusable components see their own declarations and shared
parameters and model cards. Caller-local quantities have to cross the
boundary explicitly as arguments. In particular, adding a parameter to
an experiment cannot silently change a shared cell definition.

**Edits.** `dut.c=3nF` edits the public interface. Every use of `c` in that
instance follows the edit. `dut.store.value=3nF` changes just one part.
Edits take quantity literals, checked against the existing dimension.
A trajectory can use bound paths such as `dut.store.value` in its time or
threshold expressions. To override solver controls, use e.g.
`step.rtol=1e-5 step.atol=1uV step.maxstep=10ns step.maxsteps=50000`. Scripts may address
those same fields through `tran` if unambiguous.
For `tone = ac(freq=1MHz)`, use `tone.freq=100kHz` or the unambiguous
alias `ac.freq=100kHz`. Both require a positive frequency with units.
For a whole [frequency grid](stream.md#sweep-a-frequency), write
`tone = ac(band=dec(20, 1kHz, 1MHz))`. Then `gain = mag(tone.v(out))`
returns a voltage at each of the 61 points. Use `oct` for octaves or
`lin` for a total point count. The three arguments can use checked
expressions. Choose either `freq` or `band` per trajectory.

**Temperature.** Set the operating temperature on `op`, `ac`, `hb` or `tran` in
kelvin. For example, `param ambient = 298.15K` and
`tone = ac(freq=1GHz, temperature=ambient + 10K)` run at 35 °C.
Use `tone.temperature=233.15K` or `ac.temperature=233.15K` to run at
−40 °C. The default is 300.15 K (27 °C). `C` means coulombs. Native
`.temp` and the JSON inspection field `temp` use degrees Celsius.

The operating temperature must exceed absolute zero. Changing it requires a
temperature-dependent device. An ordinary resistor qualifies in every
analysis because its Johnson noise depends on temperature. Its resistance
stays fixed unless you supply a temperature law. A [Shockley diode](../tests/diode/README.md)
uses both temperature-adjusted saturation current and thermal voltage.
For charge, resistance or breakdown, use e.g.
`clamp = D(pad, 0, cjo=5pF, vj=0.7V, m=0.33, fc=0.5, tt=3ns, rs=2Ohm, bv=5.1V, ibv=1mA)`.
Here `point.i(clamp)` measures total current. See the
[junction law](../tests/diode/README.md#stored-charge-and-breakdown)
for the fields, their temperature dependence and limits.
A Level 1 MOS in the same circuit still requires 27 °C. Compare both
small-signal gain and switching delay at a new temperature. Convergence
at one bias point gives no guarantee that a second bias will settle.

**Copies.** `bank[3] = Cell(rail=bus, ref=0)` declares three distinct
instances with the same port arguments. The first is `bank[0]`.
`bank[1].store.value=3nF` edits one capacitor. Quote indexed paths in
shells that expand brackets. Copies have independent state and are
expanded individually, up to one million occurrences including children.
See [three charge histories](../tests/mi_device/states.mi) and the
[occurrence and parameter guide](../tests/mi_device/README.md).

## Share components between designs

Component names have a specific reserved set in the [reader](../src/mi_reader.cpp).
For example, `at` and `settled` are reserved for experiments. The reduction
names `avg`, `rms`, `pp` and `deriv` do not have that restriction.

Could the scope probe itself cause a late reading? Define the sensor and
probe once in [parts.mi](../examples/mi/probe/parts.mi). Import them by
name in [readout.mi](../examples/mi/probe/readout.mi).

```text
components parts from "parts.mi"

net src, sense
drive = V(src, 0, 1V)
dut = parts.Sensor(input=src, output=sense, ref=0)
```

The bench experiment adds `scope = parts.Probe(tip=sense, ref=0)`.
The detector samples at 1 µs and needs 500 mV.

```sh
file=examples/mi/probe/readout.mi
out/mirch run "$file" --experiment bare
out/mirch run "$file" --experiment bench
out/mirch run "$file" --experiment bench scope.c=1pF
```

| Load | Sample | First 500 mV crossing |
|---|---:|---:|
| Bare sensor | 864.66 mV | 346.57 ns |
| 10 MΩ, 10 pF probe | 485.14 mV | 1,044.35 ns |
| 10 MΩ, 1 pF probe | 806.18 mV | 417.74 ns |

Both probes reduce the final voltage by less than 1%. The first triples
the sensor's 5 pF capacitance. To check the transient, put the probe
resistance in parallel with 100 kΩ to get R. The time constant is R
times the combined capacitance and the final voltage is R times 10 µA.

**What crosses a file boundary?** A component library can contain
`component` definitions, `param` declarations, inline model cards and
its own `models` and `components` imports. Keep circuit instances, top-level
nets and experiments in the caller. Relative paths start at the declaring
file. Use an absolute path on stdin. Component imports allow 32 levels
and 1,024 declarations across the design. Cycles fail.

Call a component through a direct import. A definition sees its own
file's parameters, helpers and cards. Pass caller values through named
arguments. Importing two libraries that both define `Sensor` is fine.
Even two aliases for one file have independent edits. An edit to
`dut.c` affects that occurrence. If `parts.mi` declares a shared
`param nominal`, `parts.nominal` edits it across that alias. A nested
`models process from "process.lib" section tt` allows
`parts.process.section=ss` in a request. If two aliases should share
a corner, set **both** selectors. Editing one leaves the other at its
declared section, even when both read the same model file.

Inspect the device by its physical path, such as `dut.feed`. Under
`--record`, `record.experiment.component_imports` gives the file behind
each alias and `record.experiment.model_imports` lists the selected
sections. [Stream replay](stream.md) freezes the full import tree.
See [isolation and replay checks](../tests/mi_components/check.py) and
[how large libraries affect edit time](../bench/session/components.md).

## Call a SPICE subcircuit

The [switch example](../examples/mi/wrappers/bias.mi) puts two independently
sized switches on the same gate drive. Its [SPICE definition](../examples/mi/wrappers/switch.inc)
divides the drawn width between identical fingers before selecting the
BSIM4 card. One MOS with multiplier `m=fingers` represents the parallel copies.
BSIM4's own [`nf` parameter](../models/bsim4/README.md#fingers-and-parallel-copies)
uses the total device width and can model shared diffusions.

```text
components fab from "devices.lib" section typical units(total=1m, fingers=1)
dut = fab.switch_dut(d=out, g=gate, s=0, b=0, total=1.6um, fingers=2)
```

```sh
file=examples/mi/wrappers/bias.mi
out/mirch run "$file"
out/mirch inspect "$file" dut.M1 dut.total=2.4um
out/mirch run "$file" dut.total=2.4um dut.fingers=3 fab.section=slow
python3 tests/mi_wrappers/check.py out/mirch
```

With [BSIM4 enabled](models.md), resizing one switch from 1.6 to 2.4 µm
**reduces** the supply current magnitude from 395.62 to 170.09 µA.
Width per finger rises from 0.8 to 1.2 µm and the synthetic second card
has a higher threshold. At exactly 1 µm the upper bin wins. Three fingers
at 2.4 µm put the device back on the first card at 593.43 µA. The sibling
stays at 395.62 µA throughout the typical corner. The supply signs are
negative. See the [public SKY130 replay](../tests/mi_wrappers/README.md)
for a physical library with local cards and nested calls.

Use `section NAME`, `units(...)` or `scale LENGTH` to request the SPICE
reader. For a file needing none of those, write `components fab from
"cells.spice" spice`. A plain `components parts from "parts.mi"` keeps
the checked reader. A SPICE import follows selected includes, records
both the component path and model section, and reuses the same
`fab.section=...` selector and frozen source rules as a model import.

- Match the declared subcircuit and pin spelling. Parameters are lowercase.
  Header defaults are public. A body `.param` can be supplied as a named
  argument when explicitly listed in `units`. An edit such as `dut.total`
  recomputes dependent values. An edit to `dut.M1.w` replaces just the
  width, leaving the diffusion equations connected to their original inputs.
- Each unit names the physical quantity corresponding to **one** in SPICE.
  The geometry scale defaults to `1m`. It sets both the MOS device units
  and the default units of wrapper parameters `w l width length total pd
  ps sa sb sd sc`. Areas `ad as` use its square. Parameters `delvto delvt0`
  default to volts and other parameters to dimensionless. Give custom
  parameters their intended units. `nf` and `fingers` require positive
  integer counts.
- If the source relies on SPICE `.option scale=1u`, append `scale 1um`.
  A checked width `w=650nm` then enters SPICE as 0.65 and a MOS device
  with `w={w}` receives 650 nm. Arithmetic inside SPICE remains untyped.
  Explicit `units(...)` overrides parameter units only. Use
  `units(w=1m,l=1m) scale 1um` for a wrapper that accepts metres and
  converts them to micrometres internally. Conversely, if the wrapper
  multiplies micrometres by `1u` itself, use `units(w=1um,l=1um)` with
  the default device scale.
- Supported bodies use checked identifiers, local parameters and model
  cards, MOS, D, three- or four-terminal Q, R/C/L, DC V/I, linear E/G,
  [generic OSDI N devices](models.md) and X calls to other top-level
  definitions in the same library. Internal numeric nodes keep their
  spelling. `1` and `01` are distinct, and `0` is ground. Give the
  public terminals names. N devices follow descriptor terminal order,
  including thermal pins. Instance fields use native scalar values after
  the wrapper's unit conversions. Supply the trusted module explicitly
  with `--osdi`. A subcircuit declared inside another subcircuit cannot be called here.
  File-scope `.func` bodies see their library’s parameters, even when
  a wrapper parameter shadows one of them. Function arguments use the
  caller’s scope. Use native SPICE for local functions and per-instance
  `.if` blocks.
  Imported local cards are rebound per occurrence.
- Checked sensitivities follow wrapper sums, differences, products,
  quotients and powers. Both `^` and `**` follow [SPICE arithmetic](native.md#scalar-expressions-and-functions)
  inside the wrapper. Powers use the absolute value of the base and group
  left to right. A zero base requires an exponent above one for a supported
  slope. Mirch rejects derivatives through an underflowing power.
  The built-ins `min`, `max`, `log` and `ln` also propagate slopes.
  Tied extrema require equal slopes at the winning arguments.
  Edits through local cards, discrete finger counts, other functions,
  conditionals, comparisons, logical operators or remainders return
  `E_SENSITIVITY` when their derivative is needed.

## Quantities

Write the unit adjacent to the number, including for zero. Prefixes are
case-sensitive. `1MOhm` is a megohm and `1mOhm` a milliohm. `1m` is one
metre. The same literal keeps its meaning in every field.

| Category | Spellings |
|---|---|
| Base and derived symbols | `V A s m K Hz Ohm Ω S F H W J C` |
| Prefixes | `a f p n u µ μ m k M G T` |
| Compound units | `200[uA/V^2]`, `0.04[1/V]`, `1[um^2]`, `1[V*s]` |
| Expressions | `1V/1mA`, `r*c`, `(2*width)^2`, `1MHz^-1` |

Use `+` and `-` on like dimensions. Multiplication and division combine
dimensions. Exponentiation binds more tightly than unary minus and
associates to the right. Exponents are dimensionless integers from −16
through 16. Bracketed unit products and quotients run left to right
and have no spaces.

When moving expressions between languages, group powers explicitly.
Here `2^3^2` gives 512. The [native SPICE reader](native.md) groups
powers to the left and gives 64. Both readers accept `(2^3)^2` for 64
and `2^(3^2)` for 512.

The reader combines decimal prefixes with scientific exponents before
rounding literals. `1000ns` and `1us` therefore share a binary64 endpoint.
Expressions retain guard digits on platforms with extended precision.
This remains finite-precision arithmetic. Cancellation can lose information,
and a sample strictly beyond the rounded stop time is rejected.

## Parts and experiments

| Part | Arguments |
|---|---|
| `R`, `C`, `L` | `p, n, value` in Ohm, F or H respectively |
| `K` | `l1, l2, k` for two local inductor names and a signed [coupling coefficient](devices.md#linear-transformers) |
| `T` | `p1, n1, p2, n2` and required `z0=` in Ohm and `td=` in s for a [lossless line](../tests/line/README.md) |
| `V`, `I` | `p, n, value` and optional `ac=`, in V or A |
| `D` | `p, n` and optional `is=` in A, `ideality=`, `eg=` in V, `xti=` and `tnom=` in K, or an imported `model=` |
| `E`, `G` | Named `p, n, cp, cn, value` for voltage gain or transconductance in S |
| `NPN`, `PNP` | [Level 1 bipolar](../tests/bipolar/README.md#what-the-device-supports) model cards, or an individual device with named `c, b, e` pins |
| `BJT` | Named `c, b, e, model`. Optional substrate `s` defaults to ground and dimensionless `area` defaults to 1 |
| `NMOS`, `PMOS` | Model cards with named `vto` in V, `kp` in A/V², optional `lambda` in 1/V, `cgs` and `cgd` in F |
| `MOS` | Named `d, g, s, b, model, w, l` with both lengths in metres, or `nfin` in place of `w` for CMG. Optional [`delvto`](models.md#shift-one-transistors-threshold) in V |

For `R` and `C` use `tc1` in `[1/K]`, `tc2` in `[1/K^2]` and `tnom` in K.
For example `R(in, out, 1kOhm, tc1=.002[1/K], tnom=300.15K)` gives
1.1 kΩ at 350.15 K. The alternative `tce` in `[1/K]` uses
`1.01^(tce * ΔT)`. A coefficient on an instance overrides only that
coefficient on its model. Mixing polynomial and exponential laws is an
error. Imported SPICE cards and instances keep their Celsius TNOM.

For a level 54 `MOS`, `w` covers all `nf` fingers. Use `m` for parallel
copies. `ad` and `as` are areas, `pd`, `ps`, `sa`, `sb`, `sd` and `sc`
are lengths, and `nrd` and `nrs` are dimensionless. Omitted geometry
uses the model defaults. See [finger geometry](../models/bsim4/README.md#fingers-and-parallel-copies).

For a junction `D` without a model import, use `cjo` (F), `vj` (V),
`m` and `fc` (dimensionless), `tt` (s), `rs` (Ω), `bv` (V), `ibv` (A)
and `nbv` (dimensionless). Temperature coefficients are `tcv` (V/K),
`trs` and `ttt1` (1/K), `trs2` and `ttt2` (1/K²).

A source value can be a constant, a sinusoid, a pulse or piecewise linear points.
For example, `V(src, 0, sin(0V, 40mV, 2.4GHz))` uses offset, peak
amplitude and frequency. Optional arguments `delay`, `damping` and `phase`
default to zero. Use seconds, reciprocal seconds and degrees respectively.
For example, `sin(0V, 1V, 1GHz, 125ps, 1[1/ns], -90)` holds −1 V
until 125 ps. See the [source equation](native.md#independent-sources) for the envelope and
initial phase. AC excitation uses the separate `ac=` field.
For example, `V(src, 0, pulse(0V, 1V, 1ns, 10ps, 10ps, 2ns, 5ns))`
gives low, high, delay, rise, fall, width and period in that order.
`pwl(0s, 0V, 1ns, 1V)` uses increasing time/value pairs starting at zero.

`core = K(primary, secondary, 0.9)` couples two `L` instances in this
scope. The first terminal of each winding is dotted. Reverse one winding
or edit `core.k=-0.9` to invert the polarity. For a transmission line,
`link = T(src, 0, dst, 0, z0=50Ohm, td=1ns)` sets the one-way flight
time. Line transients require `start=dc`.

Each experiment has one named trajectory. The name identifies which
voltage or current an observation refers to.

| Trajectory | Observation |
|---|---|
| `bias = op()` | `output = bias.v(out)` |
| `tone = ac(freq=1MHz)` | `lag = phase(tone.v(out))` in degrees, or `mag`, `real`, `imag` |
| `steady = hb(freq=2.4GHz, harmonics=5)` | `second = mag(steady.v(out), k=2)` in peak volts |
| `step = tran(stop=5us, start=dc)` | `peak = max(step.v(out), from=1us, to=4us)` |

AC also accepts `db(tone.v(out))` for magnitude in dB relative to 1 V
and `unwrapped(tone.v(out))` for continuous phase in degrees.
On a [frequency grid](measure.md#measure-a-frequency-response), sample densely enough
for less than 180° of phase change per interval.

For [harmonic balance](../tests/rf/README.md) use constants and
`tone(0V, 40mV, 2.4GHz, 30)` for a cosine with 40 mV peak amplitude and
30° phase. Use separate sources for two independent tones.
`mix(2V, 101MHz, 30, 100MHz, -60, 0)` instead drives their **product**.
The last argument sets the LO clipping gain, with zero for no clipping.
Use `freq2=` together with `harmonics2=` for a second Fourier axis.
HB accepts `mag`, `real`, `imag` and `phase`. Only AC accepts `db`
and `unwrapped`. Use signed indices `k=` and `l=` for
`k * freq + l * freq2`. Both default to zero, which measures DC.
Edit `steady.harmonics`, `steady.samples` and `steady.rtol` independently
to test truncation, quadrature and solve error. Use a shared frequency
parameter to retune a drive and the corresponding axis together.

For a circuit with several DC equilibria, guide the search with
`bias = op(start=nodeset(q=100mV, qb=rail-100mV))`. The same `start=`
works for `ac` and `tran`. Use net names or terminal paths, once per
node. Mirch removes the [temporary bias](transient.md#dc-hints) before checking
the DC equations. Verify which state actually settled at time zero.

To select [projected charge BDF](../tests/bdf/README.md), write
`step = tran(stop=5us, start=dc, method=bdf)` or pass `step.method=bdf`.
After structural shortcuts, `method=auto` considers BDF on eligible
driven CMOS, power and analog networks with capacitive storage. Use `method=trap` for trapezoidal integration.
Pin `method=sdirk2` to use the same
integrator as ordinary transient sensitivity. See [selection](transient.md#transient-steps-and-initial-state).

For transients choose DC equilibrium, prebias, discharged capacitors and
inductors, or explicit state. For example, `start=state(dut.store.v=100mV)` requires
every explicit capacitor voltage and inductor current. Use
`start=state(rest=discharged, dut.store.v=100mV)` to zero unspecified
storage deliberately. Preparing a trajectory leaves component definitions
unchanged. See [one filter, five questions](../tests/mi_experiment/README.md).

To prepare a latch or start an oscillator with internal device charge,
specify one or more node voltages in a temporary DC bias solve.

```text
step = tran(stop=2ns, start=prebias(clamp(dut.q, 800mV), current_ramp=5ps))
```

Use net names or terminal paths. At time zero the voltages are released.
Put all positional `clamp(...)` arguments before `current_ramp=`.
Each clamp's solved **current** ramps linearly to zero over the stated
duration, which must end before `stop`. Measurements include this interval.
See [startup examples and limits](../tests/prebias/README.md).

Use `at` for samples, `deriv` for local slopes, and `min`, `max`, `integral`,
`avg`, `rms` or `pp` for reductions. Select events with
`crossings(...).first` or `nth(crossings(...), 2)`. Windows
are closed, ordinals start at one, and a threshold has the signal's unit.
A crossing establishes an observed transition. It cannot establish that
the signal stayed in a valid interval afterwards.

Use `rising=`, `falling=` or `either=` to choose the crossing direction.
Both `at` and `deriv` accept a time or `when=` followed by a previously
named crossing. The trigger and its dependent probes share the same
bracket and confirmation requirements.

```text
half = crossings(step.v(out), either=500mV).first
supply = at(step.i(feed), when=half)
slew = deriv(step.v(out), when=half)
early = deriv(step.i(feed), 500ns)
heat = rms(step.i(feed), to=1us)
ripple = pp(step.v(out), to=1us)
```

`avg` and `rms` are time-weighted and require a positive duration.
`pp` gives peak-to-peak swing. See [interpolation and jump handling](measure.md#measuring-ripple-heating-and-slew).

For a finite capture window, ask when the signal entered its valid range
and stayed there through the end of the window.

```text
ready = settled(run.v(out), lower=500mV, upper=1.1V, from=5.1ns, to=7ns)
```

Supply one or both bounds in the signal's units. Require `lower < upper`
when both are present, and `from < to`. The window starts at
zero and ends at the transient stop unless specified. If the signal was
valid throughout, the answer is the window start. A last excursion or
an unresolved contact can change the answer by the full window length.
See [what counts as settled](../tests/settled/README.md).

Use `step.p(load)` for absorbed electrical power in W. For example,
`work = integral(step.p(drive))` returns signed energy in J and
`heating = avg(step.p(load))` returns W. Use
`crossings(step.p(load), rising=250uW).first` for a threshold arrival
or `settled(step.p(load), upper=250uW)` for a final in-band interval.
See the [terminal convention and supported devices](measure.md#electrical-terminal-power).

Current enters the positive terminal. `step.i(drive.p)` and
`step.i(drive)` refer to the same branch current. A supply delivering
power usually measures negative. Probe any solved branch such as a voltage
source or inductor. In `op` and `tran`, R, fixed C, I, G and ordinary diodes also
support [direct measurements](../tests/current/README.md) such as
`peak = max(step.i(clamp.p))` and `injected = integral(step.i(clamp))`.
For a fixed capacitor, `integral(step.i(store))` measures the change in
stored charge. Instantaneous capacitor current requires a
[supported derivative network](measure.md#physical-conventions).
In ordinary `ac`, probe R, fixed C and G directly. For example,
`lead = phase(tone.i(dut.store.p))` in the
[filter](../examples/filter.mi) gives +45° at the corner frequency.
`elapsed(low, high)`
subtracts two crossing or settling times. `delivered(drive, charge_in)` computes
−VQ only for the integral of current into that same constant voltage
source. See [timing and energy](../tests/mi_derived/README.md).

For a MOS [operating point](bias.md#use-the-drain-current-in-a-sweep),
`dc.i(dut.copy.d)` and `dc.i(dut.copy)` both read the signed current
entering the external drain. Try the [mirror](../tests/mi_device/mirror.mi)
with `--experiment match --ask 'copied = dc.i(dut.copy.d)'`.
The same drain syntax in `ac` and [supported transients](bias.md#measure-displacement-current)
includes displacement current.

## Check an RF amplifier

The [2.4 GHz amplifier](../examples/mi/lna.mi) shares a biased transistor
and a tuned collector load across five experiments. Does 40 mV peak drive
still fit a 500 µA collector supply budget?

```sh
file=examples/mi/lna.mi
out/mirch run "$file" --experiment idle
out/mirch run "$file" --experiment linear
out/mirch run "$file" --experiment driven
out/mirch run "$file" --experiment intermod steady.harmonics=5 steady.harmonics2=5
out/mirch ports "$file" --experiment waves --port rf_in,0,50Ohm --port out,0,500Ohm
```

Idle draw from `Vcc` is 466 µA. AC predicts a peak output of
6.666 V/V × 40 mV = 266.6 mV. The driven fundamental is close at
267.4 mV, but the mean draw from `Vcc` is **639 µA**. The separate bias
source supplies another 6.28 µA. These are predictions of the synthetic
model in periodic equilibrium. Starting up or staying stable requires
separate checks.

The two-tone experiment drives 40 mV **per tone**. The lower product at
2 × 2.400 − 2.401 = 2.399 GHz changes from 1.188 mV at orders (3,3)
to 1.169 mV at (5,5). The input port is after the 8 pF block and the
500 Ω output port replaces the receiver. The [RF checks](../tests/mi_rf/check.py)
convert the power waves back to voltage, restore the block's reactance
and compare with ordinary AC at two bias and frequency settings.
Try `out/mirch sensitivity "$file" --experiment linear --wrt bias`.
The AC output magnitude changes locally by about 39.31 mV per mV of
base supply adjustment. The checks compare this derivative with two
fresh solves at ±1 µV and exercise a failed HB edit in a frozen session.

| Question | Checked `.mi` | Native `.cir` |
|---|---|---|
| Bipolar stage | `BJT(c=out, b=base, e=0, model=rf)` | `Q1 out base 0 rf` |
| Transformer | `K(lp, ls, 0.9)` | `K1 lp ls 0.9` |
| Transmission line | `T(a, 0, b, 0, z0=50Ohm, td=1ns)` | `T1 a 0 b 0 z0=50 td=1n` |
| Transient drive | `sin(0V, 40mV, 2.4GHz)` | `sin(0 40m 2.4G)` |
| Periodic drive | `tone(0V, 40mV, 2.4GHz, 0)` | `tone(0 40m 2.4G 0)` |
| Harmonic balance | `steady = hb(freq=2.4GHz, harmonics=5)` | `.hb freq=2.4G harmonics=5` |
| [Scattering](ports.md) | `mirch ports` on an undriven `ac()` | Same command on an undriven `.ac` |
| [Noise](../bench/noise/README.md) | `mirch noise` on `ac()` with a `mag` observation | Same command on `.ac` with a `mag` measurement |

For example, `out/mirch noise examples/filter.mi --experiment bandwidth --input drive --observe amplitude`
gives 8.288 × 10⁻¹⁸ V²/Hz at the filter output. Both readers use the
same device noise laws and report an error for an unsupported source.

## Reuse model cards

For one bipolar transistor, write `q = NPN(c=out, b=base, e=0, is=1fA, bf=150)`.
To use the same model at several locations, separate the card and pins.

```text
gain = NPN(is=1fA, bf=150, rb=25Ohm, cje=8pF, tf=350ps, tnom=300.15K)
q = BJT(c=out, b=base, e=0, s=0, model=gain, area=2)
```

Use lowercase [native field names](../tests/bipolar/README.md#what-the-device-supports)
on checked cards. Leakage and knee currents take A, junction and Early
voltages take V, series resistances take Ohm, capacitances take F, and
transit times take s. Use V for `eg` as for a diode, and K for `tnom`.
Use A for `irb` and Ohm for `rbm`. The linear junction terms `cte`,
`ctc` and `cts` take `[1/K]` and `tvje`, `tvjc` and `tvjs` take `[V/K]`.
First and second order temperature coefficients such as `tbf1` and
`tbf2` take `[1/K]` and `[1/K^2]` respectively.
Remaining fields are dimensionless. `gain.rb=40Ohm` edits the shared
card. `q.area=1` edits just one device. Probe external terminals with
`dc.v(q.b, q.e)`. Sense collector current with a series 0 V source.

Keep the manufacturer's card spelling in a separate native file. Only the
card data crosses the boundary. A native model import cannot add a device,
set a temperature or run an analysis.

For a small example, save the following as `process.cir`.

```text
.param threshold=0.5
.model nmod nmos (level=1 vto={threshold} kp=200u)
```

Save this circuit as `probe.mi` alongside it.

```text
models process from "process.cir"

net rail
drive = V(rail, 0, 1V)
dut = MOS(d=rail, g=rail, s=0, b=0, model=process.nmod, w=2um, l=1um)

bias = op()
current = bias.i(drive.p)
```

Run `out/mirch run probe.mi` for −50 µA into the supply. Try
`out/mirch inspect probe.mi dut dut.w=3um` to see the selected card's
definition and the edited geometry. `process` is a name you choose.
Any shared cell can refer to it. Parameters inside the library are
private, so a caller's `param threshold` cannot change the card.

The import lives at file scope. A relative path starts in the directory
of the declaring `.mi` file. Use an absolute path for stdin. The quotes
delimit a literal path, including spaces or `#`. There is no interpolation,
search path or backslash escaping. Use
`models process from "views.lib" section typical` to select a
[named process section](pdk.md#bring-your-own-electrical-library).
A section name can also be quoted. Each namespace must be unique.
The same path can supply distinct sections in separate namespaces.
A `models` import and a SPICE `components` import can also use the same
section, so a transistor corner and a load corner can vary independently
and coincide at nominal. Repeating a path and section in the same mode
remains an error.
With an explicit section, `process.section=slow` selects a different
section on a request. The namespace is case-sensitive. Section labels
ignore ASCII case. This edit cannot supply a file path. A missing edit
restores the declaration. See the [corner sweep](pdk.md#run-one-design-at-several-corners).

Inside that file the [native number conventions](native.md) apply.
For example, the card reads `kp=200u`. Its checked inline equivalent
uses `kp=200[uA/V^2]`. The library accepts native `.model`, `.param`,
[`.func`](native.md#scalar-expressions-and-functions), `.include`, `.lib`, per-family [`.bins` rules](../tests/parser/README.md#follow-ngspice-47-boundaries-for-one-family),
comments and an optional `.end`. Nested includes use the
directory of their own file.

A selected section may also contain `.subckt` definitions. The checked
`models` view exposes only file-scope cards, including numbered families.
A local card with the same name cannot change that choice. A local
parameter or an include inside a subcircuit stays private to that scope.
Top-level `.if` branches select declarations in source order, including
across includes. A skipped branch still needs valid syntax and matching
`.ends`. An unselected `.lib` section is separate and its includes stay closed.
The reader checks declaration boundaries, duplicate names, model and
parameter assignment syntax, and the structure of device lines. It
never expands unused calls or evaluates their model physics, parameter
domains or external references. Top-level instances, analyses and control
scripts remain errors. Use `models process from "views.lib" section typical
strict` to reject every subcircuit, even in an included file. The
`strict` suffix also works without a section. To wire a wrapper, explicitly
[import its components](#call-a-spice-subcircuit). See the
[mixed-library checks](../bench/verify/README.md#model-scope-in-a-mixed-library)
for independent corner swaps, bin edges and electrical controls.

The namespace is case-sensitive. Card lookup follows native spelling
rules, including case-insensitive names. Use `process["n-oxide.7"]` for a
literal key with punctuation. Dots and brackets inside quotes belong
to the foreign name. A diode can use `D(a, 0, model=process.clamp)`.
For a [level 3 junction](../tests/diode/README.md#process-junctions) use
`D(a, 0, model=process.pad, area=6[um^2], pj=10um, m=2)` or supply
`w=2um, l=3um`. Use dimensionless area and edge factors with level 1.
Checked TEMP is absolute in K and DTEMP is a temperature difference in K.

For [passive process models](devices.md#sheet-resistors-and-area-capacitors)
use the same library reference on R or C.

```text
models fab from "process.lib"
net pad
film = R(pad, 0, model=fab.poly, w=4um, l=10um)
plate = C(pad, 0, model=fab.oxide, w=4um, l=10um, m=2)
drive = I(0, pad, 10uA)
point = op(temperature=398.15K)
drop = point.v(pad)
```

The model can supply dimension defaults. A fixed nominal value such as
`R(pad, 0, 500Ohm, model=fab.film)` inherits temperature coefficients.
Use `m` for parallel copies and `scale` for a value multiplier. A checked
edit follows every use of a shared dimension, including wrappers that
derive more than one passive value from it.
For native `.model gain npn (...)` use `BJT(c=out, b=base, e=0, model=process.gain)`.
The native card retains its own numeric conventions, including °C for TNOM.
The optional [compact-model build](models.md) supports BSIM4 with
`w` and `l` lengths and BSIM-CMG with a length `l` and a dimensionless
`nfin`. For a binned family, naming the family lets an edited width
or length select another valid card. Naming a numbered card directly
selects that card. See the [mixed example](../tests/mi_device/buffer.mi)
and [how to run it](models.md#edit-a-checked-device).
A model file supplies parameters. Choosing a trusted native device
module remains a separate build or command-line decision.

With `--stream --reuse`, a named run reads the source and checks the
contents of every imported file, including nested includes. The frozen
`-` form uses the entire captured set even if an include changes on
disk. An unreadable named replacement clears the snapshot. The
[session checks](../tests/mi_library/check.cpp) exercise both paths.

### Set bin rules without editing a library

Suppose `cards.lib` provides numbered BSIM4 families `fn` and `fp` in
sections `tt` and `ss`. To keep one corner fixed, put these three lines
in a separate file named `policy.lib` next to it.

```spice
.lib "cards.lib" tt
.bins fn ngspice47
.bins fp ngspice47
```

Use `models process from "policy.lib"` in the checked design. The inner
`.lib` line already selects `tt`. Adding `section tt` to this import
would ask Mirch to find a section defined in `policy.lib` itself.

To switch corners, give `policy.lib` its own named sections instead.

```spice
.lib typical
.lib "cards.lib" tt
.bins fn ngspice47
.bins fp ngspice47
.endl typical

.lib slow
.lib "cards.lib" ss
.bins fn ngspice47
.bins fp ngspice47
.endl slow
```

Use `models process from "policy.lib" section typical` and pass
`process.section=slow` to switch. Put each rule **inside** every section
that needs it. A stray `.bins` after `.endl` raises `E_LIBRARY`.
Check the selected card and rule for each device in `record.model_bindings`
with `--record`. A [local process profile](pdk.md#bring-your-own-electrical-library)
can generate this file from the `bin_rule` settings.

## Moving a deck

Choose the reader explicitly. Reusing a suffix by habit can change the
physical experiment. The following values occupy a **capacitor** field.

| Input | Checked `.mi` | Native `.cir` | Native with `--legacy` |
|---|---|---|---|
| `1` | Dimension error | 1 F | 1 F |
| `1F` | 1 F | Ambiguity error | 1 fF |
| `1f` | Incomplete unit | 1 fF | 1 fF |
| `1fF` | 1 fF | Error | Error |
| `1nF` | 1 nF | Error | Error |

The legacy reader also consumes a title line. The checked reader has
a smaller device and analysis vocabulary. Use [native input](native.md)
for general circuit includes and compact replica
declarations. There is no automatic dialect fallback.

For a transistor example, try the [NAND read](../examples/mi/charge_sharing.mi).
The [acceptance checks](../tests/mi/check.py) run the examples against
analytic RC results and exercise invalid edits. See the
[experiment design discussion](research/experiment-language.md) for
alternatives and open questions.
