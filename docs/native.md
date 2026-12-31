# SPICE-style input

Use positional cards for existing generators, conventional terminal
order and compact model files. For unit-checked expressions such as
`1nF` and named experiments, see the [checked language](language.md).
Both feed the [same circuit and solver](core.md).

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
For a [Bode measurement](../tests/ac_band/README.md), try
`.meas ac peak max vdb(out)` or `.meas ac lag find vp(out) when vdb(out)=0`.
Mirch reports phase in degrees.

In [linear RLC networks](../tests/ac/README.md#when-dc-has-many-solutions)
a floating capacitor voltage or a free DC winding current can coexist with
a unique AC response. Mirch checks that the DC source constraints agree.
Use `.op` to check whether the DC values themselves are determined.

Voltage differences use `v(a,b)`. Windowed transient operations default
to [TSTART, stop], with [TSTART](#transient-steps-and-initial-state)
normally zero. Use fall=1 for the first falling edge.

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

## Nonlinear charge and flux

Use a stored quantity when a datasheet gives differential capacitance
or inductance as a function of bias. For example, integrating
`C(v) = 1 nF × (1 + 3v²)` in SI units gives the first law below.

```spice
Cstore p n Q={1n*(x + x^3)}
Lstore a b Flux={2u*(x + 100*x^3)}
```

For Q in coulombs, `x` is V(p,n) and positive current from p to n is
dQ/dt. For flux linkage in weber-turns, `x` is I(Lstore) from a to b
and V(a,b) is dΦ/dt. In DC the capacitor is open and the winding is a
short. AC uses dQ/dV and dΦ/dI at bias. In `.tran init=given`, append
`ic=` for initial volts or amperes, respectively. The default is zero.

[Bias readout](bias.md) includes the signed terminal charges and
differential capacitance `c`, or the flux linkage `flux` and differential
inductance `l`. A constant added to Q or Φ changes the reported value
but leaves the dynamics and integrated terminal work unchanged. Mirch
removes explicit additive offsets from the equations before differencing.

Write a smooth function of `x`, parameters and fixed temperature. The
solver checks finite storage and positive differential slope at sampled
biases. This cannot prove monotonicity between samples. Keep the law
defined over the Newton search range. Direct time and circuit controls,
switching predicates, coupled K windings and hysteresis are unsupported.
Use an explicit series resistor for winding loss.

Run [the ramp and reversal](../examples/physics/storage.cir). At 0.5 µs
the derivatives give 1.75 mA and 350 mV. Through 1 µs the charge reaches
2 nC. Work is ∫V dQ or ∫I dΦ. The meter integrates those functions of
state over the window endpoints, giving 1.25 nJ and 25 nJ respectively.
Between 1 and 2 µs the winding reverses polarity, with zero net work.

The [isolated LC tank](../examples/physics/resonator.cir) starts with
1 V across the capacitor and no winding current. The two nonlinear laws
set the oscillation period. At the first zero crossing, 89.020 ns after
release, the winding holds all 1.25 nJ and carries 31.623 mA. The
[phase check](../tests/compiler/check.py) predicts that time by integrating
along the constant-energy orbit independently of the transient solver.

## Passive temperature coefficients

```text
.temp 125
.model poly R (tnom=25 tc1=1m tc2=1u)
R1 in out poly 1k
C1 out 0 1n tnom=25 tc1=-2m
```

At 125 °C these parts give 1110 Ω and 800 pF. With ΔT in kelvin relative
to `TNOM` (default 27 °C), the multiplier is
`1 + TC1 × ΔT + TC2 × ΔT²`. A single `TC` means `TC1`. Alternatively,
`TCE` gives `1.01^(TCE × ΔT)`, also supported on C as a Mirch extension.
Use one law per part. Mixing them, including through inheritance, is an
error. The resulting resistance or capacitance must remain positive and
finite, and conductance must be representable.

Use `R` or `RES` for resistor models and `C` or `CAP` for capacitor models.
An instance can override individual coefficients or `TNOM`. Give a value
positionally or with `r=` or `c=`. Use `DTEMP` for a local temperature
offset or `TEMP` for an absolute temperature in °C. These linear parts
stay at that temperature during a run. For dynamic self-heating see
[thermal devices](physics-ir.md). Inspection shows the adjusted `value`
alongside `nominal`. Edits and ordinary sensitivities use the nominal
value at fixed temperature. Edit `R1.tc1=2m` to change just one
instance, even when it inherits its coefficient from a shared model.
Use the active law's `tc1`, `tc2` or `tce`, its `tnom`, and either
`temp` for fixed-temperature parts or `dtemp` otherwise.
[Checks](../tests/tempco/check.py) exercise
both the AC pole and the transient step response.

Johnson noise uses each part's kelvin temperature and adjusted resistance.
An ordinary resistor accepts `.temp` and `.step temp` across analyses.
Without a temperature coefficient the resistance stays constant. Its
thermal noise still follows ambient in both `noise` and `pss --pnoise`.
`noise --kelvin` overrides all noise temperatures of ordinary resistors
without changing the circuit. To suppress a fixed resistor's noise, use
`R1 in out quiet 1k` with `.model quiet RES (T_ABS=-273.15 TCE=0)`.
With noiseless resistors or unequal temperatures, `noise` integrates
the sampled spectra and declines equilibrium sample differences.

### Sheet resistors and area capacitors

```text
.model contact r (rsh=85.45 tnom=25 tc1=-.00792 tc2=4.25e-5)
.model oxide c (cox=8.85e-5)
Rt pad body contact l=1u w=970.4n
Cs pad 0 oxide l=10u w=970.4n
```

Supply both `L` and `W` in metres. For sheet resistance use
`RSH × (L − 2 SHORT) / (W − 2 NARROW)`. For C, subtract `SHORT` and
`NARROW` once from length and width, then multiply area by `CJ` and
perimeter by `CJSW` and sum them. `COX` and `CAPSW` are aliases.
All corrections default to zero. Drawn and effective dimensions must
be positive. The temperature law applies to the resulting nominal value.
With two positional tokens, use model then value. A numeric, quoted or
braced value can also precede the model name.

A resistor model may include `KF` and `AF` for excess current noise
`KF × |I_dc|^AF / (A × f)` in A²/Hz. Here A is the effective area
in m², or 1 without geometry. With an explicit resistance instead
of `RSH`, dimensions supply the noise area only. This independent
source appears as `.1overf` alongside the white floor.
See the [contact voltage check](../tests/tempco/README.md).

## Behavioral sources

Use a B source to impose a voltage between its first and second pins or
a current flowing from the first to the second. E and G accept the same
voltage and current equations with `VALUE=`. A floating PWM driver can
reference its switching node directly.

```text
.param gain=250
Bcmp gate sw V={LIMIT(2.5 + gain*V(ramp,cmd), 0, 5)}
Bload out 0 I={1m*PWR(V(out),2)}
Btrip alarm 0 V={IF(-I(Vline)>2 && time>5u,5,0)}
Ebuffer drive 0 VALUE={2.5 + 2.5*tanh(100*V(ramp,cmd))}
Gclip 0 sense VALUE={IF(V(err)>0, 1m*V(err), 0)}
Gcurve 0 load TABLE {abs(V(ctrl))} = (0,0) (1,2m) (3,3m)
Bgate gate2 0 V={5*(sin(2*pi*10Meg*time) > 0.9)}
```

Use up to 32 distinct controls. `V(node)` and `V(p,n)` read a voltage.
For a small drop on a high rail, use `V(p,n)` before applying gain.
A direct `V(p)-V(n)` or `V(p)>V(n)` also takes the difference before
rounding the two voltages to evaluate the law. The extra pin pair
appears in `inspect`. Scaling each leg separately can still lose the drop.

`I(Vline)` reads current entering the first terminal of an independent
voltage source in the same instance. A path such as `I(X1.Vline)` can
name a descendant source. Parameters are local to the instance.
`TEMP` is ambient °C and `time` is elapsed seconds, zero for bias and AC.
A declared parameter named `pi` overrides the built-in constant.

| Operation | Behavioral expression |
|---|---|
| Dynamic state | `idt(x)`, `idt(x, initial)`, `ddt(x)` |
| Arithmetic | `+ - * /`, parentheses, `abs`, `min`, `max`, `sqrt`, `sqr` |
| Real powers | `x^y`, `x**y`, `pow(x,y)` |
| Magnitude and signed powers | `pwr(x,y)` gives `abs(x)^y`. `pwrs(x,y)` multiplies that by `sgn(x)`. |
| Logs and exponentials | `exp`, `expm1`, `ln` or `log` (natural), `log10`, `log1p` |
| Angles in radians | `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2(y,x)` |
| Hyperbolic | `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh` |
| Magnitude | `hypot(x,y)` uses a zero slope at the origin |
| Steps and ramps | `floor`, `ceil`, `sgn`, `u` (unit step, ½ at zero), `uramp(x)` = `max(x,0)` |

Use `idt(x, initial)` to accumulate x over time in seconds. Bias and
transient initialization set its output to `initial` (default zero).
The initial expression may depend on parameters and temperature.
`ddt(x)` starts at zero for a stationary prehistory. In AC, the dynamic
gains are `1/(jω)` and `jω` at nonzero frequency. These equations are
useful for feedback controllers and clocks. See also
[behavioral sources in harmonic balance](../tests/rf/README.md#behavioral-sources).

```text
Bpi drive 0 V={.5*v(ref,out) + idt(100k*v(ref,out))}
Bvco clk 0 V={sin(2*pi*idt(1Meg*(1 + v(tune)),.125))}
Bmeter volts 0 V={1u*ddt(v(in))}
```

Each integral advances even inside an inactive conditional arm. To gate
integration use `idt(if(v(enable)>0, v(in), 0))`. There is no implicit
reset. A source can have up to 32 integral states and distinct rates
combined. Use smooth inputs for differentiation. An ideal step would
require an impulse. Comparisons and staircase operations inside `ddt`
are rejected. In SDIRK2, `ddt` of a continuous `abs`, `min`, `max`,
`uramp`, `limit` or `clamp` uses the slope on each side of a corner.
For example, `ddt(abs(v(in)))` changes sign when a ramp crosses zero.
Its output jumps, so driving a capacitor directly can require an impulse.
SDIRK2, BDF and trapezoidal integration use one-sided
slopes for a directly sensed PWL, PULSE or SIN voltage. At a break
measure just before or just after it to select the desired side.
PSS and transient sensitivity cannot replay these prescribed rates.
For the waveform run a direct transient. Rates of solved voltages,
such as an RC filter output, use separate equations.
Set `maxstep` to resolve the fastest oscillation and check the answer
with a smaller step.

For higher derivatives, put each meter on a separate voltage source.
For example, a 1 V, 100 kHz sine gives a peak of 0.394784 V at the
second meter and has the opposite sign there.

```text
Vin in 0 sin(0 1 100k)
Bfirst slope 0 V={1u*ddt(v(in))}
Bsecond out 0 V={1u*ddt(v(slope))}
```

In a direct transient, Mirch follows chains of smooth behavioral
voltage laws back to time and independent voltage drives. Each meter
requests one additional derivative of its input. Feedback, current
controls and integrators still need the solved trajectory. At startup
the zero-time sample shows the stationary bias. The transient uses
the finite right derivatives, with no impulse assigned at the origin.
If a startup impulse would affect the application, model a smooth
turn-on.

After startup a jump in a required lower derivative of an independent
drive raises `E_BEHAVIOR`, even if later terms could cancel it. A delayed
undamped cosine starts at zero slope. Its second derivative can step,
but a third meter would need an impulse. Very high derivatives can
overflow before a meter applies its gain, and repeated differentiation
of nonlinear expressions can exceed the expression size limit.
Literal `ddt(ddt(x))` remains unsupported.

Power binds before a unary sign and chains to the left. Thus `-2^2`
gives −4 and both `2^3^2` and `2**3**2` give 64. The
[.mi language](language.md) groups powers to the right, so the same
`2^3^2` gives 512 there. When moving an expression between languages,
write `(2^3)^2` for 64 or `2^(3^2)` for 512.
Negative bases in a real power require an integer exponent. Mirch
retains its magnitude interpretation of `PWR`. When porting signed
`PWR` from ngspice 47 use `PWRS`. Check the logarithm base as well.
Undefined active values or slopes, including `atan2(0,0)`, can fail
with `E_DEVICE`.

`LIMIT(x,a,b)` or `clamp(x,a,b)` clips x between the two bounds, in
either order. `IF(test,yes,no)` and
`test ? yes : no` accept `< <= > >=`, `&` and `|`. Nonzero is true.
Only the selected arm contributes to the result.

`table(V(ctrl),0,0,1,2m,3,3m)` uses the same curve as the G card above
for positive control voltages. Supply 2 to 256 pairs of signed literals
or parameter names in strictly increasing input order. The output holds
at each end and interpolates linearly inside.

Newton and AC use the active derivative. Small-signal noise analysis
uses this derivative to transfer noise and reports
`ideal_behavioral_source` for these noiseless equations.
TABLE and LIMIT take the right-hand input slope at a corner.

The default transient solver probes explicit comparison thresholds,
TABLE knots, LIMIT bounds and min/max/abs/uramp corners. It also tracks
integer transitions of floor and ceil, sign changes, the angle cut of
atan2 and quarter turns of sin/cos/tan inside event controls. Use comparisons for
switching, e.g. `IF(time>5u && time<5.01u,5,0)`. It retries a crossing
at a shorter interval, then re-solves the departing comparator state
with the arriving capacitor voltages and inductor currents. A measurement
exactly on a jump keeps the arriving limit. Ideal jumps with moving
storage, inconsistent instantaneous constraints or unresolved feedback
can fail. For physical gate slew, use a finite slope as in `Bcmp`.

For a voltage law driving a parallel capacitor, Mirch can recover the
instantaneous branch current from the active voltage and time derivatives.
This requires voltage controls whose slopes are determined by capacitors
and ideal voltage constraints. Current controls and unlatched slope
breaks such as LIMIT remain outside this projection. A comparison like
`IF(V(in)>0,V(in),0)` can change slope at zero. A direct step like
`IF(V(in)>0,1,-1)` would require an impulse of capacitor current.
Mirch reports `E_SWITCH` when this conflicts with the held voltage.
Use a smooth drive or model the output resistance. See the
[branch-current checks](../tests/behavior/README.md#capacitive-load).

Stage samples and a quadratic estimate can miss multiple reversals of
a nonlinear control. Refine `maxstep` below the fastest input feature
to check the result. BDF supports continuous corners such as LIMIT for
[PWM controllers](../tests/bdf/README.md#continuous-pwm-controllers)
on coupled MOS converters with unloaded gates and on uncoupled
converters with [source-referenced gate drivers](../tests/bdf/README.md#pwm-with-gate-overlap-charge)
and voltage measurements. With MOS1 overlap capacitance, the stateless
driver can include a continuous clamp directly in its Vgs law.
Other behavioral event surfaces still require SDIRK2.

Transient sensitivity treats some continuous `IF` and `?:` expressions
as corners. For example, `IF(V(in)>0,V(in),.1*V(in))` has two slopes
that meet at zero. Mirch checks for branches selecting the two compared
operands or vanishing as constant multiples of their difference.
The derivative uses the active branch on the accepted time grid.
At an exact tie the comparison determines the slope, and a two-sided
derivative may not exist. Refine `maxstep` when integrating across a
corner. Other switching predicates still require an event-time derivative.
HB excludes `time` and `I(Vline)` controls.
Read the output branch with `i(Bcmp)` or `i(Ebuffer)`. To measure a
behavioral current source, put a zero-volt V sensor in series.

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
cards. DC, AC and SDIRK2 transient sensitivity accept F and H. Request
the signed gain derivative with `--wrt Fmirror.gain` or `--wrt Hread.gain`.
The sensor current is part of the solve, so edits upstream of the sensor
also propagate to the output.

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
BDF and trap also support voltage switches when an independent DC, PWL
or PULSE voltage source spans the control pins of each switch. They
solve for threshold times on each linear segment and restart at the
crossings. A dwell at the threshold retains the previous state. [Automatic
selection](../tests/bdf/README.md) uses BDF for some switched converters.

With SDIRK2, both integration stages use the last accepted conductance.
Mirch retries
a step at a detected control crossing, holds capacitor voltages and
inductor currents through the event, and solves for the outgoing algebraic
values. A point at the boundary reads the arriving limit. A jump contributes
zero area to a current integral. As with other sampled waveforms, refine
`maxstep` and tolerances if a control could cross and return between samples.
See the [feedback oscillator checks](../tests/switch/README.md).

In switched RLC networks with diode storage behind a series resistance,
SDIRK2 can estimate [endpoint error](../tests/switch/README.md#ringing-after-the-inductor-current-reaches-zero)
for internal states. Measurements and switch controls retain their
interpolation tests. Add a measurement and refine tolerances to check
the phase or peak of fast internal ringing. The same estimate applies to
[open-loop MOS1 bridges](../tests/switch/README.md#a-gate-that-follows-a-moving-source)
with resistive junction contacts and insulated gates driven by static
behavioral voltage laws from independent sources or time. A gate-to-source
drive may float with its switch node.

A [lossless line](../tests/line/README.md#switching-a-termination) can
carry the wavefront launched by a switch, including reflected jumps.
Prebias, moving storage, stage-charge quadrature and sensitivity
are unsupported with discrete switches. At a switch or behavioral
predicate edge, the solver keeps inductor currents, fixed MOS1 gate
capacitances and solved nonlinear storage coordinates. This includes
junction voltage behind a series resistance, bipolar and JFET charge,
and compact transistor charge. It evaluates each terminal's charge again
after solving for the outgoing currents. An ideal jump that would require
an impulse, a singular set of slope equations or unresolved charge can
still fail. See the [stored-charge checks](../tests/switch/README.md).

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

## Measuring ripple, heating and slew

Use `.meas` or `.measure`. The optional analysis name must match the deck.
These transient examples also work as `--ask` bodies after removing
`.meas tran`. See the [gate resistor](../tests/reductions/README.md) for
a circuit where a small signed average hides substantial heating.

```text
.meas tran heat RMS i(Rgate) from=20u to=30u
.meas tran signed AVG i(Rgate) from=20u to=30u
.meas tran swing PP v(gate) from=20u
.meas tran endgate FIND v(gate) AT=30u
.meas tran start DERIV v(gate) AT=21u
.meas tran trip WHEN v(gate)=7 rise=3
.meas tran drive FIND i(Rgate) WHEN v(gate)=7 rise=3
.meas tran slew DERIV v(gate) WHEN v(gate)=7 cross=5
```

`AVG` and `RMS` weight by time over a positive-duration window. `PP`
subtracts the sampled minimum from the sampled maximum. You can put
`avg`, `rms`, `pp`, `min`, `max`, `integ` (integral) or `deriv at=...`
after the probe as in `.measure swing v(gate) pp`. Current averages use
the same charge rules as integrals, including capacitor endpoint charge.
RMS integrates the square of the linear interpolant, or the squared
diode current law on a linear voltage ramp. The sampled meter retains
only per-request state. In JSON, `stats.sampling` gives a contributing
segment count for AVG and RMS and the low and high brackets for PP.

A resistor can charge and discharge a capacitor thousands of times
while transferring almost no net charge. In ordinary R, fixed C, V and I
circuits without prebias, the meter checks whether exactly one resistor
terminal shares a node with just one grounded capacitor. For AVG or INTEG
of that resistor current, KCL gives the signed change in stored charge.
The meter uses it if both window edges are accepted samples and the
voltage change exceeds 64 machine epsilons times the larger endpoint
magnitude. The latter is a roundoff screen, not an error bound. In this
case `stats.sampling` reports two point brackets, one at each endpoint.
A tapped junction, clipped window or smaller change keeps the direct
resistor quadrature. Traces always retain the instantaneous current.

`WHEN` accepts a probe equal to a scalar level and a positive ordinal
`rise=N`, `fall=N` or `cross=N`. The default is the first arrival in
either direction. Optional `from` and `to` bounds select arrivals in
that closed window. FIND or DERIV with WHEN also reports `name.when`
in seconds. The sample uses the original bracket, even when confirming
the event requires a later point. Missing and uncertain events propagate
to the dependent result.

DERIV gives the local secant in V/s, A/s or K/s, using the arriving
segment at a knot and the departing segment at zero. For ordinary
diode current it differentiates the exponential along that segment.
At an explicit instantaneous trigger jump, DERIV and a FIND whose
target also jumps return `unresolved_jump`. Tighten `maxstep` and
tolerances to check slope and waveform resolution.

## Harmonics and distortion

Add `.four FREQ [NHARM] v(node[,ref]) i(device) ...` to a transient.
For example, run `out/mirch run tests/four/drive.cir` to see the spectrum
of a voltage and a signed source current. A 50 mV second harmonic on a
1 V fundamental should give 5% total harmonic distortion (THD).

```text
.tran 1u 2.25m
.four 1k v(out) i(V1)
```

Mirch projects the final period, here 1.25 to 2.25 ms, onto harmonics
1 through NHARM (default 9, allowed 2 to 128) and reports DC separately.
The entire period must fit between TSTART and TSTOP. Choose a settled
window and the correct fundamental. Startup, drift and unrelated tones
can all appear as distortion. Compare longer runs, tighter tolerances
and smaller maximum steps before interpreting weak components.

The JSON result `four.v(out)` gives THD in percent as
`100 × hypot(H2, …, HN) / H1`. Its `dc` and each harmonic's peak
`magnitude` use `signal_unit`. Frequencies are in Hz. Phases are sine
phases in degrees at the **start** of the window. Normalized magnitudes
divide by H1 and normalized phases subtract its phase. Use separate
cards to project a signal at several frequencies. Successive requests
for that probe get keys `four.v(out)`, `four2.v(out)`, and so on.

Phases below the estimated `phase_floor` are null. An unresolved
fundamental returns `unresolved_fundamental` with the spectrum, null
normalized fields and no THD value. The [numerical checks](../tests/four/README.md)
explain this screen and the limits of transient interpolation.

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
decks. Noise rejects K. AC and SDIRK2 transient sensitivity differentiate
`K.k` and the mutual-inductance contribution to each winding `L`, including
voltage integrals evaluated from changes in flux linkage. The derivative
with respect to `K.k` can be nonzero at zero coupling. DC and transient
sensitivity require a positive definite inductance matrix. At DC the
magnetic parameters have zero derivative for a unique bias solution.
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
`--trace FILE` for [CSV, SPICE raw or NumPy samples](../tests/trace/README.md).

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
precede declarations. Arguments evaluate once in the caller. The body
sees its own arguments first, then the parameters and functions of the
defining instance. A global function always sees global bindings.
Function names are case insensitive. Local helpers can shadow outer
functions. Conditional and distribution names are reserved. Duplicate
arguments, wrong arity, missing free names and recursive calls are errors.
These functions run during binding. Use [behavioral sources](#behavioral-sources)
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

A named parameter captures its draw once. Local parameters, formal defaults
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
- `--trace FILE` creates a new [transient waveform](../tests/trace/README.md).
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
- `sensitivity` returns [local derivatives](../bench/gradients/README.md).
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

## Physical conventions

Voltages are node differences. Current is positive into the first pin.
Current **delivered** by a supply is `-i(VDD)`. The integral of current
has units C. The voltage integral uses V·s. AC uses real drive amplitudes
and exp(+jωt). Specify one frequency in Hz per case. A source with a
waveform uses its time-zero value for DC.

For a transient voltage integral or average across a single fixed winding,
Mirch uses the change in flux linkage when both window endpoints are
accepted samples. This includes mutual inductance and respects probe
polarity. It avoids subtracting nearly equal positive and negative pulse
areas. Clipped windows, parallel windings and flux changes too small to
resolve against the bias keep sampled quadrature. A winding driven
directly by piecewise-linear voltage sources also keeps quadrature.
The trapezoids integrate the imposed voltage exactly between corners.

Use `i(name)` for solved branches such as V, E, H or L. In `.op` and `.tran`
you can also probe R, fixed C, voltage-dependent C, I, G, F, S, W and ordinary Shockley diodes directly.

```text
.measure peak i(Dclamp) max
.measure injected i(Dclamp) integral from=1u to=15u
.measure discharge i(Rbleed) at=15u
.measure stored i(Crail) integral from=1u to=15u
```

### Electrical terminal power

Use `p(device)` for instantaneous electrical power **absorbed** in watts
in `.op`, `.dc` or `.tran`. A source delivering energy has negative
power. Integrating power gives signed energy in joules. Keep the sign
when checking a circuit balance.

```text
.measure draw p(Vin) at=750n
.measure heat p(Rload) integral from=0 to=1u
.measure average p(Rload) avg from=0 to=1u
```

For a two-terminal device or controlled output the meter multiplies
the voltage across its two pins by current into the first pin. It
supports solved branch currents, R, I, G, F, switches, ordinary diodes,
fixed C and C(V). Indexed probes report one copy. Voltage-driven and
current-driven elements use the same passive sign convention.

At DC a MOS or BJT uses all four external currents, including gate or
base and body or substrate. Each terminal voltage is relative to the
source or emitter. BJT series contacts contribute to the power at
the external pins. DC also supports JFETs and electrothermal diodes
and resistors. Transient MOS power includes displacement at all four
terminals. It requires a DC bias start without delayed lines.
Feedback switches use SDIRK2. See the [gate-charge balance](../tests/power/README.md).
Electrical work may change stored energy. A watt reading
alone cannot determine junction heating.

The sampled meter interpolates each voltage and current before taking
their product. This retains the interior minimum on a [bipolar
ramp](../tests/power/README.md). An ordinary diode follows its exponential
current law along the voltage ramp. Fixed and voltage-dependent capacitor
work uses the change in stored energy, integrating V dQ between window
voltages. A trace of any power request still reports instantaneous W.

Use `p(Iload) rise=1 level=.1875` for the first arrival at 187.5 mW
or `p(Iload) settled upper=.1875` for the start of the final safe
interval. A [loaded supply](../tests/power/overload.cir) can exceed its
rating between two zero-power samples. Mirch checks both sides of
an interior power extremum. A grazing threshold can give
`uncertain_crossing`. Refine `maxstep` and tolerances on curved signals.
Phasor, harmonic and noise power require different definitions and are
refused.

### Current probes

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
select the full AC solve and support `real`, `imag`, `mag`, `db`, `phase` and `unwrapped`.
[Noise spectra](../bench/noise/README.md#which-current-does-the-meter-see)
accept `mag` for R, G, fixed and voltage-dependent C and supported MOS
drains. They include the device's direct noise current.
For other device laws, harmonic balance or AC and transient adjoints,
a series 0 V source may expose the branch current.

In a [synchronized bank](hierarchy.md#one-outlier-in-a-synchronized-bank),
`i(Xbank[3].R1)` measures one copy. The unindexed `i(Xbank.R1)` sums
the copies without indexed edits. The external supply sees every copy.

In `.op`, `.dc`, `.ac` and a [supported transient](bias.md#measure-displacement-current),
`i(Mout)` reads the current entering the MOS drain as wired on the card.
AC and transient readings include displacement current. See
[the mirror example](bias.md#use-the-drain-current-in-a-sweep)
for the sign convention and compact model checks.

For [DC sensitivities](../tests/current_adjoint/README.md), use
`sensitivity --json --wrt Mout.w` with `.measure load i(Mout)` or
`.measure heat p(Mout)`. The derivative includes changes at fixed bias
and changes in the solved voltages. The general `.op` adjoint covers
solved branch currents, R, I, F, G, ordinary diodes, VSWITCH, fixed and
voltage-dependent capacitors, and MOS drains. DC power derivatives on
these devices include the voltage change at each electrical port.
Multi-terminal BJT, JFET and thermal device power derivatives remain
unsupported.

The [Shockley diode](../tests/diode/README.md) uses IS at the reference
temperature TNOM. The full ordinary card defaults to
`.model junction d (is=1e-14 n=1 eg=1.11 xti=3 tnom=27)`. Set the operating
temperature with e.g. `.temp 125`. Both temperatures are in °C. EG is the
activation energy in eV. The default operating temperature is 27 °C.

For a junction with storage, series loss or breakdown, try
`.model catch d (is=1p rs=2 cjo=5p vj=.7 m=.33 fc=.5 tt=3n bv=30 ibv=1m)`.
Probe `i(D1)` for total terminal current including displacement and
`v(@D1[vj])` for the voltage across its intrinsic junction. These cards use
a [separate junction equation](../tests/diode/README.md#stored-charge-and-breakdown).
For a stored junction with finite RS, requesting its current can require
more SDIRK2 steps than checking its [internal contact](../tests/diode/README.md#internal-contact-current).
Start charged devices from DC or prebias. An explicit `rth` selects a
different self-heating law with constant `cj0`, incompatible with these fields.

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

## Transient steps and initial state

Both native and `--legacy` decks accept
`.tran TSTEP TSTOP [TSTART [TMAX]] [UIC]`. All times are in seconds.
For example, `.tran 10n 5u 1u 2n` starts integration at zero, saves from
1 µs through 5 µs and limits adaptive steps to 2 ns. Without TMAX the
limit is `min(TSTEP, (TSTOP - TSTART)/50)`. TSTEP and TMAX must be
positive, and `0 <= TSTART < TSTOP`. The trace records accepted samples
on their actual time grid. An explicit `--trace-window` replaces the
default trace window. Measurements must lie inside the saved interval.
Inspect `tstep`, `tstart`, `stop` and `maxstep` with `--inspect`.

Transient `init=op` starts at the operating point. If internal level-1
MOS stack nodes with storage in strict cutoff have undetermined voltages, Mirch assumes
[zero initial net charge](../tests/stack_start/README.md) on those
nodes. It solves the coupled capacitance equations and reports the
assumption and initial voltages in `stats.stack_start`. This adds no
leakage. A resistive load on the output is allowed. The free node itself
must have no DC loads and cannot drive another gate. Use prebias to test
a different charge history.

For an [ideal pair without midpoint storage](../tests/stack_start/README.md#no-midpoint-storage),
Mirch can still calculate the output. It solves the midpoint current
balance at each trial. `stats.dc_floating` names the nodes with an
undetermined starting voltage and `stats.stack_gauge` records the
convention. An explicit midpoint voltage measurement or all-node trace
requires a physical model that determines the voltage.

With `init=given`,
C and L use their stated initial voltage and current, defaulting to zero.
The initial solve imposes these constraints, including consistency around
capacitor loops. Device `ic=` fields require `init=given` or UIC.
Use a DC or prebias start for models with internal charge.

```text
Vrail vdd 0 1
Rleak out 0 1k
Chold vdd out 1n
.ic v(out)=.9
.tran 10n 5u
.measure start v(out) at=0
.measure sample v(out) at=1u
```

With `.ic`, Mirch clamps the named nodes for the DC solve. At time zero
it releases those clamps, holds the solved capacitor voltages and
inductor currents, then solves for the remaining voltages and currents.
The sample at zero reads the released circuit. The preceding clamp
currents are in `stats.ic.clamps[].amps_to_ground`. Instant release uses
the same charge checks as an event. For example, a diode with series
resistance can change its pad voltage while retaining its solved junction
voltage. Use a finite `.prebias` ramp if an ideal release would require
an impulse. Instant release does not support delay
lines, discrete switches, `.parallel`, sensitivity or a simultaneous
`.prebias` card.

**UIC changes the stored charge.** In this [hold circuit](../tests/native_tran/README.md)
the output starts at 0.9 V. Append `UIC` and it starts at **1.9 V**.
With UIC or `init=given`, Mirch skips DC and uses `.ic` to assign each
explicit capacitor's first terminal voltage minus its second. Unspecified
terminal voltages start at zero for this calculation. The capacitor
therefore holds −0.9 V when the 1 V source sets its first terminal.
Use `.ic v(vdd)=1 v(out)=.9` to specify both. Give each non-ground
node once. Under UIC, each named node needs an explicit capacitor,
and supplying both `.ic` and device `ic=` for the same capacitor is an
error.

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

The default `method=auto` tries structural solvers first. For ordinary
numerical integration it selects [projected charge BDF](../tests/bdf/README.md)
on eligible driven networks with capacitive storage. These include
mixed-model CMOS, capacitively loaded BSIM4 or level-1 CMOS released
by `.ic` with fixed RC and DC supplies, single-polarity BSIM4 networks
with sinusoidally driven gates, level-1 MOS converters, rectifiers with
junction storage, and some analog amplifiers and samplers.
Resistively driven [coupled RC networks](../bench/spef/README.md) with
positive shunts on both ends of each coupling capacitor can also use BDF.
Smooth nonlinear behavioral RC feedback can qualify even with
`init=given` when current laws drive independent capacitor states.
There is no device count threshold. The [selection rules](../tests/bdf/README.md#automatic-selection)
retain SDIRK2 for certain winding modes and directly driven bipolar or
JFET networks without a SIN drive outside CMOS. Bipolar networks can
use BDF with current drive, resistively isolated voltage drive or
series contacts on all transistors. With only intrinsic BJT storage,
resistors and independent DC or undelayed SIN drives, a sinusoidal
input can also drive a junction directly. Tightening either error tolerance on
a driven compact CMOS chain leaves it on BDF.
Use `--explain` or inspect `stats.method` and `stats.dispatch` on a
direct integration. Pin `method=sdirk2`, `method=bdf` or `method=trap` in
`.tran`, or append e.g. `tran.method=trap` to an existing run. Trapezoidal
integration can reduce damping in resonators. Check for numerical ringing.
These choices bypass structural shortcuts and reject incompatible options.
`--generic` skips shortcuts while still allowing automatic integration
method selection. Use `--profile` to time the general path.

For [periodic steady state](shooting.md), run a transient experiment
with `mirch pss`. Give the drive period or select a rising crossing to
solve a free oscillator's period. For example,
`out/mirch pss examples/pss/pwm.cir --period 2u --probe out` reports
the periodic ripple and mean.

For the adaptive solver,
`maxstep` caps the interval in seconds, `maxsteps` caps accepted steps
(default 1,000,000), `rtol` defaults to 1e−5 and `atol` to 1e−8 V.
Append `tran.maxsteps=10000` to a run to limit the work without editing
the deck. On `E_STEPS`, compare the time reached with the end of the
last input edge before increasing the limit. BDF, trap and SDIRK2 report
accepted and rejected counts and the range of the last 64 accepted step
sizes (or fewer for a smaller cap). The leading error test in this window
can identify a fast state. A large value relative to other tests does
not mean that the accepted step failed its tolerance.
The branch current allowance in A is 0.001 times the voltage allowance.
These controls guide local error. Check a critical measurement by
refining both step size and tolerance. Analytical paths have no time grid.

### SPICE options

```text
.options reltol=1e-5 vntol=1u abstol=1p method=gear
```

`.option` and `.options` accept one or more assignments. For transients
`reltol` sets `rtol`, and `method` selects the same method as on `.tran`.
`gear` selects Mirch's projected charge BDF. This selects a method
family, with Mirch's own error control and order choices.

Use `vntol` in volts and `abstol` in amps. The solver uses one scale
with a current allowance of 0.001 A per volt. It sets `atol` in volts
to the smaller of `vntol` and `1000 * abstol`, using whichever was given
if only one was supplied. The example gives 1 nV and 1 pA. Read the
effective values with `--inspect`. Set each control in one place in
the deck. Command-line `tran.rtol`, `tran.atol` and `tran.method` still
override deck settings.

`temp` is an alias for `.temp` in °C. `tnom` supplies the default model
reference temperature in °C for diodes, bipolar transistors, JFETs,
EKV and BSIM4. A model's own `tnom` wins. A nondefault global `tnom`
is unsupported on level 1 MOS and OSDI cards. Unknown options and
`gmin` are errors. Where leakage matters, specify the physical current
path and its value on the intended terminals.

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
