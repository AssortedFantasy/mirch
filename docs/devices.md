# Native devices and models

Start with the [native deck](native.md) for sources and a CMOS inverter.
Use [hierarchy](hierarchy.md) for subcircuits and [models](models.md) for
optional builds. [Probes](measure.md#physical-conventions) use current
entering the first terminal.

| Example | Meaning |
|---|---|
| `Q1 out base 0 np area=2` | [Bipolar](../tests/bipolar/README.md#what-the-device-supports) collector, base, emitter, optional substrate, model and area factor |
| `T1 tx 0 rx 0 z0=50 td=1n` | [Lossless line](../tests/line/README.md) with two terminal pairs, 50 Ω impedance and 1 ns flight time |
| `N1 x 0 a area=1` | [OSDI instance](../tests/osdi_generic/flow.cir) with descriptor-ordered terminals, model name and instance assignments |
| `Mn out in 0 0 mod w=2u l=180n delvto=8m` | Drain, gate, source and bulk. BSIM4 also accepts `delvt0` (final zero) for the signed threshold shift. Specify only one spelling. |

Q and J both accept a positive area factor as a final number or as
`area=2`. On Q, a final number which names an existing model keeps
its meaning as a model following a substrate pin. Use `area=` to avoid
this ambiguity. In subcircuits, write `area={size}` for a parameter.

## Diodes, heat and MOS channels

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

For [level 3 junctions](../tests/diode/README.md#process-junctions), use
`D1 sense bulk pad area=6p pj=10u` or `D1 sense bulk pad w=2u l=3u`.
Check `effective_area`, `effective_pj`, `bottom_F`, `sidewall_F` and
`series_ohm` with `mirch inspect`. Geometry changes the leakage as well
as the stored charge.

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

Use `Jname drain gate source model [area=...]`. The optional positive area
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

Supply both `L` and `W` in metres on the instance or as model defaults
(`L`/`DEFL`, `W`/`DEFW`). A model can instead specify a default value
with `R`/`RES` or `CAP`. For sheet resistance use
`RSH × (L − 2 SHORT) / (W − 2 NARROW)`. For C, subtract `SHORT` and
`NARROW` once from length and width, then multiply area by `CJ` and
perimeter by `CJSW` and sum them. `COX` and `CAPSW` are aliases.
For a dielectric use `THICK` in metres and optional relative permittivity
`DI` (default 3.9) in place of CJ. On C, `DEL` removes twice that amount
from each dimension. On R, `DW`, `DLR`, `TC1R` and `TC2R` alias NARROW,
SHORT, TC1 and TC2. All corrections default to zero. Drawn and effective dimensions must
be positive. The temperature law applies to the resulting nominal value.
With two positional tokens, use model then value. A numeric, quoted or
braced value can also precede the model name.

A positive instance `SCALE` multiplies the nominal R or C and `M`
puts that many copies in parallel. The resistance scales by SCALE/M
and the capacitance by SCALE×M. Check the resulting `value`,
`effective_l` and `effective_w` with `mirch inspect`. Use `--wrt R1.w`
for sensitivity to the drawn width. The [process card tests](../tests/tempco/process.py)
exercise the same geometry through a native deck, checked model import
and locally scoped component.

A resistor model may include `KF` and `AF` for excess current noise
`KF × |I_dc|^AF / (A × f)` in A²/Hz. Here A is the effective area
in m², or 1 without geometry. For parallel copies, use each copy's
current and add the independent powers. With an explicit resistance instead
of `RSH`, dimensions supply the noise area only. This independent
source appears as `.1overf` alongside the white floor.
See the [contact voltage check](../tests/tempco/README.md).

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
| Selection and interpolation | `if(test,yes,no)`, `limit(x,a,b)`, `clamp(x,a,b)`, `table(x,x1,y1,x2,y2,...)` |
| Dynamic state | `idt(x)`, `idt(x, initial)`, `ddt(x)` |
| Arithmetic | `+ - * /`, parentheses, `abs`, `min`, `max`, `sqrt`, `sqr` |
| Real powers | `x^y`, `x**y`, `pow(x,y)` |
| Magnitude and signed powers | `pwr(x,y)` gives `abs(x)^y`. `pwrs(x,y)` multiplies that by `sgn(x)`. |
| Logs and exponentials | `exp`, `expm1`, `ln` or `log` (natural), `log10`, `log1p`, `softplus(x)` (overflow-safe ln(1 + exp(x))) |
| Angles in radians | `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2(y,x)` |
| Hyperbolic | `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh` |
| Magnitude | `hypot(x,y)` uses a zero slope at the origin |
| Steps and ramps | `floor`, `ceil`, `sgn`, `u` (unit step, ½ at zero), `uramp(x)` = `max(x,0)` |

In a behavioral comparator, `1+tanh(x)` and `1-tanh(x)` use a logistic
form to retain the small output near saturation. For example,
`1+tanh(-40)` is about 3.61 × 10⁻³⁵ even though `tanh(-40)` alone
rounds to −1. See the [split bias test](../tests/behavior/check.py).

[Scalar parameters](native.md#scalar-expressions-and-functions) and B
sources have different evaluators. Use `expm1`, `log1p`, `idt` and `ddt`
in B expressions. Use `int` and `ternary_fcn` in scalar parameters.
Both accept `if` and three-argument `clamp`.

Use `idt(x, initial)` to accumulate x over time in seconds. Bias and
transient initialization set its output to `initial` (default zero).
The initial expression may depend on parameters and temperature.
`ddt(x)` starts at zero for a stationary prehistory. In AC, the dynamic
gains are `1/(jω)` and `jω` at nonzero frequency. These equations are
useful for feedback controllers and clocks. See also
[behavioral sources in harmonic balance](history/rf.md#behavioral-sources).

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
[PWM controllers](history/bdf.md#continuous-pwm-controllers)
on coupled MOS converters with unloaded gates and on uncoupled
converters with [source-referenced gate drivers](history/bdf.md#pwm-with-gate-overlap-charge)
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
