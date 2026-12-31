# Measurements

On a [native deck](native.md), put `.measure NAME` before a probe or
add it with `--ask 'NAME PROBE ...'`. Use the [checked syntax](language.md#parts-and-experiments)
for `.mi`. A transient [trace](trace.md) stores samples separately.

| Question | Native card |
|---|---|
| What is the DC output? | `.measure bias v(out)` |
| What is the magnitude at each AC point? | `.measure gain v(out) mag` |
| Where does the output first drop through 1 V AC? | `.meas ac unity when vdb(out)=0 fall=1` |
| When does it first rise to 0.5 V? | `.measure half v(out) rise=1 level=.5` |
| When does it stay in range through the end? | `.measure ready v(out) settled lower=.9 upper=1.1` |
| How much energy does the supply absorb? | `.measure work p(V1) integral` |

Jump to [AC reductions](#measure-a-frequency-response), [ripple and slew](#measuring-ripple-heating-and-slew),
[crossing intervals](#measuring-the-time-between-crossings), [Fourier spectra](#harmonics-and-distortion),
[power](#electrical-terminal-power), [current](#current-probes) or [result status](#interpreting-a-result).

## Measure a frequency response

This low-pass has a 2 V small-signal drive. Its output reaches 1 V at
`sqrt(3)/(2πRC)` or about 275.66 kHz. The phase there is −60°.

```spice
Vin in 0 ac 2
R1 in out 1k
C1 out 0 1n
.ac dec 200 1k 10Meg
.meas ac peak max vdb(out)
.meas ac unity when vdb(out)=0 fall=1
.meas ac lag find vp(out) when vdb(out)=0 fall=1
.meas ac amps find im(R1) at=100k
```

Use `vm`, `vr`, `vi`, `vdb`, `vp` or `vup` for magnitude, real part,
imaginary part, dB, phase or unwrapped phase. Use `vdb(a,b)` to measure
the difference before projection. Current versions start with `i`.
The native forms `v(out) mag`, `real`, `imag`, `db`, `phase` and
`unwrapped` work too. Phase is in **degrees**. Decibels measure
20 log₁₀ of magnitude relative to one base unit (1 V or 1 A). To measure
voltage gain directly, use a 1 V AC drive. Zero magnitude gives
`undefined_db` or `undefined_phase`.

Add a reduction to a native deck with an explicit frequency grid or
use `--ask 'peak max vdb(out)'` on that deck.

- MIN, MAX, PP and AVG use line segments between projected samples
  in Hz, even on logarithmic grids. AVG weights by frequency width.
  Optional `from=` and `to=` clip the curve. MIN and MAX report the
  earliest frequency in a tie. FIND AT samples the same curve.
- WHEN returns Hz. Choose `rise=N`, `fall=N` or `cross=N`. Default is
  the first crossing in either direction. N may be `last`. An exact hit
  inside the window counts on arrival only if the next segment continues
  through the level. Touching a peak or notch does not count. A hit at
  the window end counts, one at the start does not. A flat segment
  on the threshold within projection roundoff gives `ambiguous_crossing`.
  A missing event gives
  `no_crossing_in_window`. FIND WHEN reports the crossing as `name.when`.
- For a bandpass use e.g.
  `.meas ac bw trig vdb(out) val=-3 rise=1 targ vdb(out) val=-3 fall=1`.
  The result is target frequency minus trigger frequency in Hz.
  Each count starts at its own window start. Check `bw.trig` for the
  trigger and `bw.at_hz` for the target.
- Wrapped phase interpolates along the shorter arc. A reduction across
  the cut at ±180° reports `phase_wrap`. Use `vup` for continuity from
  the first sample. Half turns within roundoff and lost continuity after
  a zero can give `ambiguous_phase`. Sample densely enough that phase
  changes by **less than 180°** between points.

Read these values in top-level JSON `results`. A failed solve returns
only the solved prefix of the grid. A successful solve can still have
incomplete measurements. A logarithmic stop is a ceiling. A request
between the last point and that ceiling gives `outside_sampled_band`.
Look for `at_hz`, the sampled interval `bracket_hz` and the number of
matching `crossings`. A bracket describes interpolation, never a bound
on physical error. Refine the grid to check for narrow peaks and multiple
crossings. In Python use `answer.value("unity", "Hz")` for a reduction
and `answer.sweep("Hz")` for per-point probes like `.meas ac gain vdb(out)`.

The grid starts at START and advances by factors of `10^(1/N)` for
`dec` or `2^(1/N)` for `oct`. For example, `.ac dec 20 10Meg 5G`
takes 54 samples and ends at about 4.467 GHz. A request at 5 GHz has
no enclosing interval. A scalar AC solve at 5 GHz can check that point
directly. For a reduction over the entire band, use a linear grid with
both endpoints or extend the logarithmic grid and check interpolation.

[Replay the AC tests](../tests/ac_band/README.md) for resonance and delay cases.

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

## Measuring the time between crossings

Measure the inverter's propagation delay at 900 mV by adding a crossing
pair to the [CMOS inverter](native.md#cmos-inverter).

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

## Physical conventions

Voltages are node differences. Current is positive into the first pin.
Current **delivered** by a supply is `-i(VDD)`. The integral of current
has units C. The voltage integral uses V·s. AC uses real drive amplitudes
and exp(+jωt). Specify frequencies in Hz. A source with a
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
points and integrates clipped segments. For eligible BDF and trap
[point requests](../tests/bdf/README.md#scheduled-samples), the meter
supplies the sampling bracket and the solver evaluates the accepted
step polynomial at the requested time. Interpolating a saved trace
linearly can give a different value.

For a sampled minimum or maximum,
JSON `stats.extremum_at` gives the earliest winning time in seconds and
`stats.sampling` gives its interpolation interval. A trace starting exactly at the
level has no incoming edge there. Analytical methods instead locate edges
on continuous solutions. The reported results can consequently differ.

The [extracted RC methods](spef.md#find-the-glitch) also return
`stats.extremum_at`. Each time witnesses a voltage or current on the
continuous solution, including between source corners. Their search
bounds the error in the value. A broad or repeated peak can have
many nearly equal witnesses with very different times. If rounding
the peak time to the simulation clock would put the signal outside
the search allowance, the amplitude remains available without a timestamp.

When a voltage crosses a requested level, SDIRK2 can retry the step to
resolve the [local slope](history/gradients.md#crossing-slopes).
Adding a crossing request can therefore change the accepted grid and
slightly change other measurements. A saved trace keeps its original grid.

| Case status | Meaning |
| --- | --- |
| `ok` | All requested measurements returned finite values. |
| `incomplete` | Solve succeeded. Read the affected result status, e.g. `no_crossing_in_window`, `undetermined_dc`, `zero_conductance`, `unresolved_fundamental` or `outside_sampled_band`. See [missing answers](errors.md). |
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
