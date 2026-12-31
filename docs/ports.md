# How much power returns to the source?

A cable can be lossless and still deliver less power than the source sends.
Put a 1 ns, 75 Ω [line](../tests/ports/line.cir) between two 50 Ω instruments.
Measure reflection and transmission at the same time.

```sh
out/mirch ports tests/ports/line.cir --port tx,0,50 --port rx,0,50 \
    --freq 250Meg --freq 500Meg
```

| Frequency | Reflection S11 | Forward S21 | Reflected power |
|---|---:|---:|---:|
| 250 MHz | 5/13 | −12j/13 | 14.79% |
| 500 MHz | 0 | −1 | 0% |

At a quarter wave the input looks like 75²/50 = 112.5 Ω. At a half wave
the far termination appears directly at the input. Both points conserve
power. If you checked only multiples of 500 MHz, the cable would look
perfectly matched. Change both port references to 75 Ω and try again.

## Read the matrix

Declare each port in order with `--port POS,NEG,Z`. Voltage is positive
from NEG to POS. Current enters the network at POS. Z is a positive real
reference resistance. Ports can share a terminal or have separate returns.
To reverse a port, swap its pins. This reverses the sign of its transmission
terms in both directions. It leaves that port's reflection unchanged.

In JSON, `points[k].s[i][j]` is the **outgoing wave at i for an incident
wave at j**, with all other ports matched. Indices start at zero, so S21 is
`s[1][0]`. Each entry is a pair of real and imaginary parts with exp(+jωt).
The matrix uses power normalization even for unequal reference resistances.
Square the magnitude for a power ratio with one port excited. With
coherent drives, sum the complex waves first.

```python
import json
import subprocess

args = ["out/mirch", "ports", "tests/ports/line.cir",
        "--port", "tx,0,50", "--port", "rx,0,50", "--linear", "1Meg", "1G", "1000"]
sweep = json.loads(subprocess.check_output(args))
worst = max(sweep["points"], key=lambda p: abs(complex(*p["s"][0][0])))
print(worst["hz"], abs(complex(*worst["s"][0][0]))**2)
```

Use the AC frequency or [grid](stream.md#sweep-a-frequency) in the input, repeat `--freq F` in the order to
return, or select one inclusive grid. `--linear LO HI COUNT` uses equal
frequency steps and `--band LO HI COUNT` uses equal logarithmic steps.
Each grid takes 2 to 1,000,000 points. Keep the full matrix size in mind.
The command buffers the result to avoid reporting a partial sweep on error.

For a [checked input](language.md), spell out the units, for example
`--port dut.in,0,50Ohm --freq 10MHz`. Terminal aliases, `--experiment` and
parameter edits have their usual scope. Native names ignore case. The
command reads the AC circuit and returns the scattering matrix in place of
deck measurements. Remove independent AC excitations. Keep any DC sources
needed to establish bias. A DC voltage source across a port acts as a short
at AC. Include the actual bias network if the signal must see its impedance.

## Exchange a network

```sh
out/mirch ports tests/ports/line.cir --port tx,0,50 --port rx,0,50 \
    --band 1Meg 1G 301 --touchstone >out/line.ts
```

Use `--touchstone` without `--json`. Neither `--record` nor
`--record-inputs` can be combined with `--touchstone` or `--network`.
Keep external network files alongside the deck for replay.

`--touchstone` writes Touchstone 2.0 to standard output. Frequencies
must increase. Keep the port order and polarities with the file. Check
[an asymmetric two-port in scikit-rf](../tests/touchstone/README.md)
to see how a reversed order could go unnoticed on a reciprocal cable.

## Connect a measured channel

Keep a two-port measurement of the line at 50 Ω, then try a 75 Ω
receiver. Measure the input reflection looking into the loaded cable.

```sh
out/mirch ports tests/ports/line.cir --port tx,0,50 --port rx,0,50 \
    --linear 250Meg 500Meg 101 --touchstone >out/cable.s2p
out/mirch ports - --network out/cable.s2p @src,0,load,0 --port @src,0,50 \
    --freq 250Meg --freq 500Meg <<'DECK'
Rload load 0 75
.ac freq=250Meg
.end
DECK
```

Both points give S11 = 0.2. The load matches the **line**, so the source
sees 75 Ω at both frequencies. Change the load to 50 Ω to recover 5/13 and
0 from the first example. Leave off the deck and expose both ports to
see the full matrix on the input file's frequency grid.

```sh
out/mirch ports --network out/cable.s2p tx,0,rx,0 --port tx,0,50 --port rx,0,50
```

- Use `--network FILE POS,NEG[,POS,NEG...]` once per network. Supply one
  pair for each file port, **in file order**. The file sets the power
  references of its own waves. The `--port` options set the instruments'
  references and the output order. A file port without an instrument
  sees only its actual connections. Add an explicit resistor if needed.
- Use existing deck nodes or introduce an AC junction such as `@src` in
  a mapping. Without a deck, the mappings define all nodes and native
  literals apply. A shared name wires two networks together. Keep a return
  to ground for each group of floating terminals.
- With a deck, the default frequency comes from its AC experiment. Without
  a deck, the first file sets the default grid, including DC if present.
  The deck establishes bias **before** any imported network is attached.
  Include the correct DC bias path in the deck. An imported network supplies
  no DC conduction to the bias solve, even if the file includes a DC sample.
- This option runs in `mirch ports` only. The solver stamps the wave
  relations with a scaled current unknown `u = Z I` per file port, keeping
  ideal throughs, opens and shorts usable even when an impedance or
  admittance conversion would be singular.

For one network without a deck, expose each grounded file port once at
its own reference resistance to get `stats.method=touchstone-direct`.
Mirch can reorder and reverse ports without factoring a matrix. This can
preserve tiny terms that a general solve would lose to cancellation. Use
`--generic` to check the full wave equations.

### Data and interpolation limits

Use single-ended S data with constant positive real references. Mirch reads
[Touchstone](https://ibis.org/touchstone_ver2.1/touchstone_ver2_1.pdf)
1.x `.sNp` and versioned 2.0/2.1 files, including Full, Lower and Upper
matrices. The option line supports Hz, kHz, MHz, GHz and RI, MA or DB
pairs with angles in degrees. An empty `#` selects GHz, S, MA and 50 Ω.
Two-port files use S11 S21 S12 S22 in 1.x. The standard puts all four
pairs on one line. Mirch also accepts line breaks between complete
pairs. Keep the first pair with its frequency and start each frequency
on a new line. Versioned two-ports must declare `[Two-Port Data Order]`.
Larger matrices use receiver rows.
Noise records, mixed-mode order, information blocks and other parameter
types are unsupported.

By default every sample must pass a coherent power check before the sweep starts.
Mirch tests positive definiteness of `(1 + 1e-12)² I − SᴴS` by Cholesky
factorization. The allowance accommodates roundoff at unit gain. A failed
check returns `E_TOUCHSTONE_PASSIVITY` without clipping the data. Testing
each column separately can miss gain from combining simultaneous drives.

For a measured cable and an amplifier, choose the policy for each file
separately. Place each option after its own `--network`.

```sh
out/mirch ports --network cable.s2p in,0,mid,0 --passivity-tol 1e-4 \
    --network amp.s2p mid,0,out,0 --network-active \
    --port in,0,50 --port out,0,50 --freq 1G
```

- `--passivity-tol EPS` requires the largest singular value of S to be
  below `1 + EPS` at **every** sample. EPS is a finite decimal wave
  amplitude allowance of at least `1e-12`. For example, rounding a 45°
  through to `0.70711 + 0.70711j` adds about 4.55 parts per million
  of gain. Use `5e-6` if that fits your measurement uncertainty.
- `--network-active` removes the gain limit for that file. Use S data
  measured at the intended bias. A successful frequency sweep does
  not establish that the connected circuit is stable.

Both options preserve the measured coefficients. Neither makes the data
passive or relaxes the checks for transient fitting. In JSON, each
`networks` entry reports `passivity` (`strict`, `tolerant` or `active`),
`passivity_gain_tolerance` (null for active) and `samples_over_default`,
the number of input matrices that failed the default check.

Inside the measured band the solver linearly interpolates **complex S**
in Hz. A convex combination preserves the wave gain bound. Outside it the
sweep fails with `E_TOUCHSTONE_RANGE`. JSON `networks` reports each input
mapping, references, band, sample count and number of interpolated points.
Check frequency resolution against independent samples. For example, if a
lossless line rotates from +1 to −1 between two measurements, the midpoint
of the interpolant gives **zero transmission**. Passivity alone cannot
establish accuracy, causality or a time-domain model.

### Use a known propagation delay

If the fixture includes known matched line sections, specify the **one-way
delay per port**, in file order, after the corresponding `--network`. For
example, a matched 1 ns two-port with a central filter can use

```sh
out/mirch ports --network channel.s2p tx,0,rx,0 --network-delays 500p,500p \
    --port tx,0,50 --port rx,0,50 --freq 5Meg
```

For each element Sᵢⱼ, Mirch removes the phase of the sum of delays i and j
before interpolation and restores it at the requested frequency. Reflection
at port i therefore uses twice that port's delay. Each phase shift amounts
to multiplying S on both sides by a diagonal matrix of unit phasors, so
the coherent gain bound still holds. Measured points are unchanged. JSON
records the supplied times as `port_delays_s`.

The [midpoint experiment](../tests/touchstone/README.md#can-a-passive-channel-hide-a-delay-error)
reduces worst absolute S21 error from 0.000602 to 0.00000987 using a known
1 ns flight time. A guess that improves transmission can worsen reflection.
Check both directions and both return losses on withheld data.

## Drive a channel in transient

Fit an ordinary SPICE subcircuit from a measured S matrix and drive it
with nonlinear devices. Here a two-port with 50 Ω references includes
a DC point and has no known fixture delays.

```sh
out/mirch channel board.s2p --ohms 50 50 --order 3 --max-error .002 -o board.inc
```

Use `.include "board.inc"` and `Xlink tx 0 rx 0 channel`. The solver
requires the same number of references as file ports. Pin pairs follow
the file order. Use `--delays-s 5e-10 5e-10` to remove known 500 ps
matched fixtures before fitting and restore them with physical delay
elements. Each reflection is advanced by twice its port delay during
fitting. A divider with a 250 ps path between ports can reflect
immediately at its input. Subtracting 125 ps per port would make this
reflection noncausal. Leave internal line delays in the measured data.
Omit `-o` to print the deck, or combine `--json` and `-o` for fit data,
pin order, error maxima and the DC matrix. The command creates a new
include file only after all checks pass. Keep the original S file.
Use `--name` to choose the subcircuit name. Use ASCII letters, digits
and underscores, starting with a letter or digit. A dot denotes hierarchy.

With measured DC the automatic search first checks for a
[physical circuit](#measured-dc-and-physical-circuits).
The automatic search can also fit a common real pole, shared denominators
through order 16 and [shared states](#one-set-of-states-for-all-ports).
For four or more ports and for asymmetric two-ports measured within
one octave, it tries a repeated ladder and then shared states before
searching denominator orders. Otherwise it preserves smaller narrow-band
fits and tries a repeated ladder after orders 1 to 12, then orders 13
to 16 and finally shared states. Each candidate must meet `--max-error`
on the training grid, be stable and pass the all-frequency gain check.
A low-order approximation to a passive circuit can fail the gain check.
When extrapolating DC, automatic selection can try a small uniform
reduction of the fitted S matrix if the original training error is at
most 10⁻⁷. The reduction is limited to 10⁻⁷ and one tenth of the error
budget. Check `gain_scale` in the JSON or the subcircuit comment for
this added loss. The scaled model must pass the same gain and error
checks. A fixed order, measured DC or supplied DC precludes scaling.

During a denominator order search, if the split reserves the highest
frequency for validation, prefer the
first qualifying order that can also predict the last two **training**
frequencies when fitted without them. This helps detect poor extrapolation
at a [sparse band edge](history/channel_fit.md#predicting-the-upper-band-edge).
If no order in that group passes the extra test, use the lowest
qualifying order in the group.
Only then check every withheld entry against `--max-error`. Failure
stops synthesis. Use `--order N` to fix an order from 1 to 16. Extra
poles can be unidentifiable even on exact data.

For VNA data starting above DC, supply a JSON matrix with `--dc-s bias.json`
or explicitly opt into [extrapolation](#if-the-vna-starts-above-dc)
with `--dc extrapolate`.

The same [Python functions](../python/mirch/channel.py) need only the
standard library. Run the [CMOS link](../examples/python/channel.py)
with two receiver loads.

```sh
PYTHONPATH=python python3 examples/python/channel.py out/mirch
```

For your own two-port with known 500 ps matched fixtures on both ports,
start with a file that includes real DC data or choose a DC policy below.

```python
from pathlib import Path
from mirch.channel import fit_touchstone, rlgc

model = fit_touchstone("board.s2p", mirch="out/mirch", ohms=(50, 50),
                       delays_s=(500e-12, 500e-12), max_error=.005)
print(model.time_constants_s, model.validation_error, model.gain_bound)
Path("board.inc").write_text(model.subckt("board"))

trace = rlgc(length_m=.10, r_per_m=50, l_per_m=250e-9, g_per_m=.001,
             c_per_m=100e-12, ohms=50, max_hz=1e9, max_error=.001)
print(trace.sections, trace.max_error, trace.worst_hz)
Path("trace.inc").write_text(trace.subckt("trace"))
```

Connect `.include "board.inc"` and `Xboard tx 0 rx 0 board` in a native
deck. Each file port takes a positive and negative pin in file order.
The RLGC line uses a common return, for example `Xtrace tx rx 0 trace`.
Include the actual drive and load. These models participate in the bias
solve and transient. Use `.tran init=op` and check convergence by reducing
`maxstep` and tolerances. Native [T restrictions](../tests/line/README.md)
apply when the model has delay. Internal resistors and controlled sources
realize a transfer function. Do not use them to predict channel noise,
device dissipation or temperature dependence.

### Small measured gain excursions

A passive measurement can have a small positive gain error. Keep the
strict default unless the instrument uncertainty justifies a different
bound. For example `--passivity-tol 3e-5` (`passivity_tol=3e-5` in
Python) admits a measured positive-frequency wave gain of up to 1.00003.
The include file and JSON report the allowance and how many samples went
over the default. Every measured entry still counts toward `--max-error`.
Both DC and the synthesized model must pass the original gain check.
An active device needs a different physical model.

### If the VNA starts above DC

By default, a missing DC sample stops synthesis. Provide a separately
known real power-wave matrix in **receiver rows**, or explicitly request
the fitted rational function's limit at zero frequency.

```python
settings = dict(mirch="out/mirch", ohms=(50, 50), delays_s=(0, 0), max_error=.002)
known = fit_touchstone("vna.s2p", dc=((0, .8), (.8, 0)), **settings)
assumed = fit_touchstone("vna.s2p", dc="extrapolate", **settings)
print(assumed.min_hz, assumed.dc_source, assumed.dc_s)
```

For a positive starting frequency, fit indices 1, 3, 5, … and withhold
indices 0, 2, 4, … including the lowest frequency. Extrapolation first
fits a free real intercept per transfer. The generated subcircuit records
the measured band and DC source. A supplied matrix cannot override a
measured DC point.

If the positive training frequencies span at most one octave, the
automatic search can also try open or shorted ports at infinite frequency
when the free fit fails. Measured or supplied DC always stays fixed.
With extrapolated DC, the search tries open or shorted ports at DC too.
Even a wider sweep can lie far below a pole. With known DC, the same
endpoint search can rescue a fit whose training error is at most 10⁻⁷
but whose extrapolated gain fails certification.
The JSON field `endpoint_constraints` and netlist comment give the
assumed limits before any reported gain scaling. A coarse approximation
can [hide a gain peak](history/channel_fit.md#when-the-measurement-spans-less-than-one-octave).
Before scaling, the constrained candidate must match the best training
residual seen or reach 10⁻⁷. The same all-frequency passivity test
and independent validation apply. These limits describe
the rational model between the delays. They are assumptions about
unmeasured frequencies.

For an equal-reference two-port spanning at most one octave of training
data, automatic DC extrapolation can fit the
[even and odd reflections](history/channel_fit.md#separate-poles-for-opposite-drives)
independently. After removing known delays, the training data must have
S11 = S22 and S12 = S21 to within 10⁻¹². Each mode can use up to 12
poles. The modes and reconstructed matrix must meet the tighter of
10⁻⁷ and `--max-error` on training data. Prefer these smaller fits
if they need no gain reduction. Otherwise try the common denominator
first. Check every withheld matrix entry against `--max-error` once.
The JSON field `reflection_modes` gives the two sets of derivative
states and endpoint assumptions in even, odd order.

**DC is not identifiable from a finite band alone.** A through channel
and an AC-coupled channel can agree within 0.002 from 10 MHz to 1 GHz,
yet differ by 0.8 at DC. Verify bias independently before relying on a
transient. The AC `ports --network` interpolation still rejects queries
outside the measured band.

### A resonant channel

For a single oscillatory mode, fit one stable conjugate pole pair shared
by all S entries, or supply the undamped natural frequency in Hz and Q.
Use the same references and known matched delays as above.

```python
ring = fit_touchstone("series.s2p", dc="extrapolate", resonance="fit", **settings)
print(ring.resonance.frequency_hz, ring.resonance.quality_factor, ring.gain_bound)
Path("series.inc").write_text(ring.subckt("series"))
```

For example, `resonance=(503.292121e6, 3.162278)` fixes the denominator
and fits only the real numerators. Require Q > 0.5. Model the channel
between the delays as

```text
q = s / (2π f0)
S(s) = D + (L + q B) / (1 + q/Q + q²)
```

Each driven port uses two coupled capacitor states. A shared denominator
fit alternates linear solves and weighting by the previous denominator.
This single-pair option cannot recover a resonance missed by the measurement. Use a denser sweep if a
narrow peak matters. For this model `gain_bound` gives the certified
ceiling 1 + 10⁻¹², which may be loose. See the
[series LC replay and gain test](history/channel_fit.md#can-a-vna-sweep-recover-a-resonance).

### Several poles in one channel

Use `order=3` to fit a real pole and a resonant pair together, or three
real poles. The fitter identifies the common denominator directly, so
repeated poles are allowed. Orders 1 through 16 require more fitting
frequencies than states per input. Supply measured or known DC whenever
possible. Here is a four-port with a measured DC point.

```python
board = fit_touchstone("board.s4p", order=4, mirch="out/mirch",
                       ohms=(50,)*4, delays_s=(0,)*4, max_error=.002)
print(board.validation_error, board.dc_s)
Path("board.inc").write_text(board.subckt("board"))
```

Each driven port adds up to four capacitor states in this example.
Start with the lowest plausible order. In the
[three-port diplexer](history/channel_fit.md#an-asymmetric-three-port-diplexer),
order 14 fits the sampled band but violates passivity, order 15 passes
and order 16 is unidentifiable. Check an independent sweep and the actual
switching circuit. The [stability and passivity tests](history/channel_fit.md#several-modes-identified-together)
cover the fitted model at all frequencies. They cannot establish the
true response between samples or discover unmeasured delays.

### One set of states for all ports

A channel with 30 storage elements and six ports may need only 30
states total. Automatic fitting can use a low-rank matrix of frequency
differences to identify up to 40 states shared by two to eight ports
with equal reference resistances. The JSON field `state_space` gives the
matrices `a`, `b`, `c`, row-major `direct` and the time `time_s` in
seconds. For incident waves u and reflected waves y these encode

```text
time_s dx/dt = a x + b u
           y = c x + direct u
```

If the rank is unclear or larger than 40, the fitter can approximate
a distributed response with up to 80 states. It includes the measured
output waves in the state basis to discourage large high-frequency gain
and adds a small amount of frequency-dependent damping that preserves
DC. The include file and `state_space.damping` in JSON report the
[normalized damping parameter](history/channel_fit.md#distributed-multiports).
It is already included in the matrices. Either path requires training
error at most 10⁻⁷ before any permitted uniform gain reduction.

Measurement noise, missing resonances and weakly excited modes can
prevent recovery. A quadratic energy inequality checked with exact
integers certifies stability and the coherent gain bound of the emitted
coefficients. Check the
[derivation and independent star circuit](history/channel_fit.md#shared-states-from-frequency-differences)
for the distinction between the certificate and sampled accuracy.

For transient replay, set `maxstep` to resolve the fastest edge of
interest. With a resistively isolated PWL or PULSE voltage drive, the
linear model's grounded capacitor states can use automatic BDF at
`rtol` ≤ 10⁻⁴. This avoids small steps near internal turning points.
Adding nonlinear loads can change the selected method.

### Repeated passive sections

When DC is extrapolated, automatic fitting can try a repeated series RL
and shunt GC circuit. This requires equal references and two, four, six or
eight ports. The search stops at 64 sections and requires more training
frequencies than storage elements per trace or mode. The maximum training
error must satisfy both 10⁻⁸ and the requested limit. The usual withheld
check runs once after selection.

Inspect `repeated_ladder` in the JSON for the count, one-based port
groups and component values per section in SI units.

* For a single trace or an exchange-symmetric pair, the modal search
  tries every assignment of ports to ends. A pair has common and
  differential modes in that order. On a single trace the series path
  can also include one or two parallel RL branches. The `skin` list
  gives each branch's resistance `r` and time constant `tau`. Its
  inductance is `r * tau`.
* For two to four traces, the `bus` model allows unequal trace values,
  magnetic couplings `k` and mutual capacitors `cm`. Trace order follows
  the first port group. The final shunt can be full or half size
  (`last_shunt`). The lowest training frequency must reveal the pairing
  through dominant transmissions and the orientation through the shunt
  susceptance. Singular open or short conversions can prevent recovery.

The native subcircuit keeps the usual pin pairs. Passive elements,
a positive definite inductance matrix and power-preserving port
connections give a unit gain bound. The result is a possible circuit
consistent with the samples. It cannot establish physical topology,
propagation delay or out-of-band response. See the
[recovery and reversal checks](history/channel_fit.md#recovering-a-repeated-section).

### Measured DC and physical circuits

With at least eleven training points including DC, automatic fitting
can recover the following circuits. They use the usual two terminals
per file port. Look for `physical` in the JSON. Positive passive
components give a gain bound of one. Explicit `--order`, `--static`
or pole choices skip this search.

* For a one-port open at DC with positive frequencies spanning at most
  one octave, try two series RLC arms in parallel with a shunt capacitor.
  The fit factors the admittance near the measurement band so small
  differences between the two resonant frequencies survive rounding.
* For a reciprocal lossless two-port with equal references and a direct
  connection at DC, try one to three cascaded lossless T lines.
  Unwrapped transmission estimates the total delay. First reflections
  from both ends seed a fit of impedances and delays using all reflections.

Both require absolute complex S error at most 10⁻⁸ on training data
as well as the requested tolerance. Every withheld entry still has to
meet `--max-error`. Closely spaced resonances, unresolved reflections
and delay aliases can mislead this search. Different delay choices may
be indistinguishable on a uniform grid. Check the fitted parameters
against independently known device values, line lengths and flight times.

### A uniform line with skin effect

Automatic fitting can also identify a reciprocal, end-symmetric
two-port with equal references and measured DC whose series impedance
follows R + jωL + K(1+j)√f. The shunt admittance can include one
Debye relaxation, G + sC∞ + sΔC/(1+sτ), with s = jω. The flight
time uses √(LC∞). The extra capacitance ΔC affects the low-frequency
response. Each cell has two shunts, each with a series RC branch when
dispersion is present. In `physical`, `debye_f` gives each branch's
capacitance in farads and `debye_tau_s` its time constant in seconds.
Both are zero without dispersion.

The first positive training frequency and every training-grid gap
must each span less than half a turn of the inferred flight phase.
Check for aliases against physical length and wave speed. For a bare
line omit `--delays-s`. Each matched fixture delays its own reflection
by twice the specified delay. Distributed skin loss can reflect a
wave immediately even on a trace with a long through delay.

The positive-frequency law must agree within 10⁻⁸ in absolute S on
training data. The emitted circuit approximates the skin term with eight
parallel RL branches in series per cell. If least squares gives a
nonpositive branch resistance on a short sweep, positive integration
weights supply a second approximation. Both use up to 256 cells
interleaved with lossless delays. Check `physical` for the flight
time, section count and component values. Whole-line shunt leakage
uses the DC estimate `dc_g_siemens`. Compare it with `band_g_siemens`
from positive frequencies. Both estimates appear in the deck. The
actual circuit must match DC within 10⁻¹² and meet `--max-error`
on all training and withheld entries. Large fits can be expensive in
transient. See the [trace checks](history/channel_fit.md#skin-loss-and-the-first-reflection).

### A long uniform line measured as a two-port

A 500 ps line accumulates ten full phase turns by 20 GHz. A low-order
rational fit may miss the first arrival. If the board is a single
uniform line with constant R, L, G and C, give a physical upper bound
on its front delay in seconds. Here the bound is 1 ns.

```sh
out/mirch channel trace.s2p --ohms 50 50 --uniform-line 1e-9 \
    --max-error .002 --json -o trace.inc
```

Use **three pins** in this mode, for example `Xtrace near far 0 channel`.
The return is shared. Require equal real reference impedances, reciprocal
end-symmetric DC and a measured or separately supplied DC matrix. A
[synthetic 20 GHz replay](history/channel_fit.md#inferring-a-long-line)
checks first arrival and a separate scattering grid.

Start from a delay bound based on the trace length and dielectric.
Use a dense sweep. The first positive fitting frequency times this
bound must be at most 0.25 and every fitting-grid gap times the bound
less than 0.5. A false bound can conceal aliases. Connectors, vias and
frequency-dependent losses can defeat the uniform-line assumption.
Compare the full measured channel after connecting reflections and loads.

### What the fit guarantees

Supply the **file** power references and known delays, including zeros.
Mirch checks every input matrix and removes the indicated port phases.
The fitter holds measured or supplied DC fixed. To bypass automatic
order selection, supply
`time_constants_s=(25e-12, 100e-12)` for a chosen set of real poles.
Use `time_constants_s=()` for frequency-independent scattering after
delay removal. At least five strictly increasing samples are required.
For files including DC, even indices starting at zero fit the model.
Odd indices test it without refitting. A failed gain bound, unresolved
basis or absolute complex S error above `max_error` in **any** entry stops synthesis.

For real poles, the model between matched delays is

```text
S(s) = D + sum Rk / (1 + s Tk)      Tk > 0
```

The matrices are real and can be asymmetric. For the real-pole
model, each driven port needs at most one RC state per pole. The internal voltage `u = Z I` keeps both
terms of `V − u = S_voltage (V + u)` in the equations when one wave
vanishes. Convert a power-wave entry ij to voltage waves by multiplying
by √(Zi/Zj). The states evolve in the circuit solver, including feedback
from both terminations.

**This is an assumed rational extension beyond the measured band.**
No automatic delay discovery, gain clipping or transient error guarantee
is provided. The
[alias example](../tests/touchstone/README.md#can-a-passive-channel-hide-a-delay-error)
shows why even perfect agreement can hide a wrong flight time.
Check independent frequencies, the edge spectrum and timing with a
wider-band measurement. A conservative passivity test can refuse a
passive network. See [bounds and replays](../tests/channel_fit/README.md).

### Choose a lossy line

Use constant per-metre R ≥ 0, L > 0, G ≥ 0 and C > 0 in Ω, H, S and F.
The default `method="split"` places exact static R/G sections between
native delays. It preserves the first possible through arrival. For a
lumped model use `method="pi"`. Either model is passive by construction.
The generator doubles the number of sections until both reflection and
transmission agree with the distributed solution at sampled frequencies.
The default `max_sections=1024` caps this search. To repeat on a finer
mesh pass `min_sections=2*trace.sections` (a power of two). The reference in ohms
defines the error comparison, without adding a termination.

For nonlinear loads, delayed history can exhaust the step budget even
with a few sections. If this happens, [try the lumped model](history/channel_fit.md#what-if-the-line-drives-a-clamp)
and check its bandwidth against the actual edge.

A small sampled error through 1 GHz can still hide a 36 mV
[early signal](history/channel_fit.md#can-the-receiver-switch-before-flight)
on a 100 ps edge. Increase `max_hz` and tighten `max_error` to check
the decision.

### Include conductor and dielectric dispersion

A resistance measured at DC can miss the high-frequency attenuation.
Use measured or separately fitted relaxation poles with `method="pi"`
in `rlgc` or `coupled_rlgc`. The two conductors of a pair get identical
terms, leaving the mutual branches frequency independent. This example
has a known 50 Ω impedance at every frequency.

```python
import math
from mirch.channel import rlgc

knee = 500e6
line = rlgc(length_m=.04, r_per_m=12.5, l_per_m=250e-9,
            g_per_m=.005, c_per_m=100e-12, ohms=50, max_hz=1.5e9,
            max_error=.004, method="pi",
            conductor_poles=[(knee, 250)],
            dielectric_poles=[(knee, 250/(math.tau*knee*50**2))])
```

Supply a positive frequency in Hz and a positive strength for each pole.
For angular frequency `w = 2πf` of that pole, the extra per-metre terms are

| Input | Strength | Contribution | Section realization |
|---|---|---|---|
| `conductor_poles` | D in Ω/m | Z gains `D s/(w+s)` | R in parallel with L, inserted in series |
| `dielectric_poles` | E in F/m | Y gains `E s/(1+s/w)` | R in series with C, shunted to return |

Base R and G are DC values. Use the high-frequency L and C, because
each pole adds D/w to low-frequency L or E to low-frequency C.
The synthesis grid adds quarter-octave samples around each knee.
The [dispersion replay](../tests/coupled/README.md#dispersion) separates
the spatial approximation from time integration and the material model.
Positive strengths give a passive finite-band approximation to skin effect
and dielectric relaxation. The frequency check assumes the supplied
pole model, so also compare it to independent material data.

### Couple two traces

For two uniform symmetric conductors, request a physical π ladder
(`method="pi"`, the default) or two modal delays with section losses
(`method="split"`). Wire both near pins first, then both far pins, then
the common return. For example, `Xline tx_a tx_b rx_a rx_b 0 pair`.

```python
from mirch.coupled import coupled_rlgc

pair = coupled_rlgc(length_m=.1, r_per_m=36, l_per_m=280e-9,
                    g_per_m=.01, c_per_m=100e-12, mutual_l_per_m=80e-9,
                    mutual_c_per_m=12.5e-12, mutual_g_per_m=.00625,
                    ohms=50, max_hz=1e9, max_error=.002)
print(pair.even.max_error, pair.odd.max_error)
print(pair.subckt("pair"))
```

Use SI values per metre. R and self L are series terms on each conductor.
C and G connect each to the return. `mutual_c_per_m` and `mutual_g_per_m`
are **additional** nonnegative physical branches from A to B. If the
electrostatic solver supplies a Maxwell capacitance matrix, use the row
sum for C and negate the off-diagonal entry for the mutual branch.
`mutual_l_per_m` is signed with both dots at TX. Its magnitude must be
below self L. All three mutual terms default to zero.

For the π network both wires use the same mesh with coupled inductors.
The delay version generates two more subcircuits named `pair_even` and
`pair_odd` and follows the same T restrictions as a single line.
Use the π network for nonlinear loads if delay history stalls.
Check both crosstalk polarities and repeat with smaller time steps and
a wider band. The [two-flight check](../tests/coupled/README.md) shows
how a victim can see the wrong sign even with small in-band S errors.

## What gets solved

For passive RC networks, `stats.method=ac-waves-mesh` means Mirch
included the reference resistors directly in the graph, reused one
elimination per frequency and reconstructed the differential drops.
Run the same command with `--generic` to compare the general solver on the
same network and port order. Compare individual complex entries, especially
the weakest transmission between two ports.
See [the method and its numerical limits](../bench/ports/rc-mesh.md).

The general solver linearizes the original circuit at its own DC operating point.
Only then does it add the reference loads. For incident and outgoing
**voltage** waves a and b at a port, V = a + b and I = (a − b)/Z.
Keeping b as an unknown avoids converting an open-circuit impedance
matrix at a singularity. The solver reuses the factorization between
incident directions, checks each against the original stamps and refines
small residuals before normalizing each wave by √Z.

This is a small-signal calculation. It cannot establish large-signal
stability or guarantee the depth of a cancellation below numerical
resolution. Inspect the [tests](../tests/ports/check.py) for a DC-biased
transistor and a reflection below one unit of roundoff in the incident
voltage. Changing the reference or terminal connections changes the
physical experiment.

[Three-port checks](../bench/ports/README.md) compare all directions
against circuit equations and an independent simulator. The extended
contact sweep also records unresolved cases at extreme impedance ratios.
