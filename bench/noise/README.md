# Small-signal noise

For time-dependent external disturbances, [replay a seeded noise path through a comparator](transient.md).

How much noise reaches the output, which devices contribute, and how big
would the disturbance be at the signal input? Use an ordinary AC deck with
one or more `.measure ... mag` observations. Probe voltage or current
through a solved branch such as V, E, H or L. Device currents through
R, G, fixed or voltage-dependent C and supported MOS drains also work.
Run from the repository root.

```sh
make -s -j8
out/mirch noise --input V1 --contributors bench/noise/divider.cir
out/mirch noise --input V1 --mute-noise R2 --kelvin 300 bench/noise/divider.cir
out/mirch noise --input Iphoto --inject-current-noise Iphoto 2p bench/noise/tia.cir
out/mirch noise --input I1 --band 1 100k 2 bench/noise/tank.cir
out/mirch noise examples/filter.mi --experiment bandwidth --input drive \
    --observe amplitude --band 1Hz 100kHz 101 dut.r=2kOhm
```

The first divider has **9.104 nV/√Hz** at the output. Its voltage gain
is 0.5, so the equivalent input noise is twice that. In the transimpedance
stage the reference input is current. Adding 2 pA/√Hz to the photodiode
port gives about 2.041 pA/√Hz total referred to that input.

- Both native decks and checked AC experiments use the
  [shared input path](../../tests/frontend/README.md). Pass `--mi` for checked stdin
  or `--legacy` for a native deck with a title. In checked mode names are
  case-sensitive. Use frequency units for the band endpoints and
  `--inject-current-noise photo 2pA` for 2 pA RMS in a 1 Hz bandwidth.
  Sample count and `--kelvin` take bare numbers.
- By default all observations must be magnitudes. Use `--observe NAME`
  once per desired output when an experiment also declares phase or
  other AC measurements. You can add a probe with `--ask`, for instance
  `--ask 'branch = mag(tone.i(drive.p))' --observe branch` in the filter.
- `noise` and `--noise` select the same command. `--input` names one
  independent voltage or current source. Gain uses one unit of that
  source, regardless of its AC amplitude. A second nonzero AC drive is
  rejected. DC values still set the operating point.
- Read `results.<name>.points`. Each frequency is in Hz. **Power**
  spectral densities are one-sided, in V²/Hz or A²/Hz. Take their square
  root for the more familiar amplitude densities. The real and imaginary
  gain use the input and output units in the report. With `--contributors`,
  each `source_output_psd` array follows the top-level `sources` order.
- Without `--band` the request uses the deck's AC frequency. Supply
  `--band LO HI COUNT` for logarithmically spaced points including the
  endpoints and integrated RMS values in V or A. COUNT is the **total**
  number of samples. The accepted range is 2 through 1,000,000.
- Each positive resistor contributes independent
  [Johnson noise](https://www.analog.com/media/en/training-seminars/tutorials/mt-047.pdf#page=2),
  represented by a parallel current spectrum `4 k T / R` with
  `k = 1.380649 × 10⁻²³ J/K`. The default bath is 300.15 K.
  `--kelvin` sets the resistor bath only. `--mute-noise R2` removes the
  fluctuations of R2 while leaving its loading intact.
  `--inject-current-noise Iphoto 2p` adds an independent white source
  across the terminals of an existing current source. Its argument is an
  amplitude in A/√Hz. Both options can repeat on distinct names.
- Ideal capacitors, inductors and independent and controlled sources
  add no fluctuations of their own. A [voltage-dependent capacitor](../../docs/physics-ir.md)
  uses the differential capacitance at DC bias. Its `lossless_voltage_cap`
  law excludes dielectric loss and leakage. Model these separately if
  they matter. Models without a specified noise law
  return `E_NOISE_MODEL`. Transmission lines, compact cascades and
  synchronized replicas return `E_NOISE_UNSUPPORTED`. The experiment
  assumes stationary small-signal operation. Read `stability.status`
  before using a stationary noise budget. Two circuits can give
  [identical spectra with opposite startup](stability.md).
  Periodically switched and quantum noise remain outside this model.

An ideal behavioral source adds no independent fluctuations. Its bias
derivatives transfer noise from every sensed node. For example, an
open-circuit output of `3*V(in) + 6*V(ctrl)` sees `4 k T (9·50 + 36·25)`
V²/Hz when the two inputs see independent 50 Ω and 25 Ω resistors.
The [regression](../../tests/noise/check.py) also reverses the second
gain and uses a current output.

### Which current does the meter see?

`.measure drain i(M1) mag` observes current entering the drain as wired,
including charge and the device's own noise. Mirch adds each source's
direct terminal current to its response through the network before taking
the squared magnitude. This also determines the sign in cross spectra.

For example, an ideal current source driving only a resistor fixes its
total current. The resistor still develops a noisy voltage. A voltage clamp
instead gives a measured current spectrum of 4kT/R. Likewise, tying both
MOS channel ends to ground suppresses the channel's external voltage
noise while leaving a drain current fluctuation. The
[terminal checks](../../tests/noise/check.py) cover both limits.
Observing the current in a parallel `--source-resistor` would give the
noise source a direct path unavailable to the input signal, so that
noise-figure request returns `E_NOISE_SOURCE`.

An open package lead can be noisy even when it contributes nothing to the
receiver pad. In the [receiver check](../../tests/noise/check.py) the open
end of a 0.4 Ω lead sees the resistor's full thermal voltage. Its pad sees
only the 50 Ω termination filtered by 1 pF, or 43.716 µV RMS from 100 MHz
to 3 GHz. A 100 kΩ return at the pin makes the lead's contribution nonzero.
Mirch uses the circuit connections and the selected probe to identify idle
series branches in uncoupled passive networks. It still checks the current
balance at every node.

Taking two samples at different times? The
[thermal sample experiment](samples.md) integrates the entire classical
spectrum of a passive RC network. It needs no frequency grid or signal
input. Two channels with zero simultaneous covariance can be correlated
150 ns apart.

## How much photocurrent gives unity signal-to-noise ratio?

Choose a signal frequency in the measured band.

```sh
out/mirch noise bench/noise/tia.cir --input Iphoto --band 100 5Meg 2001 --reference 100
```

For the [single-pole stage](tia.cir), a 100 Hz photocurrent of **64.18 pA RMS**
produces the same output RMS as all the noise from 100 Hz through 5 MHz.
Read `reference_input_rms` in the top-level `input_unit` (A here).
It divides `output_rms` by `reference_gain`, the magnitude of the signal
transfer at `reference_hz` (99,997 V/A here). It uses the same output
integration method and band as `output_rms`. Narrow `--band` to model
a narrower measurement. A checked experiment takes e.g. `--reference 100Hz`.

`input_rms` answers a different question. How much noise would reach the
input after undoing the transfer at **every** frequency? Its squared
value integrates `output_psd / |gain|²` over the band. Here it gives
**910.38 pA RMS**. Moving the signal to 5 MHz reverses the ordering.

An off-grid reference triggers a separate gain evaluation without
changing the samples or quadrature. Check `reference_status` separately
from `input_status`. A signal null elsewhere in the band can leave
`reference_input_rms` available when `input_rms` is undefined. At a
zero or unresolved reference gain the tone metric is null.

## What noise does the receiver add?

```sh
out/mirch noise bench/noise/lna.cir --input Vin --source-resistor Rs --mute-noise Rload --contributors
out/mirch noise examples/mi/lna.mi --experiment linear --observe gain \
    --input Vin --source-resistor Rs --mute-noise Rload --contributors
```

`--source-resistor` identifies the physical source resistance. Put it in
series with a voltage input, leaving their shared node untapped, or in
parallel with a current input. Keep its noise enabled. A noisy external
load also contributes to the result unless you mute it. Here `Rload` is
external and `Rt` models the loss of the amplifier's tuned circuit.
Muting both would understate the amplifier noise.

Each point gives `noise_factor` F and `noise_figure_db` = 10 log₁₀ F.
Let S be the sum of the output PSDs of all other unmuted processes,
including injected noise. At signal gain H,

```text
F = 1 + S / (|H|² N₀)
N₀ = 4 k T₀ Rs   for a voltage input, V²/Hz
N₀ = 4 k T₀ / Rs for a current input, A²/Hz
```

The source reference T₀ is fixed at **290 K**. The ordinary spectra and RMS
still use the actual resistor bath. A matched attenuator with power loss
4 at 290 K gives 6.021 dB, or 9.031 dB if you include a 290 K load.
Check `input_status` for a null or unresolved gain and `stability.status`
before interpreting the small-signal result. This calculation assumes a
linear receiver at its DC bias. A large interferer can shift that bias.

Try the [bias and emitter sweep](lna.py).

```sh
python3 bench/noise/lna.py --ngspice "$REFS/ngspice-47" > out/lna.json
```

The [example](lna.cir) at 2.4 GHz gives **1.43545 dB** with gain
6.6661 V/V at 770 mV bias and 2 nH degeneration. Counting the 500 Ω
load raises the figure to 1.78260 dB. Decreasing the inductor to 0.5 nH
raises the gain to 11.2997 V/V but also raises the amplifier noise figure
to 1.50971 dB. These are two point measurements, with no guarantee
about intermediate frequencies or large-signal operation.

The comparison checks gain, input and output noise amplitudes and noise
figure at 2.4 and 2.5 GHz. It uses ngspice's output contribution from
Rs to normalize the other noise to 290 K and checks for stable operation
in Mirch. Against ngspice 47 all 20 points agreed within 3.76 × 10⁻⁷ dB
in noise figure and 1.60 × 10⁻⁷ relative in amplitude density on the
combined build from `e989348`. `seconds` counts the Mirch calls including
startup and JSON parsing. The ngspice checks run separately.

## Semiconductor sources

Read `noise_laws` in the JSON and use `--contributors` for individual
sources. The [intrinsic laws](../../src/noise_devices.cpp) use the DC
bias and `device_kelvin` from the deck. `--kelvin` affects resistors only,
including the BJT's extrinsic resistors. These are classical SPICE model
predictions. Macromodel accuracy depends on which noise paths the author
represented.

For BSIM4, BSIM-CMG and PSP103VA, see the
[compact noise models and reference checks](../../models/bsim4/README.md#stationary-device-noise).
These use the linked device equations and their own internal nodes.

| Device | Independent current spectra in A²/Hz |
|---|---|
| D | `.id` gives the sum of forward and reverse shot powers for ideal diodes (`n=1`). See below for the net-current approximation and fitted ideality factors. |
| NPN, PNP | `.ic` and `.ib` give 2q times the absolute intrinsic collector and base currents, each returning to the emitter. RB, RC and RE already appear as individual resistors such as `r(Q1.b)`. No substrate shot source or high-frequency correlation. |
| NJF, PJF | `.id` gives channel thermal power 4kT × ⅔ × abs(gm). No gate shot source. |
| NMOS, PMOS level 1 | `.id` uses the long-channel interpolation (`nlev=3`). Set `nlev=2` for the earlier gm-only default. |

An ideal Shockley junction at equilibrium carries two equal, independent
Poisson currents. The net current vanishes. Their noise powers add to
`2q × Is × (exp(V/Vt) + 1)`, where Vt = kT/q. At zero bias this is
`4q × Is = 4kT × G` for differential conductance G = Is/Vt. Both directions
drive the same two terminals, so `.id` reports their combined power.
With 1 µA saturation current and a parallel 1 nF capacitor at 300.15 K,
the [equilibrium check](../../tests/noise/check.py) predicts √(kT/C) =
2.035686 µV RMS. The sampled sweep spans fourteen decades centered on
6.153 kHz and gives 2.035690 µV RMS.

`--junction-shot bidirectional` requires every plain D model to have
`n=1`. A fitted `n` alone cannot specify the microscopic currents.
Inserting n into the exponential would violate the equilibrium result by
a factor n in power. `--junction-shot net` selects the SPICE convention
`2q × abs(I)` for comparison. It gives **zero at zero bias** and can
underestimate noise near equilibrium. By default ideal D models use
bidirectional noise, and other D models use the net approximation with
an explicit limitation in `assumptions`. Neither option alters BJT,
JFET or compact model sources.

A continuous `VSWITCH` contributes channel current noise 4kBT G between
the switched terminals, even at zero DC drop. G is the same interpolated
conductance as in the circuit. The control port draws no current and
adds no noise. [Periodic noise](../../docs/shooting.md#periodic-ac-and-noise-folding)
uses the instantaneous square root of this spectrum along the orbit.

The gm approximation misses the Johnson floor of an on-channel at zero
drain bias. For MOS1 `nlev=3`, define U as positive overdrive at the
active source and a = max(0, 1 − abs(Vds)/U). Substitute
`KP × (W/L) × U × (1+a+a²)/(1+a)` for abs(gm). At zero drain bias this
gives the full thermal noise of the channel conductance. At cutoff the
level-one channel contributes zero. The law is a classical long-channel
approximation and does not model short-channel excess noise. Cards with
explicit `nlev=0`, `1` or `2` retain the gm approximation. The JSON
`assumptions` flag its missing zero-bias channel noise. For comparisons
with older results, specify `nlev` in the model card in both tools.

A positive model `kf` enables a separate `.1overf` source. Defaults are
`kf=0 af=1`. For D, BJT and JFET use `KF × abs(I)^AF / f`, with junction,
base and drain current respectively. A BJT uses its total base current.
For equal current density an area-N device has N^(AF−1) times the flicker
power of N independent unit devices. They agree for AF = 1. For MOS1 the ngspice 47 conventions
are

- `nlev=3` (default) or 2 uses `KF × gm² / (W × L × Cox × f^AF)`.
- `nlev=0` uses `KF × abs(Id)^AF / (L² × Cox × f)`.
- `nlev=1` replaces L² with W × L.

`noise_cox` is the MOS1 oxide capacitance per unit area in F/m² for
noise only. The default 3.4531438 × 10⁻⁴ F/m² follows the reference
100 nm oxide fallback. Storage still uses the explicit CGS and CGD.
Integrals with active sources use the sampled grid. Check grid
refinement around resonances and at low frequencies for flicker noise.

For an independent comparison use [ngspice 47](../../docs/references.md).
Omit `--model` to run the 13 standalone devices. Adding the
[pinned amplifier](../macromodel/README.md) exercises a photodiode TIA
with and without a clamp at −40, 27 and 125 °C.

```sh
python3 bench/noise/devices.py --ngspice /path/to/ngspice-47 --model /path/to/TL072.301
```

Starting from `e989348`, the revised solver at `eb49ec1` agreed with
ngspice within 0.68 ppm on the standalone fixtures and 2.15 ppm on the
TIA in input and output amplitude density. Each case covers 71 points
from 1 Hz to 10 MHz. The comparison selects `--junction-shot net` to
match the reference and sets ngspice GMIN to 10⁻¹⁶ S to avoid attributing
artificial leakage to device current. Agreement checks implementation of
the assumed laws. It cannot establish that the amplifier model captures
every physical noise source.

## Which resistor deserves attention?

In this [differential readout](bridge.cir) each amplifier sees the
opposite signal. Both also pick up noise from Rn. Reverse the polarity of
that pickup on just one arm and compare the two runs.

```sh
out/mirch noise bench/noise/bridge.cir --input Vsig --cross left right --contributors
out/mirch noise bench/noise/bridge.cir --input Vsig --cross left right --contributors coupling=-.01
```

Both runs report **34.646 nV/√Hz per channel** at 100 kHz. Even their
signal gains and individual source powers agree. Rn accounts for 100/101
of each channel's noise power.

| Pickup on the second channel | Noise after subtraction | Would quieting Rn help? |
|---|---:|---|
| Same sign | 4.875 nV/√Hz | No. Its noise cancels. |
| Opposite sign | 69.119 nV/√Hz | Yes. Rn now accounts for 400/402 of the difference power. |

Try `Cb.c=2n` at the original polarity. The mismatch leaves **14.150
nV/√Hz**. The output fails a 10 nV/√Hz target even with the same noise
coupling. Add `--ask 'diff v(a,b) mag'` to check the power using a
direct differential probe.

`--cross FIRST SECOND` takes two selected observations. Repeat it to
obtain more pairs in the top-level `cross` array. Each point gives the
one-sided cross spectrum **E[X conj(Y)]** as real and imaginary parts.
X is FIRST and Y is SECOND. Reversing the arguments conjugates the result.
For Ra = Rb = Rn = R, define A = 1/(1 + jωR Ca) and B = 1/(1 + jωR Cb).
Here Ra and Rb are independent and the only shared source is Rn.
The cross spectrum is 4 k T R × (R Ga) × (R Gb) × A × conj(B).

If the outputs share a unit, `difference_psd` is the power density of X−Y.
Mirch subtracts the complex transfers to each independent process before
squaring. Subtracting rounded cross and output powers can erase a weak
independent noise floor. As with any subtraction, check a direct probe
where possible if the individual transfer amplitudes nearly coincide.
The calculation reuses the existing adjoints. It retains one frequency's
complex source amplitudes for the requested outputs and reports point
spectra only. The band integration methods below apply to the individual
traces.

## Why an adjoint

For the biased matrix `A = dF + jω dQ` and observation c, solve
`Aᵀ z = c`. A unit current from p to n produces `z[n] − z[p]`.
Multiply each source PSD by the squared magnitude of its transfer and
sum. One adjoint covers all independent sources at that frequency.
A forward unit-drive solve checks the complex gain H for every observation.
Passive reciprocal networks reuse one factorization for both directions.
With no storage or custom spectra, a whole band repeats the same result.

The [C++ interface](../../src/noise.hpp) accepts a strictly increasing
frequency array, observations and independent current processes.
Each process may drive multiple branches with coherent complex weights.
Sum their transfers before squaring. A device provider can supply these
processes from the actual DC bias, overriding the built-in laws.
An empty override result is an error. An optional `weight_hz` replaces
a branch's constant weight at each frequency.
[The tests](../../tests/noise/check.cpp) compare against independent
forward solves and exercise a synthetic model provider at bias.

The input PSD is the output PSD divided by `|H|²` **at each frequency**.
At zero gain the report keeps output noise and omits the referred value.
A [cancellation check](../../src/noise_gain.cpp) compares H with the scale
of the individual forward and adjoint terms. A balanced bridge behind a
buffer may have a rounded gain near 10⁻¹⁷. A genuine 5 × 10⁻²¹ amplifier
gain still resolves in the attenuation control. This check is a
conditioning indicator and gives no certified forward error bound.

## A band can hide an entire resonance

The [parallel tank](tank.cir) resonates at 1122.018454 Hz. From 1 Hz to
100 kHz its output is **64.374 nV RMS**. Plain trapezoids at 10 points
per decade give 2.010 nV. Moving the resonance onto a sample at 1 kHz
makes the same calculation return 1962 nV. Use `--sampled` for this control.

For a passive isothermal network, the
[Nyquist relation](https://rftoolbox.dtu.dk/book/Ch4.pdf#page=6) gives
output voltage PSD `4 k T Re Z`, where Z is the impedance seen across
the observation with the independent sources zeroed. The
[contour solver](../../src/noise_contour.cpp) must rule out undamped modes.
A lossless LC pole could contribute a residue with no resistor source.
In such a mode every resistor must have zero voltage and zero current.
Merge ideal voltage sources into supernodes. At any nonzero frequency,
if all but one term of a current balance or a branch equation vanish,
the remaining term must vanish too. Propagate those zeros from ground.
For coupled windings, the voltage depends on every current with a
nonzero mutual inductance to that winding. An open winding can still
have an induced voltage. Reaching all node potentials rules out a
lossless resonance. Failure to prove this leaves the sampled estimate
in place.

The [winding tests](../../tests/noise/check.py) include a 1 nF capacitor
behind two coupled 1 µH windings at 300.15 K. With coupling ±0.8, three
samples from 100 Hz to 10 GHz miss most of its noise. Contour integration
recovers 2.035686 µV RMS, within 0.000001% of the full-band `sqrt(kT/C)`.
The power check includes `2 M Re(conj(I₁) I₂)` for each winding pair.

In complex frequency z measured in Hz, use the impedance at `s = 2πz`.
Cauchy's theorem gives

```text
∫[lo,hi] Re Z(i f) df = Im ∫[i lo,i hi] Z(z) dz.
```

Bend the second path into the open right half-plane. With midpoint m and
half-width r its right semicircle is `z = r sech(u) + i (m + r tanh(u))`.
A pole inside the frequency band can be arbitrarily close to the original
axis and still be far from this path. The implementation halves the
quadrature step, checks dissipated power and extends the low endpoint
by `log(hi/lo)` in u. A fixed cutoff missed 24.7% on a 1 Hz to 10²⁸ Hz
divider stress test despite apparent convergence. The requested sample
count and the extra solves in `stats.contour_nodes` are separate. Two
reported tank samples used 621 extra contour points.

For current drive at the probe port, input noise uses `4 k T Re(1/Z)`.
A single resistor R feeding this port from a grounded ideal voltage source
adds a factor R². If all storage shunts the port, the real part of 1/Z is
constant and the report uses `constant_port_loss`. Otherwise the reciprocal
admittance needs a second damping check with the probe shorted. Failure
here warns of a possible signal zero. A single source resistance can
also give constant referred noise far from the port. Check that both
signal and noise enter through that same resistance, then use the
current law again to rule out a transfer zero at the probe.

A current observation uses the dual relation `4 k T Re Y`. Insert a
unit voltage in series with the observed branch. For a resistor or
capacitor, its Norton equivalent supplies the test current. Compute
the admittance by adding up complex power in the network, including
the drop across the observed part after subtracting the test voltage.
This includes the resistor's own generator. Check against the current
at the test port. A series ammeter carries the same noise as the
voltage drive, so both can reuse one integral. Stop reusing it at a
current split. For RC or RL currents and coupled RL voltages, all poles
are real and the contour can follow the imaginary axis directly.
Integrating dissipated power there avoids cancellation when the current
is almost reactive or two induced voltages nearly cancel. A failed voltage
power check triggers one correction using the unrounded products of
frequency and storage, followed by the same check.

Check `output_integration` and `input_integration` separately.
`passive_contour` uses numerical convergence tests. `trapezoidal_psd_hz`
is a sampled estimate. Active, muted and injected cases use the latter
rule. Even a passive circuit can require sampled input integration
when the gain to the probe is a general transfer function. Refine the grid and vary its alignment. A successful
sampled run alone cannot exclude an unseen peak. `--sampled` explicitly
selects trapezoids and bypasses the intersample gain screen.

Exit 1 preserves partial results. Check for `zero_gain`, `uncertain_gain`,
`possible_gain_null` and `unresolved_contour`. A passive RC
[chord bound](../first_use/notch.md) catches both single and double
signal nulls between sampled frequencies. For other sampled input integrals
a gain phase change beyond 90° warns of a possible null. These screens
can be conservative and the phase test can miss a double zero. Invalid
requests, model errors and failed solves exit 3 with a diagnostic.

## Series resonance and ambient temperature

A 1 Ω driver, 47 nH bond wire and 2 pF load put a 519 MHz resonance
between samples on an 11-point grid from 1 MHz to 10 GHz. At 27 °C
the full-band variance is kT/C. The finite-band result is 45.52 µV RMS,
compared with 7.71 µV from trapezoids. See
[the regression](../../tests/noise/check.py) for both the load voltage
and the transfer zero across the series LC pair.

```sh
python3 bench/noise/series.py --mirch out/mirch --jobs 4 \
    --ngspice "$(command -v ngspice)" > out/series.jsonl
```

The optional [campaign](series.py) integrates the squared transfer
analytically over each finite band. It varies frequency (1 kHz to 2.4 GHz),
Q (1 to 1000), temperature (−40 to 125 °C), drive, orientation and sample
count. Add `--baseline path/to/older/mirch` to preserve earlier results.
On x86-64 with GCC 14, revision `0d0c0a0` rejected 288 of 432 cases at
non-default temperatures. Of the 60 complete results, 24 missed the
output RMS by over 10%. Another 84 returned partial results. With both
fixes, all 432 input and output RMS values agreed within 10⁻¹² relative.
The 64,944 ngspice 47 spectral samples agreed within 2 × 10⁻⁷ relative,
yet 252 of its integrated output values missed by over 10%. The choice
of deliberately sparse grids matters. These totals do not compare
well-resolved adaptive or dense integrations.

### Current probes at very different scales

```sh
python3 bench/noise/series.py --currents --jobs 4 > out/series-i.jsonl
python3 bench/noise/current_range.py --jobs 4 > out/current-range.jsonl
```

The first command adds loop probes to the 432 trials. The finite-band
integral now includes the factor (2πfC)². Full-band loop current
variance tends to kT/L. Worst relative RMS error in the same build
was below 10⁻¹². The [second campaign](current_range.py) checks 1,536
series RC and RL networks. It observes the current at the source, an
ammeter, the resistor and the reactive element. Each has the same RMS.
For an RC high pass far below cutoff, even the closed form needs care.
Expand `x − atan(x)` near zero to keep its cubic term.

All four output currents agreed with the closed forms within 10⁻¹²
relative in every case. Revision `0d0c0a0` missed by as much as 39%.
The number of partial results fell from 189 to 88. In those 88 some
sampled gains remain unresolved. Check `input_status` before using the
input-referred spectrum, even when output noise is available.

## Reproduce the comparison

```sh
make -s -j8 out/check-noise out/mirch
out/check-noise
python3 tests/noise/check.py out/mirch
# Also compare compact drains to a series meter with both model backends
python3 tests/noise/check.py out/mirch-models --osdi out/models/bsimcmg.osdi
python3 bench/noise/compare.py --ngspice "$REFS/ngspice-47" > out/noise.json
```

[The comparison](compare.py) adapts the 10 kΩ divider, muted lower
resistor and 1 µF filtered divider from ngspice 47
`examples/noise/resdiv.cir`. It adds a finite-gain noiseless transimpedance
stage. At Mirch revision `98b4bdf` and 27 °C all 22,212 sampled frequency
pairs agree within 1.739 × 10⁻⁷ relative amplitude. The ngspice build uses
`k = 1.38064852 × 10⁻²³`. Each RMS pair in the report lists output then
input. Reference results are retained even where the integral disagrees.

The filter has gain `0.5 / (1 + j 2π f × 0.005)`. Its white referred
spectrum integrates to 5.757761 µV RMS. Integrating the output
Lorentzian by arctangent gives 63.720680 nV RMS.

| Points/decade | Mirch output nV | ngspice output nV | Mirch input µV | ngspice input µV |
|---|---:|---:|---:|---:|
| 10 | 63.720680 | 63.649004 | 5.757761 | 6.459960 |
| 100 | 63.720680 | 63.719951 | 5.757761 | 5.824399 |
| 1000 | 63.720680 | 63.720662 | 5.757761 | 5.764389 |

In `src/spicelib/devices/res/resnoise.c` of ngspice 47,
the input integral uses the current inverse gain at both interval
endpoints. This explains why its flat input spectrum and integrated
result differ by 12.20% at 10 points per decade. For the active stage,
Mirch's own trapezoidal output estimate at that spacing is 6.12636 µV
against 6.10524 µV analytically. At 1000 points per decade the error
falls below 3.5 × 10⁻⁷ relative. No simulator timing comparison is implied.
