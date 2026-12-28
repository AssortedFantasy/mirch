# Small-signal noise

How much noise reaches the output, which devices contribute, and how big
would the disturbance be at the signal input? Use an ordinary AC deck with
one or more `.measure ... mag` observations. A current through a V, E or L
branch works too. Run from the repository root.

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
  add no fluctuations of their own. The CLI rejects semiconductor models
  with `E_NOISE_MODEL`. Transmission lines, compact cascades and
  synchronized replicas return `E_NOISE_UNSUPPORTED`. The experiment
  assumes stationary small-signal operation. Read `stability.status`
  before using a stationary noise budget. Two circuits can give
  [identical spectra with opposite startup](stability.md).
  Periodically switched and quantum noise remain outside this model.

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
processes from the actual DC bias. An empty law is an error.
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
[contour solver](../../src/noise_contour.cpp) requires every node to reach
ground through resistors and shorted voltage sources. This sufficient
condition rules out undamped poles on the integration path. A lossless LC
pole could otherwise contribute a contour residue with no resistor source.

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
constant and the report uses `constant_port_loss`. Otherwise the same
contour handles this reciprocal admittance.

Check `output_integration` and `input_integration` separately.
`passive_contour` uses numerical convergence tests. `trapezoidal_psd_hz`
is a sampled estimate. Active, muted, injected and current-output cases
use this latter rule. Refine the grid and vary its alignment. A successful
sampled run alone cannot exclude an unseen peak. `--sampled` explicitly
selects trapezoids and bypasses the intersample gain screen.

Exit 1 preserves partial results. Check for `zero_gain`, `uncertain_gain`,
`possible_gain_null` and `unresolved_contour`. A passive RC
[chord bound](../first_use/notch.md) catches both single and double
signal nulls between sampled frequencies. For other sampled input integrals
a gain phase change beyond 90° warns of a possible null. These screens
can be conservative and the phase test can miss a double zero. Invalid
requests, model errors and failed solves exit 3 with a diagnostic.

## Reproduce the comparison

```sh
make -s -j8 out/check-noise out/mirch
out/check-noise
python3 tests/noise/check.py out/mirch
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
