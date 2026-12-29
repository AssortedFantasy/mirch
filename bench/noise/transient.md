# Replay the same noise through a clock edge

A StrongARM comparator sees **+154.65 µV** across its inputs 10 ps before
the clock starts to rise. At 450 ps the latched difference is **−799.97 mV**.
The preclock sample alone would predict the wrong decision. Keep both
disturbances fixed while refining the circuit simulation.

## Apply a finite-band source

For a 1 kΩ resistor at 300 K, inject the Norton current in parallel.
Use the checkout's Python client with `PYTHONPATH=python`.

```python
from mirch.transient_noise import BandNoise

johnson = BandNoise(high_hz=10e9, white_psd=4 * 1.380649e-23 * 300 / 1000,
                    seed=8, bins=16)
print(johnson.subckt("bath", source="current"))
print("Xnoise sp inp bath")
print("Rsp sp inp 1k")
```

Append the printed cards to a native circuit before `.end`. The RMS current
across draws is `johnson.rms`, about 407 nA. For a series voltage source
multiply the PSD by R² and select `source="voltage"`. Positive current
flows from the first terminal to the second. Positive voltage raises
the first terminal above the second. A voltage chain adds internal nodes,
so a parallel injection usually costs less.

The same subcircuit can be connected directly to a [Python
circuit](../../python/mirch/_circuit.py). Here the positive terminal of the
noise current is grounded, so a positive draw charges the capacitor.

```python
from mirch import Circuit

sensor = (Circuit().subcircuit(johnson.subckt("bath", source="current"))
          .instance("Xnoise", [0, "x"], "bath")
          .resistor("R1", "x", 0, "1k").capacitor("C1", "x", 0, "2f")
          .tran("500p", maxstep="1p").measure("reading", "v(x) at=90p"))
with sensor.study(mirch="out/mirch") as sim:
    print(sim.ask().value("reading", "V"))
```

Each instance of the same definition plays **the same waveform**.
Use distinct seeds and names for independent sources. Save the generated
text to preserve the precise input across platforms. Mirch sees ordinary
`SIN` sources with phases set at zero time. The DC operating point sees
their initial values. Allow warmup for stored energy in the receiving
circuit. Refining or rejecting solver steps consumes no random numbers.

## What spectrum does this produce?

Use one-sided power densities in A²/Hz or V²/Hz. Square an amplitude
density first. Between `low_hz` and `high_hz` the target is

```text
S(f) = white_psd + flicker_psd_1hz / f_Hz
```

A positive lower cutoff is mandatory for flicker. Each active component
gets `bins` equal-power intervals in each requested band. Draw one frequency in each
interval, uniformly in Hz for white and uniformly in log frequency for
flicker. Give its sine and cosine coefficients independent Gaussian draws
of variance equal to the interval's integrated power. Consequently the
expected product of samples separated by τ is the integral of
S(f) cos(2πfτ) over the band. The implementation writes the equivalent
peak amplitude and phase.

A single path has discrete lines. Its long-run power and correlation can
differ from the ensemble. Increase the number of bins and compare many
seeds for a narrowband receiver or a long record. Changing the number of
bins changes the waveform. Treat this as explicit external noise. It omits
internal transistor noise, bias-dependent intensities and device correlations.

## A correct PSD can still predict too many samples above threshold

Consider a single stationary sample after a low-pass RC with pole
`fc = 1/(2πRC)`. Drive it with white Gaussian noise up to 100 fc.
A continuous Gaussian model gives a probability of 0.001350 above
three output standard deviations. For finite lines the sample is Gaussian
**given the frequencies**, but those frequencies change between seeds.
A draw with an unusually strong response near the pole can dominate
the tail. Split the band near the pole to reduce that variation.

```python
from math import tau
fc = 1 / (tau * 10_000 * 10e-12)
path = BandNoise(high_hz=100*fc, breaks_hz=(fc, 3*fc, 10*fc, 30*fc),
                 white_psd=4 * 1.380649e-23 * 300 / 10_000, bins=8, seed=7)
```

The [check](transient.py) uses the analytic RC transfer to compute the
variance for each frequency draw, integrates the conditional Gaussian
tail exactly and averages over 4,096 seeds. With 40 evenly spaced bins
the estimated probability is 0.003083. With the **same 40 lines** split
across five bands as above it is 0.001349. Repeat this check around your
own resonances and refine the bands independently of the time step.

## Replay and check

```sh
python3 bench/noise/transient.py --mirch out/mirch
# Also exercise the comparator on the mixed compact model build.
python3 bench/noise/transient.py --mirch out/mirch-models --osdi out/models/bsimcmg.osdi
```

The [driver](transient.py) compares the powers below and above 1 MHz with
the integrated input PSD. Over 4,096 draws the variance after a 10 kΩ,
10 pF RC was 0.9976 times the predicted variance (35.086 µV RMS).
A separate white ensemble checks the autocorrelation at three lags.
In both Norton and Thevenin form the solver reproduces the sum of the
analytic sinusoidal responses, including the initial exponential, within
0.06 nV on the seven measured samples at `6a2011e`.

The optional check drives the [symmetric comparator](../unfamiliar/02_strongarm_kickback/strongarm_sym.cir)
with +100 µV ideal differential input and two independent 0–10 GHz
thermal current sources across its input resistors. It swaps both bias and
noise paths to test symmetry. Reducing the maximum step from 1 ps to
250 fs and tightening both tolerances tenfold preserved each decision.

| Seeds | Input at 90 ps (µV) | V(outn) − V(outp) at 450 ps (mV) |
|---|---:|---:|
| 0, 1 | +108.72 | +799.96 |
| 2, 3 | −1077.38 | −799.97 |
| 8, 9 | +154.65 | −799.97 |

These are three reproducible paths with a synthetic device model. They
cannot estimate a bit error rate or establish a silicon noise floor.
