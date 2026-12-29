# Can an RC filter increase mixer noise?

A 500 Ω load and a saturated level-1 MOSFET give an exact check of
[periodic noise](../../docs/shooting.md). Drive the gate at 1 MHz and
multiply the drain voltage by an antiphase local oscillator. Look at
the MOS flicker contribution at 999,999 Hz. Adding a 1.2 MHz drain
pole increases this contribution from 5.39605 × 10⁻²⁰ to
9.22132 × 10⁻¹⁴ V²/Hz. The filter spoils a cancellation.

```sh
make -sj4
python3 bench/pss/flicker.py --mirch out/mirch --json
```

The [driver](flicker.py) generates ten decks. The MOS remains saturated.
Its minimum drain voltage is 2.36 V and the overdrive never exceeds 1.6 V.
Set θ = 2πf₀t. In this model the signed flicker amplitude scales with
gₘ = 1 mS × (1 + 0.6 sin θ). With no load capacitor the second multiplier
gives (1 + 0.6 sin θ)(1 − 0.6 sin θ) = 0.82 + 0.18 cos 2θ.
The first harmonic vanishes. A sum of independent powers for the two
conversion paths would miss this.

For a finite pole, write a and b for the Fourier coefficients of the two
multipliers, each supported on −1, 0 and 1. An input component at f + kf₀
can reach f by shifting by h and then by −k − h. Its complex gain is
proportional to

```text
Σ_h a[h] H(f + (k+h) f₀) b[−k−h] / |f + k f₀|^(AF/2)
H(ν) = 1 / (1 + jν / fpole)
```

Keep the signed intermediate frequency in H. Sum squared magnitudes over
independent k only after the complex sum. The driver checks both the power
and signed amplitudes, varies K from 0 to 3, and repeats a case with 128
series resistors to exercise the matrix-free solve.

On the driven-noise implementation at `327b0bf`, all ten powers were
within 1 ppm of the finite sum. In the 1 GHz case, a band only 1 Hz
from DC gets a factor of 10⁹ in amplitude relative to the carrier. The
initial 1,388-step orbit without the refinement check overpredicted
the flicker contribution by a factor of 335. Reclosing on 5,552 steps
gave 1.70350000332 × 10⁻³⁰ V²/Hz within 10⁻¹¹ relative error. That tiny
component lies below the thermal floor. The test allows 10 ppm power
error and a per-band complex error of 10 ppm of the vector norm,
relaxed to 0.1% for the 1 GHz null.

These predictions use a specified modulation law. The static PSD of
a physical transistor alone cannot determine its modulation phase.
Repeat a noise decision under finer time grids and wider folding bands.

## A transistor that changes bias through the cycle

[The compact check](frozen.py) uses a separate path to the Fourier
coefficients. Clamp all four transistor terminals, vary gate bias from
0.55 to 1.05 V with a 1 MHz sine and read the drain supply current
through a 1 kΩ transresistance. Compare periodic noise at 100 kHz
against 64 stationary noise sweeps at uniformly spaced phases. Take
the signed square root of each source power and compute its discrete
Fourier coefficient at the required harmonic. All active paths to
the observed terminal in these clamped examples have real gain.

```sh
python3 bench/pss/frozen.py --mirch out/mirch --json
python3 bench/pss/frozen.py --mirch out/mirch --osdi out/models/bsimcmg.osdi --json
```

The first command requires [BSIM4](../../docs/models.md) and covers
TNOIMOD 0 and 2. The second adds CMG 111. Swap drain and source pins
in all three circuits. White channel current reverses direction in
the reported transfer. Flicker follows the applied bias instead.
The largest complex discrepancy was 0.027 ppm of the source vector
norm over six cases. Both paths use the same static spectra. This
checks propagation under the explicit frozen-noise assumption and
cannot establish whether that assumption is physical.

Swapping pins differs from reversing drain bias during an orbit.
Add `--drain-reversal` to either command to drive the drain with a
100 mV sine at constant 0.8 V gate bias. This uses a 1 Ω sensing gain
and 256 midpoint samples to resolve the change of active drain. For
both pin orders, the largest complex error was 38 ppm of the source
vector norm. The reversal check allows 100 ppm, compared with 10 ppm
for smooth gate modulation.

[This short deck](reversal.cir) keeps the gate at 0.8 V and sweeps the
drain from −100 to +100 mV. Its ideal dependent source reads current
without loading the circuit.

```sh
out/mirch pss bench/pss/reversal.cir --period 1u --probe out
out/mirch bench/pss/reversal.cir --json
```

The original replay stopped near 0.5 µs with `E_TIME_RESOLUTION`
before noise evaluation. Reducing the sensing gain from 1 kΩ to 1 Ω
let the same orbit close. With the [SDIRK2 reversal check](../../tests/transient/README.md#measuring-current-through-a-channel-reversal),
the 1 kΩ replay now closes in two shooting iterations. The mean current
of 4.405120 µA gives 4.405120 mV at the meter. This test covers the
orbit and the independent voltage and current readings. Use the
separate folding checks above for the noise calculation.
