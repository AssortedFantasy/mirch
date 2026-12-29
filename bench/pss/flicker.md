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

On the driven-noise implementation at `4e43c13`, all ten powers were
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
