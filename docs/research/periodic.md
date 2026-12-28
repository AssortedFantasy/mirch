# Periodic circuits and RF conversion

Can a periodic solver recover a 10 µV spur beside a millivolt signal faster than a settled transient? Score complex peak phasors with `v(t) = Re{V exp(jωt)}` and a shared time origin. A magnitude check would miss a reversed phase or probe.

Try [time-domain shooting](../shooting.md) for driven and autonomous
orbits, signed conversion gains and resistor noise folding. Its checks
include a very slow RC and two switching converters.

## Expose false settling

Drive a series 1 µH, 100 pF, 10 Ω circuit from an ideal 1 V peak cosine. Ground the resistor's return and measure its top node. For `ω₀ = 10⁸ rad/s`, impedance division predicts unit gain at ω₀ and `1/(1 + 15j)` at 2ω₀. Require complex gain error below 0.0001.

Lower R to 10 mΩ and start with zero stored energy. The natural response envelope decays as `exp(−Rt/(2L))`. After 1,000 resonant cycles about 73% remains, although consecutive cycles differ little. Require agreement with the analytic gain even when a cycle difference test declares convergence.

## Recover a mixer spur

Multiply a 101 MHz, 10 mV peak cosine at +30° by a unit cosine at 100 MHz and −60°. Drive an unloaded RC low-pass filter from this ideal product voltage. Use 1 kΩ and `C = 1/(2π × 10⁹) F`. Measure the grounded capacitor's voltage. The 1 MHz difference tone starts at +90° before filtering. Its expected output is `(2.5 + 2.5j) mV`.

Replace the unit cosine with `tanh(16 cos θ)`, where θ includes the original oscillator phase. Independently integrate its cosine coefficients over one turn, multiply by the input tone and filter each product by `1/(1 + j f/1 MHz)`. Midpoint quadrature at 16,384 and 65,536 points gives the same rounded predictions.

| Output | Complex peak voltage | Proposed absolute error |
|---|---|---|
| 1 MHz | (3.17797 + 3.17797j) mV | 1 µV |
| 199 MHz from the third harmonic | (−5.2093 − 9.1284j) µV | 0.1 µV |

## Compare solution paths

Project a settled transient over complete 1 µs periods. Refine internal steps and output sampling separately. Compare [Xyce harmonic balance](https://xyce.sandia.gov/files/xyce/Xyce_Users_Guide_7.7.pdf#page=110), increasing harmonics and nonlinear sampling independently, against [shooting](https://designers-guide.org/analysis/rf-sim.pdf#page=7), which seeks a state that returns after one period. Include startup, retries and extraction in [timed runs](../experiments.md). Move the input to 100.01 MHz to test a 100-fold longer common period. Recompute references before scoring.

Advance to transistor switching mixers. Perturb the load and compare alternate cycles with a fresh transient to detect a missed subharmonic. Preserve access to the periodic state and time-varying derivatives for future [noise analysis](https://kenkundert.com/docs/jssc99.pdf#page=7). Deterministic spurs alone cannot validate a noise floor.
