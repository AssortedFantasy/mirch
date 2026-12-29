# Which phase does a noise spectrum describe?

Two oscillators with the same noiseless circular orbit can have different
close-in spectral slopes. Even for one oscillator, the time of a voltage
crossing and its asymptotic phase can respond differently to a disturbance.

## A radius perturbation can change the frequency

```sh
make -sj4
python3 bench/pss/phase.py --mirch out/mirch --json
```

The [driver](phase.py) builds a Stuart–Landau oscillator with x and y
in volts, normalized to a unit radius. A controlled current cancels
the mean conductance of a film resistor from x to ground. Its thermal
and flicker currents remain. The deterministic dynamics in polar
coordinates, with ω = 10⁶ rad/s, are

```text
dr/dt = ω r (1 − r²)
dθ/dt = ω [1 + a (1 − r²)]
Φ = θ − a log r
```

Thus dΦ/dt = ω at every nonzero radius. On the unit circle the derivative
of Φ with respect to x is −sin θ − a cos θ. A current from x to ground
moves x at −I/C. The white phase-rate amplitude therefore contains
(sin θ + a cos θ)/C, supported at harmonics ±1. The signed flicker
modulation adds the factor cos θ/R, giving

```text
(sin θ + a cos θ) cos θ = [a + sin 2θ + a cos 2θ] / 2
```

Use the signed input band f + kf₀ to compute the current spectrum, then
integrate the phase rate at the positive offset f. For a = 0 the central
flicker band cancels. The two remaining bands see frequencies close to
2f₀, so this component of phase noise falls as 1/f² close to the carrier.
For a ≠ 0 the central term adds a 1/f³ contribution. This is one reason
that a device's flicker parameter alone cannot determine oscillator jitter.

| a | Flicker at 10 Hz (rad²/Hz) | Flicker at 100 Hz (rad²/Hz) |
|---:|---:|---:|
| 0 | 9.94718 × 10⁻¹¹ | 9.94718 × 10⁻¹³ |
| 0.75 | 3.56223 × 10⁻⁶ | 3.56363 × 10⁻⁹ |

The test compares each complex amplitude, including its phase at the
chosen rising crossing, the one-sided phase PSD and its half-power SSB
equivalent. It changes the crossing, sign of a, offsets and number of
folded bands. At `f4af8a3` the nine cases agreed within 1 ppm of the
analytic predictions, normalizing complex errors by each contributor's
vector norm. The tolerance is 100 ppm. This tests the small-signal
projection for a prescribed noise law. It says nothing about the
physical flicker strength of a particular process.

## A slow bias pole separates two timing predictions

[This oscillator](bias_phase.cir) has angular speed ω(1 + z), with x
and y on a unit circle, ω = 10⁶ rad/s and z the voltage on a 1 MΩ,
1 nF tuning node in units of 1 V. Bias fluctuations experience the
pole at 159.15 Hz. The asymptotic phase Φ = θ + ωτz includes the
*future* rotation from residual bias as it relaxes with τ = 1 ms.
A threshold crossing of x only senses rotation that already happened.

```sh
out/mirch pss bench/pss/bias_phase.cir --rise x 0 --warmup 18u --phase-noise Rz 1k 2
out/mirch pss bench/pss/bias_phase.cir --rise x 0 --warmup 18u --crossing-noise Rz 1k 2
python3 bench/pss/crossing.py --json
```

At 1 kHz offset, just 0.63% of the carrier, the first command gives
4.19877 × 10⁻¹⁰ rad²/Hz. The second gives 1.03729 × 10⁻¹¹ rad²/Hz.
A [separate BDF run](crossing.py) replaces thermal noise with a 1 mV
sine driving the resistor at 1 kHz. It measures θ from x and y, then
Φ from θ and z. Second differences half a tone period apart remove
the initial phase and steady rotation. The phase amplitudes were
0.02501545 and 0.15915494 rad respectively on `7764279`. Their
squared ratio of 40.478414 agrees with 1 + (2π × 1 kHz × τ)².

For the noise calculation each alias at ν = f + kf₀ has its own
s = j2πν. Rotation responds to a resistor voltage excitation as
(ω/s)/(1+sτ). Sample once per cycle and add independent alias powers
over the requested range. On the auxiliary tap x + ωτz at zero
threshold, direct feedthrough changes the gain to
(ω/s + ωτ)/(1+sτ) = ω/s. This recovers the central asymptotic
response while keeping the sampled aliases. Moving the tap threshold
to 0.5 V increases its direct sensitivity because the slope is smaller.

The driver checks three offsets, both phase definitions, both taps
and a shifted threshold against the analytic complex bands. Errors
were under 1 ppm, with a tolerance of 100 ppm. For a threshold just
10 µV below the peak the same grid gave 0.55% power error at 65 kHz
offset. Refine the time step and check the reported crossing slope
before interpreting jitter near a turning point.
