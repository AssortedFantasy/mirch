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
folded bands. At `64fc58c` the nine cases agreed within 1 ppm of the
analytic predictions, normalizing complex errors by each contributor's
vector norm. The tolerance is 100 ppm. This tests the small-signal
projection for a prescribed noise law. It says nothing about the
physical flicker strength of a particular process.
