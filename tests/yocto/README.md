# Yocto V1–V7 circuit checks

[V8](v8.md) covers the next 24 reports and two additional cases.

The external archive for `9b484b9` has 57 reports. Several exercise the
same circuit through different analyses. Of the 139 commands marked
`expect_ok` or `expect_fail`, 52 controls ran on both builds and
**74 of the 87 failures completed** on `b5ca609`. Those counts use
the same circuit arguments on both builds and a 32 s process limit.
The BSIM4 flyback took 9.1 s here, over the archive's 8 s cutoff.
Timing loops and the separate numerical comparisons are outside that
count. A successful exit by itself says little about accuracy.

The regression tests use smaller circuits, analytic checks and nearby
controls. Run from the root with the [model build](../../docs/models.md).
The first command builds and exercises the offline core separately.

```sh
tools/ci.sh
python3 tests/bdf_quality/check.py out/mirch-models --compact
python3 tests/transient/compact_feedback.py out/mirch-models
python3 tests/pss/driven.py out/mirch-models --bsim4
python3 tests/rf/gate_mixer.py out/mirch-models
python3 tests/consolidated/channels.py out/mirch-models --jobs 1
```

## Measurements that can look convincing

| Report | What to check |
|---|---|
| 22, 24 | [Harmonic balance](../rf/README.md). The Class-F amplifier's fundamental at order 193 was 1.664683 V against 1.664675 V from a refined transient. Orders 11, 21 and 31 now flag missing current harmonics. Order 15 still stalls. The 1×1 mixer resolves the switching integral but retains only 38.19% of mean-square channel current. At 17×3 it gives 23.981 mV against 23.985 mV in transient. The truncation check cannot certify the voltage error. |
| 37 | [Shared junctions](../../models/bsim4/README.md). Four parallel devices expose more sidewall than four shared fingers. The 0.275° phase difference is expected. Matching explicit geometry removes it. |
| 41 | [Current extrema at reversal](../../docs/history/bdf.md#a-measured-source-current-can-jump-at-channel-reversal). Trap reports 160.953 µA peak bus contention against 160.952 µA from a 20 fs BDF run. Keep both limits of the charge-preserving transition. |
| 42, 43 | [Derivative feedback](../behavior/README.md#derivative-feedback-and-a-finite-time-fold). At 1 s BDF gives 0.0820346 V against 0.0820566 V independently, previously 0.04287 V. With load feedback, the equation becomes singular near 0.509355 s. Both reported methods now reach that neighborhood and fail Newton. There is no continuous trajectory through 3 s in this formulation. |
| 06, 27 | [Sampling feedback](../transient/README.md) and [unforced controllers](../bdf/README.md). The modulator saturates at +0.5 V from the small-signal equilibrium. A different initial branch selects −0.5 V. The undisturbed buck holds 4.950795 V with or without the RC filter. Use an explicit perturbation to test departure from an unstable equilibrium. |

## Coverage and remaining limits

| Reports | Result and next check |
|---|---|
| 01–03, 09–10 | [Differentiator and mutual flux](../corner/README.md), [adjoints](../../bench/gradients/README.md). Check startup sign as well as amplitude. The coupled output changes by 1.000120 V per unit coupling against 1.000125 predicted. Repeated extrema can make a peak-to-peak derivative ambiguous. |
| 04–05, 19, 29, 39 | [Winding and gate drives](../bdf/README.md). Auto completes the SEPIC, Ćuk, push-pull, flyback and boost runs. MOS1 flyback still exhausts the trap budget. A slow output average can conceal fast switch-node phase error. |
| 07–08, 26 | [Driven shooting](../../docs/shooting.md). Inverter, transformer bridge and four-stage multiplier means agree with long Gear runs within 40 µV. The bridge still takes about 739k steps. Separate explicit SDIRK2 on the multiplier exceeds one million. |
| 11–13, 20, 32–33 | [Channel fits](../channel_fit/README.md). Check stability and coherent gain as well as unseen frequencies. The maximum complex S error on 1,015 extra frequencies for 11–13 was 1.42 × 10⁻⁸. Both skin-effect lines fit without fixture removal. The requested delays in 12 and 20 advance immediate reflections and remain rejected. Large realizations can be slow in transient. |
| 14–15, 21, 23, 38, 54–57 | [Method selection](../bdf/README.md#automatic-selection). Gilbert mixer, Schmitt oscillator, behavioral loops and declined memory shortcuts benefit from BDF. Test growing perturbations too. Explicit SDIRK2 stays expensive on the BJT mixer and fails on the released MOS pair in 55. |
| 16, 30–31 | [Small-signal balance](../ac/README.md). Prove equal phasors before cancelling currents. The three-pole VCCS loop gives DC return ratio 10 with negative feedback. Near-zero common-mode response need not have a meaningful phase. |
| 17–18, 40 | [Gate overdrive](../switch/README.md) and [rectifier ringing](../../docs/history/bdf.md#when-fifth-order-extrapolation-loses-to-a-quadratic). Explicit SDIRK2 still stalls at the buck threshold. With zero junction capacitance the LLC gives 43.100106 V on auto and 43.100048 V on BDF. Both report subnormal rows and worst backward error 1. The 50 pF variant exhausts the BDF budget. |
| 25, 44 | [Trap history](../../docs/history/bdf.md#trapezoidal-history-in-feedback-loops). Check oscillator phase and ADC output against independent integration after removing the alternating error. |
| 28, 46, 53 | [PWM](../bdf/README.md), [PLL](../behavior/README.md) and [three-phase commutation](../switch/README.md). Auto completes all three. Forced BDF lacks event location for 46 and 53. The latter reports 58 underflow rows and worst backward error 1 despite sub-µV RMS agreement on refinement. |
| 34 | [Matched source](../line/README.md). Both waves remain observable under explicit SDIRK2. A 10 fs delay now takes 111 steps over 10 ns. |
| 35–36, 47–48 | [Native expressions](../../docs/native.md), [comparison choices](../../bench/decision/README.md), [Touchstone](../../docs/ports.md) and [ground ports](../../tools/import_spice/README.md). A missing alternative is a usage error. Pair wrapping is an extension. Two samples still do not suffice to fit a channel. Imported ground formals must resolve to ground at every call. |
| 45, 50, 52 | [Switched networks](../switch/README.md). The floating plate settles at 0.19995929 V. The nominal zero-gap bridge has 20 ns between actual thresholds. The shunted solar converter averaged 29.498197 V. |
| 49, 51 | [Bias and initial conditions](../dc/README.md). Check the open emitter against the inverse diode law. The converter with specified initial energy gives 5.886354 V, a different experiment from DC startup. |
