# Quetta V2 circuit replays

All 23 reports from the external Quetta V2 campaign reproduced on
`e749ae1`. The filenames preserve the original diagnoses. Some of those
diagnoses failed an independent check. On the updated build 14 circuits
solve, five channels fit and four requests return diagnostics.
The next campaign is [Ronna V3](../ronna/README.md).

Use a [model build](../../docs/models.md) for the BSIM4 cases and the
[public ASAP7 process](../../docs/pdk.md) for 11. Without `--asap7` the
[runner](replay.py) skips 11. No model library is copied into the repo.

```sh
python3 tests/quetta/replay.py out/mirch-models --asap7 out/process/asap7-corners --jobs 5
python3 tests/quetta/replay.py out/mirch --case 3 --case 5 --case 22
uv run --no-project --with mpmath tests/quetta/switched.py
```

The full campaign is opt-in. The runner checks the reported requests
at their original step limits. Some cases also run other methods or an
explicitly edited control. Wall times include those controls.

## Electrical checks

| Cases | What distinguishes a correct answer |
|---|---|
| 01–02 | Substitute both voltages back into the two [coupled equations](../behavior/README.md#coupled-feedback). The symmetric solution has x = y = −90 mV. |
| 03 | Two differentiators give a sine of opposite sign and amplitude (0.2π)² V. The three methods agree within 5 µV of that amplitude. See [behavioral dynamics](../../docs/native.md). |
| 04–05 | [Piecewise integration](switched.py) gives 0.647235770 V at 58 µs and 0.209421336 A RMS over 20–60 µs. |
| 06–08, 20–21 | Check the output with the requested time and load, then refine the fast waveform separately. See below. |
| 11 | The ASAP7 quadrature oscillator closes in 1.2465474 ns. At the 0.7 V rising crossing the other tank sits at 0.33414 V. Either tank gives the same period within 0.02 fs. |
| 13–15, 22–23 | Fit and withheld complex S errors, certified gain, disclosed scaling and the DC resistance of the lossy bus. |
| 16 | A cosine tone gives a derivative phasor of +j0.628318531 V. |
| 17 | Harmonic 1 has magnitude 0.748083239 V at order 7. Order 15 gives 0.748083095 V. A 100 ps transient with a cosine-phase sine gives 0.748083091 V over its sixth cycle. The waveform peak is about 0.81946 V. |
| 19 | At the start of the divider's 1 ns cycle the two nodes must be on opposite sides of 1.8 V, near 2.16900 and 1.32370 V. Both means must return to 1.8 V by inductor volt-second balance. |

In 04 and 05 ideal switches interrupt the only low-resistance paths for
winding current. The model predicts −525 kV at the buck switch and
+518 kV across the inverter output during dead time. These peaks follow
from the 1 MΩ off resistance. The decks omit breakdown and parasitic
clamps. The averaged output alone hides these excursions. The
[switch checks](../switch/README.md#floating-buses) also test both
reference currents. Changing the 10 MΩ references to 1 or 100 MΩ,
the 0.1 Ω on resistance to 0.05 or 0.2 Ω, and both tolerances by a
factor of ten gave 108 completed runs across the three methods.

### Converter startup and ringing

| Case | Default steps | Measurement | Cross-check |
|---|---:|---|---|
| 06 | 967,816 | 1.292972 V at 58 µs | 1.292972 V with 20× tighter tolerances |
| 07 | 978,812 | 11.295951 V at 95 µs | 11.295940 V at 100×, 11.29500 V in ngspice |
| 08 | 297,977 | 18.307466 V at 290 µs | 18.307473 V trap, 18.307466 V SDIRK2, 18.30747 V ngspice Gear |
| 20 | 569,156 | 12.089935 V at 145 µs | 12.089936 V at 100× |
| 21 | 611,182 | 10.684407 V at 145 µs | 10.684618 V at 20× and 10.684897 V at 100× |

These are startup samples. In 07 the controller stays clamped at 0.75 V.
Changing the reference to 8 V releases it. See the [PWM control](../../docs/history/bdf.md#continuous-pwm-controllers),
[junction curvature](../../docs/history/bdf.md#floating-mos-gates-and-nonlinear-ringing)
and [six-winding comparison](../../docs/history/bdf.md#a-sinusoidal-transformer-can-ring-between-commutations).
The MOS converters close with auto and BDF. Explicit trap and SDIRK2
still fail on those four decks. Refinement runs allow more steps.
At 100× tighter tolerances, case 06 stalled on the second gate ramp
at 5.004461 µs. Rounding the difference of terminal voltages before
subtracting the junction drop changed the Newton correction by more
than its current allowance. For a stalled iteration Mirch now forms
the contact voltage in two words and rechecks the original residual.
The refined run took 1,865,619 steps and gave 1.292971732 V.

The late secondary phase in 21 remains uncertain. At 20× tighter
tolerances, moving the two 5 µs gate delays by −1, 0 and +1 ps gave
56.55, 66.89 and 65.69 V at `sa` at 149.9 µs. The output changed by
about 1.2 mV. Check convergence for the actual node and time of interest.

Run `python3 tests/quetta/ringing.py out/mirch-models --jobs 4` for an
[off-grid comparison](ringing.py) with 155 sampled voltages per circuit
and a 20× tolerance refinement. In 21 the output differed by 211 µV
while the worst sampled difference at `sa` was 42.36 V at 143.2316 µs.
In 07 those differences were 10.8 µV and 0.975 V. Refinement measures
sensitivity, with no guarantee that the finer trajectory is exact.
Using the smooth full-order projected error scale on more states
saved 18% of steps in 06 but moved `p1` at 14.4 µs from 13.204 V
to 13.265 V, farther from the refined 13.188 V. We kept the original
projected error test for these converters.

Step headroom also matters. With `tran.maxsteps=3000000`, vary one
of the following at a time on the original deck.

| Case | Overrides, tried separately | Above one million |
|---|---|---|
| 06 | `Rload.r` 4 or 6, `K1.k` .96/.97/.985/.99, `Vbus.dc` 46 or 50, `Lp.l` 80u or 120u | .985, .99 and 80u |
| 07 | `Rload.r` 8 or 12, `K1.k` .95/.96/.98/.99, `Vref.dc` 8/10/11/13, `Lp.l` 80u or 120u | .98 and .99 |

All 22 finished with the raised limit. At `K1.k=.99`, 07 used 1,823,733
steps. The default stays at one million.

### Channel fits

The channel commands regenerate Touchstone data in a temporary directory
and allow DC extrapolation. Three fits (13, 15, 23) reduced gain by
1.49 × 10⁻⁸ and then passed the full passivity check. At 317 additional
frequencies the largest S errors in 13, 14 and 22 were 1.49 × 10⁻⁸,
3.68 × 10⁻¹⁴ and 2.69 × 10⁻¹⁵. These compare a fit with the original
Mirch circuit. They cannot establish the DC termination of an unknown
device. In particular, imposing exact open DC on 15 disables the
contraction and the current fit fails certification. See the [channel
experiments](../channel_fit/README.md) and [DC policy](../../docs/ports.md#if-the-vna-starts-above-dc).

## Four refusals

* **09 and 10.** The mixer stalls with `E_HB_NEWTON`. The amplifier
  returns `E_HB_ORDER`. Its order-11 iterate gave 28.69 mV against
  68.99 mV in transient. [Restamping the projected voltages](../../docs/history/rf.md#does-a-concentrated-transient-spectrum-justify-a-small-voltage-basis)
  raises the amplifier's gate imbalance from 0.013 µA to 684 µA.
  Neither circuit has a validated HB answer at the requested orders.
  The runner checks successful controls with a different gate-current
  partition (`pigcd=1`). It never applies that edit to the original solve.
* **12.** The BSIM4 circuit returns `E_PSS` with the age of the last
  crossing. A refined 140 ns transient stopped crossing at 19.65 ns.
  ngspice Gear and trap last crossed at 36.21 and 33.41 ns. The chosen
  kick shows no sustained oscillation in those runs. Other periodic
  branches remain possible. See [shooting](../../docs/shooting.md).
* **18.** The integral of a zero-mean signal is periodic for every
  additive constant. The [HB equations](../../docs/history/rf.md#behavioral-sources)
  now identify the free mean with `E_ANALYSIS`. Feedback from y into
  the integrator fixes it and gives magnitude 1/√(1+4π²) V.
