# Quecto V3 circuit replays

The next campaign is the [consolidated replay](../consolidated/README.md).

All eight reports reproduced on `8e1d370`. Seven requests now succeed.
The eighth exposed a wrong answer in a successful solve. Its original
harmonic-balance run now returns `E_HB_ORDER`. The same device model
gives a repeatable result in two time-domain analyses.

Run the [checks](replay.py) with a [BSIM4 build](../../docs/models.md).
Cases 01 and 02 use the same file because the supplied decks were identical.
The other filenames also preserve the original reports. No PDK is required.

```sh
python3 tests/quecto/replay.py out/mirch-models --jobs 4
python3 tests/quecto/replay.py out/mirch --case 1 --case 2 --case 3 --case 5 --case 6 --case 7
```

## Why the slow differential pair deserved a closer look

Case 08 timed two successful HB runs without requesting a measurement.
Adding `.measure v v(d1) mag k=1` exposed a discrepancy on the 150 mV
drive with `igcmod=1`.

| Method | Drain fundamental, peak |
|---|---:|
| Previous HB, 15 harmonics | 0.499588 V |
| Previous HB, 63 harmonics | 0.499688 V |
| Mirch transient Fourier integral | 1.593766 V |
| Mirch shooting, integrated over the closed orbit | 1.593766 V |
| ngspice 42 Gear and trapezoidal, 200-point Fourier grid | 1.59365 V |

The ideal gate sources prescribe a voltage. A sharp gate-current pulse
still enters the transistor's other terminals, where the voltage can
move. The truncated HB solution retains only 2.69% of the sampled
mean-square gate current at order 15 and 8.25% at order 63. Finer
quadrature alone cannot supply the missing harmonics. The [RF check](../../docs/history/rf.md#can-a-resolved-current-pulse-still-give-the-wrong-gain)
is a conservative warning based on combined current at the gate node.
It cannot distinguish every branch or measure error in the fundamental.

To reproduce the time-domain result, retain the circuit and model,
replace the two TONE waveforms by `sin(0.6 0.15 1g 0 0 90)` and
`sin(0.6 0.15 1g 0 0 270)`, then replace the HB analysis with

```spice
.tran 0.1p 8n
.four 1g 9 v(d1)
```

The replay also closes a 1 ns driven orbit after 6 ns of warmup and
integrates the complex fundamental on the accepted, nonuniform grid.
The 10 mV drive, fixed terminal voltages, disabled gate conduction and
explicit `pigcd=1` are **separate controls**. Changing the partition
changes the physical model. No such edit is made during a solve.

## Other observations

| Case | Result and independent check |
|---|---|
| 01–02 | The [astable](../bdf/README.md) used a million steps by 97.7 µs. BDF now reaches 200 µs in 4,485 steps. The periodic solve takes 56,121 steps and gives 32.476588 µs, 4.970531 V peak-to-peak. Refined ngspice Gear gives 32.476584 µs. Explicit SDIRK2 also passes at default tolerance, but hits the limit at 100× refinement. |
| 03, 07 | A 10 kΩ resistor at 398.15 K driving 1 pF gives 2.198735 × 10⁻¹⁶ V²/Hz at 100 kHz, as predicted by the [filtered Johnson spectrum](../tempco/check.py). The fixed divider stays at 2.5 V at −40, 27 and 125 °C. |
| 04 | With the body network enabled the 10 MHz output at IFp is (929.963 + j1448.689) µV peak. IFn has opposite sign. The two-tone transform stores 338,688 complex entries for the final sample buffers instead of 16,515,072. The original storage limits still apply. Changing the LO order from five to seven at RF order two moves IFp by 1.33 µV. |
| 05 | The [diplexer](../channel_fit/README.md) needs a common denominator of order 15. Order 14 fits training within 0.005 but violates passivity. The order-15 result has a withheld error of 4.03 × 10⁻¹³. At 601 new frequencies the emitted circuit agrees with an independent chain calculation within 2.23 × 10⁻¹³. DC is extrapolated. |
| 06 | Both the input and [emitted deck](../../tools/import_spice/README.md) give −4.319001 V at 17 µs. With time in µs and ω = 0.2π, the secondary voltage transform is 90ωs / ((s² + ω²)(10 + 14s + 4.76s² + 0.76s³)). Its inverse gives −4.318991 V. |
