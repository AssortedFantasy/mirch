# A pulse on the quiet wire

Drive a 10 cm pair from a stiff source on A. Hold B at the return
voltage. Which sign of crosstalk will the far-end receiver on B see?

```sh
python3 tests/coupled/check.py out/mirch
```

Use the [example pair](../../docs/ports.md#couple-two-traces) with a
1.8 V ramp between 100 and 160 ps. Terminate each far pin with 60 Ω
to the common return and bridge them with 240 Ω. Measured relative to
that return, the two independent propagation coordinates are
`Ve = (Va + Vb)/2` and `Vo = (Va − Vb)/2`. Each gets a 0.9 V ramp.
With both winding dots at TX, the per-length parameters become

| Mode | L | C | R | G | Impedance | Flight |
|---|---:|---:|---:|---:|---:|---:|
| Even | 360 nH/m | 100 pF/m | 36 Ω/m | 10 mS/m | 60 Ω | 600 ps |
| Odd | 200 nH/m | 125 pF/m | 36 Ω/m | 22.5 mS/m | 40 Ω | 500 ps |

The even mode adds the mutual inductance to self L. The odd mode
subtracts it and adds twice the inter-wire admittance to each shunt.
Each mode satisfies R/L = G/C, so loss causes pure attenuation, with
no change of pulse shape. The bridge sees zero even-mode voltage and
looks like two 120 Ω resistors to virtual ground in the odd mode.
Both modes therefore see matched loads.

The receiver on B sees Ve − Vo. While only the odd mode has arrived,
expect −0.9 exp(−0.09) V. Once both have arrived expect
0.9 [exp(−0.06) − exp(−0.09)] V. In the [test](check.py) of the
split-delay model the corresponding samples at 698 and 890 ps were
−822.538 mV and +25.050 mV. The modal transform at each end returns
Ia = Ie + Io and Ib = Ie − Io. Terminal power is twice the sum of
modal powers, with the same scale at both ends.

The π ladder exposes a bandwidth trap. At a 320 MHz design limit and
0.005 absolute S tolerance, doubling from 8 to 16 sections cuts the
largest error in the 4×4 S matrix about fourfold on nine independent
frequencies. But the 60 ps ramp contains much higher frequencies.
At 590 ps, 10 ps before any signal could arrive, the same ladders
predict −133 and −97 mV. Even at 64 sections (1 GHz and 0.002),
BDF with a 4 ps step ceiling still gives about −24 mV and the 890 ps
sample is only +7 mV. The choice of spatial mesh and the transient
error budget require separate checks. These are schematic examples
with a common ideal return. They omit rail coupling, radiation and
measured conductor asymmetry.
