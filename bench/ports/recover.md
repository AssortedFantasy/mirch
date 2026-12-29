# Which receiver termination meets both deadlines?

A 1.2 V open-drain transmitter drives a three-section RC channel. Its
receiver has a diode-connected MOS clamp and a shunt resistor. At the
receiver, require a falling 290 mV crossing by 400 ps and a rising
crossing by 1,180 ps. A low resistance helps one edge and hurts the other.

| Load | Fall (ps) | Rise (ps) | Verdict |
|---:|---:|---:|---|
| 65 Ω | 265.55 | 1,293.06 | Late rise |
| 150 Ω | 343.85 | 1,135.97 | Pass |
| 500 Ω | 430.05 | 1,091.62 | Late fall |

Repeat with the core solver. The [driver](recover.py) writes the
synthetic Touchstone file and the original and fitted decks to a new
directory. Omit `--save` for a temporary directory.

```sh
python3 bench/ports/recover.py --save out/board
out/mirch run out/board/fit-150.cir
```

The file contains DC and 81 frequencies from 2 MHz to 20 GHz.
Multiply the chain matrices for each series resistor and shunt
admittance to predict all four complex S entries. At `4d8f6ce` the
[fit](../../docs/ports.md) rejected order two at 10⁻⁸ tolerance.
Order three passed. The **emitted subcircuit** differed from the chain
calculation by at most 5.1 × 10⁻¹⁶ in absolute complex S on 227 fresh
frequencies with both ports referenced to 50 Ω.

For the time-domain check, solve the two transistor load lines
algebraically, then use fixed-step RK4 on the three capacitor voltages
and supply charge. Start with the drain current off. Find the initial
receiver voltage by working back to the supply through each resistance.
At 0.125 ps steps the two Mirch models agreed with RK4 within 0.020 fs
on the crossings, 122 nV on a 25 ps voltage grid and 0.009 aC in signed
supply charge across the three loads. Halving the RK4 step from 0.25 ps
shifted crossings by up to 0.045 fs. The timing differences are below
that refinement scale. These are noiseless synthetic data and memoryless
Level 1 transistors. A third-order fit cannot in general recover an
unmeasured high-frequency pole, poor fixture calibration or a hidden delay.

## When does a quiet pin change polarity?

[Drive one wire](../line/coupled.py) of a lossless 75 mm pair with an
NMOS drain, hold the other input at zero and terminate both propagation
modes at the receiver. Use a 50 nH/m mutual inductance on 250 nH/m
conductors with 100 pF/m each to ground. Vary the capacitance *between*
the conductors. The opposite wire sees a positive pulse, a null and
then a negative pulse.

```sh
python3 bench/line/coupled.py
# Include the more expensive propagation-history replay.
python3 bench/line/coupled.py --split
```

Let D be the drain voltage, and e and o the even and odd flight times.
The even and odd modes see inductances L+M and L−M per metre and
capacitances C and C+2Cm. Match each conductor to ground with the even
impedance Ze and bridge the receivers with 2/(1/Zo − 1/Ze). Then
the drain sees admittance (1/Ze + 1/Zo)/2 and the quiet receiver sees
`[D(t−e) − D(t−o)]/2`. Its signed area over the full falling edge is
the drain drop times (e−o)/2.

| Cm (pF/m) | Exact area (V·ps) | 64-section π (V·ps) | π steps | Split delay steps |
|---:|---:|---:|---:|---:|
| 5 | 12.47497 | 12.47498 | 28,455 | 687,709 |
| 25 | 0 | < 10⁻¹² | 4,003 | 11,600 |
| 45 | −9.73421 | −9.73438 | 27,200 | 394,157 |

At `4d8f6ce` the largest voltage errors on either receiver at 20 ps
intervals were 0.382 mV for π and 0.113 µV with split delays. Unequal
delays make propagation histories expensive even with matched receivers.
After [retaining the proposed step](../../tests/line/README.md)
across clipped arrivals, a repeat on `d7f7b20` with endpoint corrections
restricted to line histories took **54,513, 11,560 and 42,915** split
steps respectively. The largest split voltage error was 0.135 µV.
A nonlinear [rounding failure](../../tests/line/README.md) first
appeared on this pair. An area check alone can miss waveform errors.

A separate **lossy four-port** adds two conductor poles and one dielectric
pole. Its reference propagates both physical voltages and currents by a
4×4 matrix exponential, independent of the modal decomposition. The
16-section π representation reached 0.0023941 worst absolute S error
across all 16 entries at 93 new frequencies from 3.1 to 999.3 MHz, below
the requested 0.003. No transient error bound follows from that grid.
