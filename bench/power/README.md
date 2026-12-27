# Which damping resistor belongs on the board?

A 100 mA sinusoidal disturbance enters a supply rail. We want to hold the
ripple amplitude below **50 mV from 10 to 300 MHz**, with a stricter
**30 mV at 300 MHz**. The board already has a 47 nF capacitor behind
1 nH of loop inductance. A local footprint takes a 4.7 nF capacitor in
series with a damping resistor. Choose from 100, 120, 150, 180, 220, 270
and 330 mΩ. Allow ±20% each on the package inductance and local capacitance,
and ±5% on the damping resistor. Other values are fixed.

The [two experiments](../../examples/power/bypass.mi) share a package,
a bulk capacitor and a current source. Compare the bare footprint with
a local capacitor alone, then add 100 mΩ of damping.

```sh
out/mirch run examples/power/bypass.mi --experiment bare tone=300MHz
out/mirch run examples/power/bypass.mi --experiment fitted damping=0mOhm tone=91MHz
out/mirch run examples/power/bypass.mi --experiment fitted damping=100mOhm tone=100MHz
out/mirch run examples/power/bypass.mi --experiment fitted damping=100mOhm tone=91MHz
```

This is a lumped small-signal design exercise. Each sinusoid is tested
separately. A broadband current spectrum, regulator dynamics, layout
coupling and vendor component models would need their own analysis.

## Why the quick sweep picks a bad part

The unpopulated board reaches 83.56 mV at 300 MHz. Fitting the capacitor
with no added resistor brings it down there, but the rail now rings at a
lower frequency. The bypass branch is capacitive while the feed and bulk
paths are inductive. Their reactive currents partly cancel. Near this
antiresonance the rail looks like a high impedance and the same disturbance
produces 276.59 mV at 91 MHz.

With 100 mΩ added, a nominal logarithmic sweep at ten points per decade
plus the endpoint reports at most 48.77 mV. The largest sample occurs at
100 MHz. Ask for just **91 MHz** and the answer jumps to **57.33 mV**.

**Fit 220 mΩ** for the stated model. It is the only listed part that passes
both requirements. Test a weak bypass corner and inspect the actual
resistance. With a 5% low resistor the 10 mΩ capacitor loss brings the
total to 219 mΩ.

```sh
out/mirch inspect examples/power/bypass.mi series --experiment fitted damping=220mOhm ratio=.95
out/mirch run examples/power/bypass.mi --experiment fitted \
    damping=220mOhm ratio=.95 package_L=960pH bypass_C=3.76nF tone=99MHz
python3 bench/power/check.py --show
```

| Series part | One allowed combination that rules it out | Ripple | Limit |
|---|---|---:|---:|
| 100 mΩ | 99 MHz, 960 pH, 3.76 nF, −5% | 82.54 mV | 50 mV |
| 120 mΩ | same | 72.35 mV | 50 mV |
| 150 mΩ | same | 61.84 mV | 50 mV |
| 180 mΩ | same | 54.75 mV | 50 mV |
| 270 mΩ | 300 MHz, 960 pH, 5.64 nF, +5% | 30.24 mV | 30 mV |
| 330 mΩ | same | 33.30 mV | 30 mV |

## Why trust the space between samples?

For the 220 mΩ part the [independent bound](bounds.py) covers the
entire band and tolerance box. It puts ripple at or below **48.5 mV**
throughout, and **28 mV** at the high endpoint. The proof uses exact
rational arithmetic. Angular frequency in Mrad/s lies inside [62, 1885],
and 300 MHz lies inside [1884, 1885]. These slightly expanded intervals
avoid rounding π.

Each parallel branch has impedance R + jX. Its reactance X increases with
frequency, inductance and capacitance, so the endpoints bound X. Over the
resulting rectangle, bound real and imaginary admittance separately.

- Real admittance R/(R²+X²) is largest at the smallest |X|.
  For fixed X, also check R = |X| if it lies inside the allowed range.
- Imaginary admittance −X/(R²+X²) varies monotonically with R for fixed X.
  At each endpoint of R also check X = ±R if in range.

Sum these intervals over the three branches. Distance from the origin
to the nearest and farthest points of the resulting rectangle bounds
the magnitude of total admittance. Compare squared distances to avoid
rounding a square root. If the upper impedance bound exceeds the budget,
bisect the box along its largest relative width. Both halves must pass.
A search limit leaves the result unresolved.

The [checker](check.py) uses Mirch's stream interface to replay each
accepted box center, the misleading coarse sweep and each failure case.
It checks magnitude, real and imaginary voltage against direct complex
division at every point. It also restores the 91 MHz case after all edits.
The enclosure establishes the ideal circuit result across the continuum.
The Mirch checks exercise the generated points only.
