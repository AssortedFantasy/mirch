# Can I attach a second 75 Ω receiver?

A 1.4 V source with 75 Ω series resistance drives a common-ground RC pad.
One 75 Ω receiver reads 200 mV DC. Can a second identical receiver be
connected in parallel while keeping at least **160 mV**? Assume we know
the complex input reflection S11 and forward transmission S21 perfectly
at every frequency, including the DC limit.

**For the sweeps below, the compatible range is 127.27 to 170.73 mV.**
Even measuring reverse transmission S12 leaves it unchanged. If possible,
measure the output reflection S22. Otherwise, try measuring noise without
disturbing the first receiver. The [replay](calibration.py) checks both
approaches with synthetic data.

```sh
python3 bench/ports/calibration.py --show
```

## Three indistinguishable forward sweeps

Use a π pad. Each triple lists input to ground, input to output, then
output to ground. Put each capacitor in parallel with its resistor.
The last columns are [Mirch](../../docs/ports.md) results at `cbc5735`.
Noise is output voltage density with just one receiver at 300 K.

| Pad | Resistance (Ω) | Capacitance (pF) | Noise at f₀ (nV/√Hz) | Noise at 2f₀ (nV/√Hz) | Two receivers (mV) |
|---|---|---|---:|---:|---:|
| A | 50, 37.5, 75 | 100, 0, 0 | 0.62666 | 0.61445 | 151.351 |
| B | 150, 18.75, 25 | 100, 0, 0 | 0.48722 | 0.47141 | 167.164 |
| C | 50, 37.5, 75 | 50, 100, 100 | 0.57496 | 0.47141 | 151.351 |

Set f₀ = 1/(2π · 75 Ω · 100 pF) ≈ 21.221 MHz and x = f/f₀.
In units of 1/(75 Ω), take branch admittances
`(5/2 + jx − b/2, b, b − 1)` where b = g + jkx, 1 ≤ g ≤ 5 and 0 ≤ k ≤ 2.
Pads A, B and C use (g,k) = (2,0), (4,0) and (2,1).

One receiver adds 1 to the last admittance. The output is then half the
input and the loaded input admittance is 5/2 + jx. With 75 Ω references
the two port balances give

```text
H = S21 = S12 = 1/(7/2 + jx)
S11 = 2H − 1
S22 = 1/b + H/2 − 1.
```

At DC, any common-ground network of positive resistors and open capacitors
reduces to a π. Eliminating each internal node adds nonnegative conductances
between its neighbors. The measured half ratio forces the output shunt
to be g − 1 for link conductance g. The measured input admittance forces
the input shunt to be (5 − g)/2. Both must be nonnegative, proving the
stated range for g. A second load makes the output/input ratio g/(2g + 1).
Including the source resistance gives **2.8g/(15g + 7) V**, increasing in g.
Both extremes are attainable by omitting one shunt resistor. The screen
passes exactly when g ≥ 2.8, equivalently S22(0) ≤ −1/2. For the stated
π family, even one complex S22 at positive frequency recovers g as
Re[1/(1 + S22 − H/2)].

## If the output cannot be driven backwards

Assume every resistor, including the source and receiver resistances, has
independent [Johnson noise](../noise/README.md) at T = 300 K. With the
source zeroed, the impedance seen at the loaded output is
37.5 Ω · (1 + S22). Divide the one-sided voltage noise power density
by 4k_B T · 37.5 Ω to get P = 1 + Re S22. For this π family,

```text
z(x) = 1/(P − Re H/2) = g + k²x²/g
g = (4z(1) − z(2))/3.
```

At 2f₀, Re(1/b) is exactly 1/4 for both B and C. **One noise reading
cannot always decide this screen.** At any x > 0 a passing pad
with g = 2.8 and k = 0 has the same z as a failing one with g just below
2.8 and k = √(g(2.8 − g))/x. Choosing g close enough keeps k ≤ 2.

Allow independent ±1% errors around the two reported power densities.
To bound g below, use the higher first power and lower second power.
Reverse those choices for an upper bound and intersect with [1,5].
The replay predicts 166.72–167.60 mV for B and 150.42–152.24 mV for C.
A control at g = 2.8 spans 159.33–160.64 mV and stays unresolved.

The replay checks four frequencies against the identities, then compares
the two-reading prediction with a separately wired DC solve. The noise
inversion assumes the stated π admittances and exact forward data. Extra
poles, amplifier noise, unequal temperatures or probe loading can defeat
it. The [hidden detector experiment](../../lab/observability/README.md)
instead uses two load changes when the output voltage is inaccessible.
