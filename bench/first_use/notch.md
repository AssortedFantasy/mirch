# The price of missing a notch

```sh
python3 bench/first_use/notch.py --show
```

The [experiment](notch.py) places a passive twin-T notch between
158.489 and 199.526 Hz on a 51-point logarithmic sweep over 1 Hz to
100 kHz. Every sampled input-referred noise spectrum is finite. The
continuous band integral diverges. The regression requires Mirch to retain
the output and each sampled spectrum, withhold the input RMS, and report
`possible_gain_null`.

| Passive network | Largest phase step | Earlier finite input RMS estimate | Suspect intervals out of 50, constant radius | Suspect intervals, projected |
| --- | ---: | ---: | ---: | ---: |
| One section | 173.376° | 8.349 µV | 2 | 1 |
| Two in series | 13.165° | 7.964 mV | 4 | 2 |

A warning for phase jumps above 90° catches the first case. The second
transfer has a double zero and its phase wraps through 360°. Both
interval tests below detect it from the solved endpoints without extra
frequency samples. The Python experiment independently evaluates both tests.
A flagged interval indicates uncertainty. Finer sampling can reduce false
alarms.

## Why the band integral diverges

Each section has one branch with two series resistors R and midpoint
capacitance 2C, and another with two series capacitors C and midpoint
resistance R/2. Here R = 1 kΩ and C = 1 µF. Set u = sRC, t = 1 + u² and
d = t + 4u. Eliminating both midpoints gives the terminal admittance

```text
       1         [  d   −t ]
  ────────────   [         ] .
   2 R (1 + u)   [ −t    d ]
```

An ideal voltage drive and unloaded output give gain t/d. Directly
cascading two sections gives t²/(2d² − t²), including interstage loading.
At u = i both gains vanish. This is 159.154943 Hz. With input grounded,
both networks have output impedance (500 − 500i) Ω there. The positive
output noise 4kT Re(Z) therefore survives the zero in the gain H. Dividing
the output power spectrum by |H|² creates a nonintegrable pole of order
two or four.

## A bound for a whole frequency interval

Use angular frequency ω and write the modified nodal system as
A(ω) = G + iωC. G must be real symmetric and C positive semidefinite
and real symmetric. The voltage-source rows may make G indefinite.
Assume A is invertible at one positive frequency. A singularity at
any other positive frequency would force a shared null vector of G and C,
by taking the imaginary part of v* A v = 0. Here * means conjugate transpose.

For fixed excitation p and readout q let x(ω) = A(ω)⁻¹p,
z(ω) = A(ω)⁻ᵀq and H(ω) = qᵀx(ω). For 0 < a ≤ ω ≤ b let L be the
straight chord between H(a) and H(b), interpolated linearly in ω.
Apply the inverse difference identity
A(a)⁻¹ − A(b)⁻¹ = i(b−a) A(a)⁻¹ C A(b)⁻¹ twice to obtain

```text
H(ω) − L(ω) = (ω−a)(b−ω) z(b)ᵀ C A(ω)⁻¹ C x(a).
```

Set y = A(ω)⁻¹ C½ v, where C½ is the positive square root of C.
Taking imaginary parts of y* A(ω) y gives
ω ‖C½ y‖² ≤ ‖C½ y‖ ‖v‖. Consequently ‖C½ A(ω)⁻¹ C½‖ ≤ 1/ω.
Define K as the smaller of ‖C½ z(b)‖ ‖C½ x(a)‖ and
‖C½ z(a)‖ ‖C½ x(b)‖. Exchanging the two endpoints leaves the
identity valid. Each squared norm is a sum of capacitor values times
squared voltage-drop magnitudes, already available from signal and
adjoint solutions.

```text
|H(ω) − L(ω)| ≤ K (ω−a)(b−ω)/ω ≤ K (√b − √a)² .
```

If the closest point of the chord to zero is farther away than the final
radius, H cannot vanish on the interval. The maximum radius occurs at
ω = √(ab). Using Hz instead of angular frequency requires an extra 2π
factor on K.

## Tightening the test

Let e be the unit vector toward the closest chord point. A chord through
zero remains suspect. Otherwise project both gains onto e, yielding
P = Re(conj(e) H(a)) and Q = Re(conj(e) H(b)). For P,Q > 0 the
frequency-dependent radius cannot reach zero on this projection if

```text
(√(P b) + √(Q a))² > K (b − a)² .
```

To see this, set r = (ω−a)/(b−a). Multiply the interpolated projection
by ω and divide by r(1−r). This gives P b + Q a + P a (1−r)/r +
Q b r/(1−r). Its minimum follows by the arithmetic-geometric mean
inequality. This extra comparison halves the number of flagged intervals in
these two cases.

The proof assumes exact solutions and arithmetic. The Python test uses
a 1 pV/V guard on the chord for these unit-drive examples. The tests
address possible zeros only. They give no bound on quadrature error,
and do not extend directly to nonreciprocal devices or the indefinite
storage matrices of RLC modified nodal analysis.

## Can a sealed two-port hide the same notch?

The same calculation works without a netlist if the system is known to
be a **fixed passive RC network** with the port conditions below. Real
signal incidence p and A x = p imply

```text
ω x* C x = Im(x* p) = −Im(pᵀx).
```

There is a corresponding identity for z because A is symmetric. With
a unit voltage drive, pᵀx is the current into the positive pin of the
voltage source. Negating this gives the network input admittance. With
the voltage source shorted, inject unit current into the output to
measure qᵀz, the output driving impedance. Thus **only four real
numbers per frequency** enter the screen.

| Reading | Use |
| --- | --- |
| Real and imaginary forward voltage gain | Endpoint projections P and Q |
| Input susceptance Im(Yin) with the output unloaded | ω ‖C½ x‖² |
| Output reactance Im(Zout) with the input shorted | −ω ‖C½ z‖² |

The `port_screen` function takes only those readings, frequencies in Hz,
absolute error limits and an optional minimum gain magnitude M. Add the
susceptance and reactance uncertainties to the corresponding nonnegative
energy numerators. Subtract M and the complex-gain error radius from each
endpoint projection. If the projected inequality still holds, the gain
magnitude exceeds M over the **entire interval** under these assumptions.
This follows because any unit-direction projection changes by at most
the complex error radius.

The script rounds synthetic measurements and independently checks the
error budgets against the two-port equations. With absolute uncertainties
of 1 µV/V, 1 nS and 1 mΩ, respectively, the black-box screen leaves
the same one and two possible-null intervals as the internal calculation.
For M = 0.1 it clears 48 and 42 of 50 intervals, respectively. Each
cleared interval is checked at 101 frequencies against the known
transfer. Widening the gain uncertainty to 1.1 V/V leaves all 50
intervals unresolved. Verification of the assumed network class,
calibration and load conditions must come from outside these readings.
