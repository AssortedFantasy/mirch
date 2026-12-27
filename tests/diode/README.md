# How far does a current clamp move with temperature?

The [example](clamp.mi) drives a diode in parallel with 1 pF at 1 mA.
A design limit of 800 mV passes at room temperature and fails at −40 °C.
This is a synthetic junction. A physical pad can have series resistance,
nonlinear charge, breakdown and self-heating. This test cannot establish
ESD survivability.

```sh
out/mirch run tests/diode/clamp.mi --experiment bias op.temperature=233.15K
out/mirch run tests/diode/clamp.mi --experiment response ac.temperature=398.15K
out/mirch run tests/diode/clamp.mi --experiment charge tran.temperature=398.15K
out/mirch sensitivity tests/diode/clamp.mi --experiment bias --wrt clamp.tnom
```

## Equation and range

Use the ordinary Shockley model for a junction held at a specified
temperature. The checked declaration and the positional card below describe
the same junction.

```text
clamp = D(pad, 0, is=10fA, ideality=1.2, eg=1.09V, xti=2.8, tnom=298.15K)
```

```text
D1 pad 0 junction
.model junction d (is=10f n=1.2 eg=1.09 xti=2.8 tnom=25)
```

Let T be the operating temperature, T₀ the reference temperature TNOM,
both in kelvin, and a = N kT/q. The law uses the default ngspice-47
level 1 saturation current temperature dependence (diotemp.c, TLEV=0).

```text
S(T) = IS (T/T₀)^(XTI/N) exp[EG (T/T₀ − 1) / a]
I(V) = S(T) expm1(V/a)
g(V) = S(T) exp(V/a) / a
```

The defaults are IS = 10 fA, N = 1, EG = 1.11 eV, XTI = 3 and TNOM =
27 °C. Checked EG specifies energy divided by elementary charge in volts.
IS and N must be positive, EG nonnegative and both temperatures above
absolute zero. XTI may have either sign. The JSON inspection fields
`is`, `tnom`, `is_at_temp` and `nvt` give nominal IS in A, TNOM in °C,
S(T) in A and a in V. If S(T) underflows to zero or overflows,
elaboration fails with `E_RANGE`. The operating temperature stays fixed
during differentiation. Use `--wrt` on a checked field or its supplying
parameter, including the reference temperature.

The law keeps the exact exponential in reverse bias. Ngspice uses a
continuation at strong reverse bias and adds a numerical shunt. The
comparison uses forward conduction. Series resistance, avalanche, transit
time, depletion capacitance and alternate temperature laws remain outside
this subset. An explicit RTH selects the separate self-heating model.

## Independent checks

For the external comparisons, follow the [reference setup](../../docs/references.md).

```sh
make -sj3 out/mirch out/check-diode
out/check-diode
python3 tests/diode/check.py out/mirch --ngspice out/references/bin/ngspice-47 --report
```

The [CLI test](check.py) compares the two readers and a frozen library,
including an invalid cold edit and recovery. With bias current J and
B = J + S(T), the steady voltage is a log(B/S). The 3 GHz response
to 1 mA is 1 mA / (B/a + jωC). To check charging from zero volts,
substitute u = exp(−V/a) into C dV/dt = B − S exp(V/a). The linear
equation has solution u = (S + J exp(−Bt/(aC))) / B. Compare V at
750 ps and 1.2 ns. Complex-step derivatives of these closed forms
independently check all five card fields in DC and transient.

| Temperature | DC drop | At 750 ps |
|---:|---:|---:|
| −40 °C | 862.124 mV | 749.771 mV |
| 25 °C | 780.903 mV | 740.361 mV |
| 27 °C | 778.346 mV | 739.530 mV |
| 85 °C | 702.856 mV | 693.713 mV |
| 125 °C | 649.446 mV | 646.013 mV |

Across these five temperatures the largest difference from the closed
form was 1.08 nV with a 0.25 ps step ceiling. The largest difference
from ngspice-47 was 0.345 µV. Mirch uses the exact SI definitions of k
and q. Recomputing the formula with the older constants in ngspice-47
checks the size of that offset separately. Omit `--ngspice` to run only
the analytic checks. The [C++ test](check.cpp) also checks current and
conductance at reverse, tiny and forward biases in scalar and compiled
plans, including temperature updates and a partial SIMD vector.

## A weak DC return behind a series contact

At −40 °C with the default card, the zero-bias diode conductance is
about 1.028 × 10⁻¹⁸ S. Adding it to the conductance of a 209 mΩ contact
loses the entire contribution in binary64. Elimination can report a
singular pivot or produce a spurious one. Accepting an exactly zero
initial residual would miss a genuinely floating network.

For DC and transient Newton solves on R, V, L, C, I, K and ordinary or
self-heating diodes, [the solver](../../src/nodal_linear.cpp) groups nodes
connected through R, V and L. On groups without such a path to ground it
compares the response to a common shift with the sum of absolute
contributions. When cancellation threatens half the significand, use the
voltage at one node and differences from that voltage as unknowns. The
common column sums the individual device stamps before assembly. Opposite
contact contributions cancel and the weak return survives. A failed pivot
can also trigger a retry, including groups grounded by a weak resistor.
Both the transformed and original equations must pass the linear error
check. Thermal resistance sets a temperature reference only.

Run `python3 tests/diode/check.py out/mirch` for a 20-contact sparse path,
near-zero biases of both signs and an equal pair ramped to 650 mA in 1 µs.
Symmetry predicts 325 mA per branch and a 200 mA crossing at 615.385 ns.
A 10¹⁸ Ω contact between two separately grounded diodes tests the opposite
regime, where summing a common voltage and a nearly opposite difference
would obscure the small receiving voltage. A floating diode and a model
whose derivative has underflowed must still fail.

## Storage and reuse

A positional model and its instances share an immutable `DiodeCard`.
Consecutive checked junctions with equal fields can share the same card.
Editing one occurrence or scaling a parallel representative leaves the
original card intact. A default diode needs no heap allocation. Separate
inline cards with different fields can each require one allocation.

With GCC on x86-64 the shared pointer occupies the previous 16-byte IS/N
slot, keeping `sizeof(Device)` at 368 bytes in the base build. Inlining all
five fields cost 392 bytes even for a resistor. The packed plan stores
S(T) and a side by side, so repeated Newton evaluations need no extra
temperature exponentials or card lookups. Transient step limiting keeps
the two terminal indices and N in 16 bytes per diode.
