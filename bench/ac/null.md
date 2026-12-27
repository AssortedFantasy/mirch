# Can I tell which way to trim a bridge?

At [417ceaa](https://github.com/AssortedFantasy/mirch/commit/417ceaabd24df1ae03fee5b44962cbc7e546faae), both the default solver and `--generic` report **180°** here.
The two taps are exactly 0.75 V. Their difference has no phase.

```spice
V1 v 0 ac 1
R1 v a 1
R2 a 0 3
R3 v b 13
R4 b 0 39
.ac freq=1
.measure re v(a,b) real
.measure im v(a,b) imag
.measure phi v(a,b) phase
.end
```

The tree solver reports −1.1102230246251565 × 10⁻¹⁶ V with a backward error
of 4.51 × 10⁻¹⁷. Lower R4 by one binary64 step to 38.99999999999999 Ω
and both methods give zero and `undefined_phase`. The actual signal is
**+3.416070845000482 × 10⁻¹⁷ V**. Rejecting every result below a fraction
of the common voltage would also throw away this answer. The tiny change
is a numerical stress test. It assumes exact specified components.

## Replay

```sh
python3 bench/ac/null.py > out/ac-null.jsonl
```

Add `--check` to fail on any miss. The script tests this divider and a
low-pass pair with R2 and R4 replaced by 13/128 F and 1/128 F. Both time
constants are 13/128 s. Repeat with a 5 Ω load from a to b, move the
right shunt one binary64 step in either direction, and compare the default
tree or mesh method with the generic method. An independent four-row real
KCL solve uses exact fractions for the input doubles and the rounded
angular frequency. Only the final differential voltage is rounded.

In this run, 6 of 8 nulls got a fictitious phase. All 16 detuned answers
missed at least one of the two requested accuracies, 10⁻⁸ relative complex
voltage error and 10⁻⁶ degree wrapped phase error. For the loaded RC pair,
the phase changes as follows when the last capacitor increases one step.

| C4 | Exact KCL | AC mesh | Generic |
|---|---:|---:|---:|
| 1/128 F | undefined | −135° | −165.96° |
| 0.007812500000000002 F | +47.92° | +45° | +180° |

The generic result reverses the sign of the in-phase component. A trim
based on that sign would push the bridge further from balance.

## Recover the difference before division

The script also evaluates a local alternative. Write the two upper
resistances as r and s, the two lower values as a and b. For resistive
shunts the open-circuit differential transfer is

```text
(a s − r b) / [(a + r) (b + s)].
```

For capacitive shunts it is

```text
jω (s b − r a) / [(1 + jω r a) (1 + jω s b)].
```

Retain both parts of each numerator product before the subtraction.
Even subtracting rounded products can lose the entire signal. The script
checks a second pair with r = 298336708 Ω, a = 211736865 Ω, s = 10r
and b one step below 10a. Rounded products coincide despite a
+2.73389066514725 × 10⁻¹⁷ V difference. With a load L, divide the
open-circuit transfer by 1 + (Zleft + Zright)/L, using the parallel
impedance of each arm with the drive shorted.

This calculation recovered every null exactly and every detuning within
3.59 × 10⁻¹⁶ relative complex error. It is an experimental comparison.
It assumes a known excitation, two independent arms before loading and
modest exponents for the product split. General meshes, controlled
sources and nonlinear bias require more work. A shared correction for
solver and sensitivity paths must retain the original device equations.
Refining only a matrix of rounded conductances cannot undo the rounding
of 1/R. A useful next test would form branch residuals as R I − ΔV
and carry compensated corrections through the observation and its
derivative, including cases with weak, physically real signals.
