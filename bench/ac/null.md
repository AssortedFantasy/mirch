# Can I tell which way to trim a bridge?

**Current result.** All 24 null and one-step cases below pass. The
largest relative complex error on a detuned bridge was 2.23 × 10⁻¹⁶.
[Limits and replay](#a-bounded-mesh-calculation) include the extra
work needed near balance. The original failure follows.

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


## A bounded mesh calculation

A passive mesh with grounded voltage sources is a Dirichlet problem. In
the matrix-tree formula each free node takes the voltage of its root,
averaged over all spanning forests with exactly one fixed node per tree.
The weight of each forest is the product of its selected admittances.
Multiply all weights by the product of every R. A term now contains only
omitted resistances and selected jωC factors. This avoids rounding 1/R.
[Mirch](../../src/ac_null.cpp) accumulates products and sums as binary64
expansions, including the final subtraction and the cross-products in
complex division. The frequency convention matches the rational oracle.
Differentiating a weight with respect to log R or log C selects the terms
containing that factor. For log frequency, count the selected capacitors.
The derivative of N/D retains both products in N′D − ND′.

The ordinary solve and its balance checks still run. A voltage below
10⁻⁸ of the largest drive in each quadrature triggers extra work. This
threshold never declares a zero. The expansion applies to RC meshes
with grounded independent voltage drives, at most 12 non-ground nodes
and nine passive edges. At most 126 edge sets need testing. Unsupported
circuits and unsafe product exponents retain the ordinary calculation.
The correction also applies to the voltage drop used for R and C current
probes. It gives no general guarantee on every source current or derivative.

A separate change scales to meshes of any size where only the voltage
drives touch ground. Subtract a common level from close source voltages
before solving, then restore it on single-ended probes. Branch currents
and differential voltages are invariant. This also keeps the balance
check meaningful when the drives differ by one binary64 step.

```sh
python3 bench/ac/null.py --check > out/ac-null.jsonl
python3 bench/ac/null_mesh.py --count 512
python3 bench/ac/null_mesh.py --large --count 256
```

The second script varies two electrodes from equal drive to one step
below, one step above, then equal again. It solves independent rational
KCL with one electrode at zero and the other at 1 V, then applies
superposition. On 4251de4 the small set missed 1,762 of 2,048 reused
answers and 808 generic requests failed to solve. With the correction
all 9,216 answers across both sizes passed in fresh, generic and reused
streams. The largest nonzero relative errors were 4.4 × 10⁻¹⁶ on small
meshes and 1.8 × 10⁻¹³ above the forest limit. These networks exercise
common-mode rejection. They leave large grounded bridge nulls open.
