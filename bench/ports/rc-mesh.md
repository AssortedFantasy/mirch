# When one port sees only the leakage

Connect a 10⁻¹⁵ Ω foil between two terminals. Give one terminal a 10¹⁵ Ω
reference and the other a 10⁻¹⁵ Ω reference. Put a third port across
the foil. This is an arithmetic stress test. Measure the wave reaching
the foil port from the low-impedance terminal, then reverse the experiment.

```sh
out/mirch ports bench/ports/foil.cir contact=1e-15 \
    --port p,0,1e15 --port n,0,1e-15 --port p,n,50
python3 bench/ports/contacts.py --extreme --show
```

The [three-port equations](README.md#how-small-a-contact-can-the-monitor-resolve)
predict S₃₂ and S₂₃ near −8.94427191 × 10⁻³⁹. An absolute error allowance
of 10⁻⁹ could erase the signal entirely. The contact sweep also requires
two parts per million relative accuracy on transmissions involving the
monitor. The new mesh path passed all 3,312 cases, including the example in both
directions. The [regression](../../tests/ports/check.py) checks this pair
to 10⁻¹⁰ relative on builds with the wide arithmetic path.

## Solve the terminated network once per frequency

The [RC solver](../../src/ac_wave_mesh.cpp) includes each reference
resistor as an edge. For each column j, inject 1 A from its negative
terminal to its positive terminal. The incident voltage is Zⱼ/2.
If the measured drop at port i is Dᵢ, the normalized output is

```text
S[i,j] = (2 Dᵢ − δᵢⱼ Zⱼ) / √(Zᵢ Zⱼ)
```

Every direction uses the same [star eliminations](../../tests/ac/README.md#coupled-rc-networks).
Direct reconstruction of drops preserves weak signals near a common
voltage. The solver checks physical current balance, loop voltage
consistency, reciprocal transmissions and the total outgoing power of
each single-port drive. A column power check alone cannot establish
passivity under arbitrary coherent excitation.

When currents on a truly idle branch are all close to zero, their relative
imbalance can be large. An alternative check routes the measured residual
to ground through a tree. Write the edge admittance as G + jB and use
weights w = G + B. Rotating the equations by −45° gives real part w/√2.
In the weighted voltage norm, the contribution from a nodal residual r
is bounded by √2 times the norm of any correcting flow with inverse
weights. Sending all residuals along the tree costs at most
`sum(abs(r)) sqrt(sum_tree(1/w))`. The code also accounts for the
voltage inconsistency between direct drops and node differences. This
checks computed residuals. It does not enclose all roundoff.

## Why extra precision alone fell short

Binary64 could give the same wrong transmission in both directions.
A near match, a large admittance spread or a failed check triggers a
wider solve when the compiler supplies binary128. Even that lost about
87 ppm on one transmission in the example. Above 18 decades of admittance
spread the solver also rebuilds the currents of a maximum-weight spanning
tree. Each off-tree current contributes only along the tree path joining
its endpoints. The unit injections stay separate until the last addition.
The two sources can cancel exactly across a cut while preserving leakage.
Sending the off-tree currents all the way to ground first had introduced
a false wave on an idle return in a [mixed RC case](../../tests/ports/check.py).

The mesh path requires passive R and C with no independent sources,
a grounded network after termination, and bounded fill. An unsupported
case or failed factorization can send the sweep back through the general solver.
A wide retry can be expensive. The solver can skip one reason for that
retry when all ports share ground. Let T be the sum of inverse tree
weights. Cauchy–Schwarz along a tree path bounds any squared voltage
drop by T times the weighted squared norm of all drops. When
`T sum(B) < 1/8`, at least 7/8 of that norm squared is resistive.
This distinguishes a small quadrature term from a weak return.
The resistive range, matching and residual checks still apply.

## Can the choice of ground reverse a leak?

Run `python3 bench/ports/isolation.py --show`. A four-port network has three
low-impedance contacts sharing a return. The fourth port measures a leak
into a high-impedance load. Change which node is named ground and keep
every device and port on its original pair of terminals. Both transmission
directions must retain their sign and magnitude. The check uses rational
nodal elimination on the binary64 input values before wave normalization.

On the first network the absolute reciprocity screen accepted S₂₁ of
3.723 × 10⁻²⁸ against 3.162 × 10⁻²⁸ expected. On the second, S₂₁ was
−5.681 × 10⁻²⁸ against +3.162 × 10⁻³⁹. Treat these as numerical tests.
The sign would matter in predicting whether a second path adds or cancels.
Physical parasitics would swamp such extreme isolation.

Above eight decades of admittance spread the mesh now checks reciprocal
transmission to 10⁻⁸ relative, even below the usual absolute floor. With
binary128 available, it can retry at up to four other reference nodes,
starting where the most ports meet. A persistent disagreement raises
`E_RESIDUAL`. All four networks pass at all five choices of ground.
A fifth network with five ports needs more than two alternate grounds
to resolve S₄₅ near 9.984 × 10⁻⁴² in the original ordering.
Agreement still cannot detect an error shared by both directions.

## Eight coupled wires

```sh
python3 bench/ports/rc_bus.py
python3 bench/ports/rc_bus.py --start 1 --count 3
```

The [script](rc_bus.py) measures all 64 matrix entries on the
[bus](../ac/README.md#coupled-wires) with 256 sections per lane.
Reverse every other port. The independent calculation separates
transverse cosine modes, walks each mode back from its open end using
KCL and forms the reflection at 50 Ω. The second sweep adds mirrored
330 Ω bridges a third of the way down the bus.

Three alternating runs on shared x86-64 Linux, GCC 13.3 with default
build flags, Python 3.12. Use `--baseline /path/to/older/mirch` to compare
a second binary. Median milliseconds include starting a fresh Python
interpreter, generating and writing the deck, launching Mirch, collecting
all results and returning them to the parent. Scoring is outside the clock.

| Revision | Cold 1 MHz | 21 points to 100 MHz | With bridges | Peak child KiB |
|---|---:|---:|---:|---:|
| General waves before RC support | 49.5 | 311.3 | 315.5 | 14,292 |
| Terminated RC mesh | 30.7 | 64.5 | 62.5 | 13,824 |

No failures. The unbridged sweep ranged from 309.1 to 312.5 ms and
64.5 to 64.9 ms respectively. Maximum complex error was below 2 × 10⁻¹⁵
against an absolute budget of 10⁻⁹. At 1, 10 and 100 Hz the mesh script
fell from 329.6 ms with the original guard to 34.1 ms with the quadrature check.
The maximum absolute error rose from 7.8 × 10⁻¹⁶ to 2.2 × 10⁻¹⁵ or less.
These timings cover specific impedances and an explicit coupled bus.
The cosine sum cannot verify relative accuracy at a deep null.
