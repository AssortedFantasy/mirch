# Decide a DC voltage limit with every resistor varying

A passive mesh can have far too many simultaneous corners to enumerate.
Ask whether **every** independent resistor variation keeps a node or
differential voltage inside a specified range. Use one operating-point
voltage measurement, positive resistors, DC current sources and distinct grounded
voltage rails. Every free node needs a resistive path to a fixed voltage.
Fractions apply to the resolved resistor instances after elaboration.
Values that share a parameter vary independently. No probability model
or resistor tracking is assumed.

```sh
make -j8
python3 bench/tolerance/grid.py 128 > out/grid.cir
out/mirch --tolerance .01 out/grid.cir --min 2.97 --max 3.041
out/mirch --tolerance .01 out/grid.cir --witness out/grid.json
python3 bench/tolerance/verify.py out/mirch out/grid.cir out/grid.json .01 p16298
python3 tests/tolerance/check.py out/mirch
```

`--tolerance .01` covers the whole closed interval [0.99R, 1.01R] per
resistor. Add `--vary R0_1=0` to fix one resistor or `--vary R0_1=.05` to
widen it. Each fraction must be in [0,1). The verifier takes the probe's
positive and optional negative node (default 0), and the same tolerances
as decimal numbers. The optional witness file must be new.

A [checked divider](../fault/divider.mi) uses distinct case-sensitive
segment names. Select one measurement with `--observe NAME`. Specify
limits in voltage units. Use `--set NAME=VALUE` in the verifier to replay
each nominal override, and give it the physical probe node names.

```sh
out/mirch tolerance 0 bench/fault/divider.mi --experiment operating --observe output \
    dut.load.value=2kOhm --vary dut.Feed=.125 --vary dut.feed=.25 \
    --min 1mV --max 3mV --witness out/divider.json
python3 bench/tolerance/verify.py out/mirch bench/fault/divider.mi out/divider.json 0 out \
    --experiment operating --set dut.load.value=2kOhm --vary dut.Feed=.125 --vary dut.feed=.25
```

Read `minimum.lower` and `maximum.upper` for the outer limits in volts.
The true minimum lies between `minimum.lower` and `minimum.upper`.
A feasible assignment achieves a value between `minimum.witness_lower`
and `minimum.upper`. The maximum uses the reversed convention.
An inconclusive limit close to a bound may require tighter analysis.

| Decision | Exit | Meaning |
|---|---|---|
| range | 0 | No limits requested |
| pass | 0 | All choices meet both inclusive limits |
| fail | 1 | At least one witness violates a limit |
| unresolved | 2 | Neither conclusion follows |
| error | 3 | Invalid input, unsupported circuit or failed solve |

## Why the bound holds

Let B map branch currents to net outflow at free nodes and b be the imposed
injection there. The target H is the measured voltage difference at the
true solution x, and c selects its free-node terms. Fixed terminal voltages
contribute a known offset. Choose a sign s in {−1,+1}, a positive α, an
arbitrary voltage v with the same fixed rails and any flow u satisfying
Bu = b + sαc. Write d(v) for the resistor drops and i for the unknown true
currents. Then

```text
s α (H − H(v)) = (u − i)ᵀ (R i − d(v))
               ≤ Σ (Rₑ uₑ − dₑ(v))² / (4 Rₑ).
```

The equality follows from Kirchhoff's laws. Complete the square in each
unknown iₑ to obtain the inequality. Each summand is convex in Rₑ > 0,
so only the two endpoints of that resistor need evaluation. Summing their
individual maxima covers all simultaneous choices, including interiors.
Edges between fixed nodes can be omitted because their voltage difference
is identical in v and x. A self-loop contributes zero.

A nominal solve and one probe injection suggest a low or high resistance
on every branch by the product of the two currents. The largest conflicting
derivative can switch one endpoint at a time. At the candidate corner take
u from the superposed drive b + sαc and v from b − sαc. Those exact solves
would give equality at that corner. The solver tunes α and tries mixed
endpoint weights to reduce the excess of the independent maxima. Each
proposal undergoes its own bound check. No convergence of this search is
assumed.

The certificate treats binary64 deck values and tolerances as exact.
Only cotree currents from the numerical solver are used. Forest currents
are determined by exact KCL from the leaves back to fixed rails. The C++
checker rounds outward after each operation. It prefers extended precision.
On binary64-only targets the enclosure can be wider. The checker requires
IEEE round-to-nearest arithmetic with gradual underflow and rejects
nonfinite ranges.
The separate verifier reads `--inspect` and the proposed certificate,
reconstructs the currents with Python fractions, and checks all six
inequalities exactly. It shares the parser but no linear solves or
floating-point proof arithmetic. In `neg` and `pos` the stored sign strings
encode low (`-`) or high (`+`) resistance in declared resistor order.
Their `outer` and witness numbers bound the **signed** objective.

## Evidence and a trap

The 128×128 unit mesh injects 1 A at node 0 and grounds node 16383.
With all 32,512 resistances independently varying ±1%, an initial
run at revision `69d177d` gave the following intervals for node 16298.

| Quantity | Lower (V) | Upper (V) |
|---|---:|---:|
| Minimum | 2.9725822725053992 | 2.9726040054866285 |
| Maximum | 3.0401646564457581 | 3.0401863561721441 |

An exploratory fresh invocation on the generated deck took 0.70 s with
52,496 KiB peak child RSS. It includes parsing and JSON results. Writing a
6.8 MiB certificate raised that invocation to 0.82 s. A separate exact
replay took 2.42 s. These timings exclude grid generation and make no
comparison to another engine.

Try `python3 bench/tolerance/grid.py 3 1 3` with ±30% and a minimum
requirement of 0.518 V. The first sensitivity assignment gives 0.51944 V.
One more changed resistor finds a violating 0.51760 V. The logic in
[the regression](../../tests/tolerance/check.py) also checks every corner
of a smaller differential case with unequal tolerances and an altered
certificate. Wide intervals on harder networks remain visible.

## Prove which resistors attain the maximum

For a tight decision add `--refine`. For example, the default enclosure
above straddles both ends of the following allowed range.

```sh
python3 bench/tolerance/grid.py 128 | out/mirch --tolerance .01 - \
    --refine --min 2.97260 --max 3.04017
```

On revision `e3b6fc9`, the refined solver proved **pass** in 2.47 s at
256,452 KiB peak RSS. This was one exploratory Linux run of the pipeline,
including Python deck generation through terminal JSON output, with
`/usr/bin/time` around the shell. These were the final bounds.

| Quantity | Lower (V) | Upper (V) | Remaining signs per round |
|---|---:|---:|---|
| Minimum | 2.97260397671148 | 2.9726039767114907 | 4898, 131, 0 |
| Maximum | 3.0401646923691956 | 3.0401646923692063 | 4898, 127, 0 |

The [independent integer grid proof](../../lab/corner/README.md) uses a
different projection and a different ordering of the calculations. The
two implementations picked identical endpoints for every resistor for
both extrema. Reproduce that comparison with

```sh
g++ -std=c++20 -O3 lab/corner/grid.cpp -o out/corner
python3 bench/tolerance/compare.py out/mirch out/corner
```

### How sign elimination works

At each point, the derivative of H with respect to resistance e is the
product of two currents. Solve once with the actual drive and once with
a unit injection at the measurement terminals, grounding all fixed rails
in the second solve. Differentiating Kirchhoff's equations gives the
product rule. If both drops on e keep strict signs over the remaining
box, a maximum forces one endpoint and a minimum forces the other.
The two searches proceed separately. Every proven endpoint can be fixed
simultaneously within a search.

Write G = B R⁻¹ Bᵀ for the nominal grounded conductance matrix. For each
search, take a trial voltage with undecided resistors nominal and previous
choices fixed. Write x for its edge drops, F for the mask of undecided
resistors and r for its KCL residual at that center. At any point in the
remaining box, the vector y of errors in those drops obeys

```text
|y| ≤ R 1 ‖r‖₁ + |Bᵀ G⁻¹ B| W (F |x| + |y|)
Wₑ = εₑ / ((1 − εₑ) Rₑ).
```

To see this, subtract the true and center KCL equations and move all
conductance changes from nominal to the right-hand side. The term
multiplying y includes **all** edges, including those already fixed.
A unit current injection balanced by fixed rails sends at most 1 A
through any resistor. Cut the network at a potential strictly between
the resistor endpoints to prove that bound. Superposition gives the
first term above.

An interval LDLᵀ factorization of G encloses every positive pivot.
Off-diagonal magnitudes remain nonnegative under elimination. For
Z = L⁻¹ B, the projection is bounded elementwise by |Z|ᵀ D⁻¹ |Z|.
The [implementation](../../src/tolerance_sign.cpp) extends each pivot's
test voltage harmonically to eliminated vertices, then differences the
endpoint values **before** taking absolute values. This preserves local
cancellation. A BFS ordering delays separators to limit storage.
The enclosure uses adjacent binary64 endpoints during factorization,
upward-rounded magnitudes for storage and a positive dot-product error
allowance including underflow during application.

### When the positive iteration stalls

The absolute map can fail to contract. Work instead in voltage coordinates
scaled by R⁻¹ᐟ². The signed transfer R⁻¹ᐟ² Bᵀ G⁻¹ B R⁻¹ᐟ² is an orthogonal
projector. Thus the signed error iteration has operator norm at most
τ = max εₑ/(1−εₑ). For τ < 1 the total scaled error norm is at most

```text
(τ ‖R⁻¹ᐟ² F x‖₂ + √(Σ Rₑ) ‖r‖₁) / (1 − τ).
```

Apply the absolute map to zero k times for the first k terms. The signed
tail at edge e costs at most √Rₑ times that norm times τᵏ. Take the
smallest valid sum per edge for k from 0 through 8. For τ ≥ 1, try a
strict supersolution of the positive map instead. If such a proposed
radius vector fails to bound the actual errors, divide by the radius
and consider the largest ratio to obtain a contradiction.

On a 64×64 mesh at ±5%, the initial positive iteration proved no signs.
The energy tail resolved all 8,064 signs in 22 rounds for the minimum
and 21 for the maximum. At ±10%, over 8,000 signs remain unresolved in
each direction. The endpoint bound still gives a range, with gaps of
about 3.4 mV and 3.2 mV. Try both values by replacing `128` with `64`
and `.01` with `.05` or `.10` in the pipeline above, omitting the limits.

### Limits

Refinement stops after 32 rounds or when no new endpoint is forced.
The remaining resistors use the first method on the restricted box.
`stats.refine` reports whether refinement ran, was disabled, or fell back
to the original box because of factor growth or numerical range.
A direct projection can require quadratic space or worse on an unfavorable
ordering. Guards cap pivot work and stored extension and transfer terms.
The exact Python replay independently constructs a dense inverse for
proofs that contain sign rounds, limiting those replays to 96 free nodes
and 400 resistors. The original certificate replay needs no dense inverse.
