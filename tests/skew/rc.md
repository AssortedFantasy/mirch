# Bound a launch window on a routed RC network

[Try a 72-neighbor example](../../bench/spef/window.md). The ordinary
[skew search](README.md#why-the-search-works) can now use a sparse
receiver projection for the response calculation. The time search and
delay semantics are shared. Use `mirch skew DECK --extract` to require
this route. Look for `stats.method` equal to `rc-skew`.

## What is being checked?

After fixing the voltage sources the network has the form

```text
G x + C x' = Σ (Pᵢ fᵢ + Qᵢ fᵢ')
v = gᵀ x + Σ dᵢ fᵢ
```

The vectors Pᵢ include resistor currents from voltage drives and
independent current injections. The Qᵢ describe driven capacitor plates.
The observation g can be differential. G is positive definite because
every free node has a resistive return. C is positive semidefinite and
can be singular. Use DC initialization.

Symmetry gives a single reciprocal ramp response for **all** sources.
Solve `G y + C y' = g t` from zero, for nonnegative age t. Input i's
unit ramp contributes `dᵢ t + Pᵢᵀ y + Qᵢᵀ y'`. A waveform is its initial
bias plus shifted unit ramps weighted by changes in slope.

## Treat the modes as a proposal

The [sparse calculation](../../src/skew_rc.cpp) proposes a vector v,
positive time constants τₖ and voltage vectors uₖ. Define

```text
Y = v t − Σ τₖ uₖ (1 − exp(−t/τₖ))
g t − G Y − C Y' =
    (g − G v)t + C(Σ uₖ − v) + Σ (τₖ G − C)uₖ (1 − exp(−t/τₖ)).
```

Check all three terms on the original edges, using outward arithmetic
on the parsed binary64 values. The argument does not need an accurate
inverse, orthogonality, a spectral gap or a rank decision on C.

Measure current in the dual norm `||b||*² = bᵀ G⁻¹ b` and voltage in
`||e||² = eᵀ G e`. Route b up a spanning tree. The sum of resistance
times squared branch flow bounds the dual norm squared from above by
the minimum-power property of the resistive solution. A chord may
improve the actual answer even when the proof uses just the tree.

For a forcing term `b h(t)`, the response voltage norm is at most
`||b||* sup |h|`. To see this, diagonalize `G⁻¹ᐟ² C G⁻¹ᐟ²` in the proof.
Each coordinate sees one scalar filter of unit integral or a static
gain of one. Apply the bound to each vector term before summing.
The dynamic residual columns can nearly cancel. Split their tree
flows along one shared direction plus individual remainders. Bound
the combined scalar function along that direction over time. Charge
the other directions separately, including the interval widths.

## Turn current residuals into volts

Let S bound `||g − G v||*` and D bound the combined cost of the constant
and exponential terms above. Use any approximate z for `C z = Qᵢ`.
The identity

```text
Qᵢᵀ y' = zᵀ(g t − G y) + (Qᵢ − C z)ᵀ y'
```

leaves an ordinary observation `Pᵢ − G z` and a lift residual.
The derivative of the reciprocal ramp is a step response, so
`||y'|| ≤ ||g||*`. For input i, write A for the maximum excursion from
its initial value and B for the sum of absolute changes in slope.
Across every allowed delay its error in volts is at most

```text
|fᵢ(0)| S ||Pᵢ||* + (A S + B D) ||Pᵢ − G z||* + B ||Qᵢ − C z||* ||g||*.
```

The A term combines all the linear residuals into the original shifted
input excursion before bounding it. Even a long plateau incurs this
cost only once. Add the sum across drivers as a symmetric interval to
the bias. This covers both the proposed witness and the global bound.
`stats.residual_V` reports this radius. It excludes the additional
interval widths from time evaluation and search.

## Search time without resolving the fastest pole everywhere

For each decaying exponential use order 18 on aligned intervals of
width h beginning at a, with `h ≤ max(τ/8, a/8)`. The order 19
coefficient bounds the Taylor remainder throughout the interval.
The derivative with respect to local time costs at most 19 times that
coefficient. [Decay and its complement](../../src/skew/decay.hpp) use
an alternating series at small arguments and interval doubling.
This keeps the number of intervals logarithmic in the time span.

Between slope knots, intersect direct derivative ranges with a centered
bound from the shared second derivative. Two moving inputs can almost
cancel even when either derivative spans a large range. Only an
isolated ramp ending on a flat segment permits the extra divided
difference bound. A triangular pulse can have just two reachable knots
and a peak strictly after the second one.

The current implementation caps the passive network at 32,768 free
nodes and tries up to 150 modes. Mesh fill, interval storage, projection
and stationary point limits can stop a solve sooner. A failure to reach
the requested gap leaves the question open. The numerical enclosure
assumes round-to-nearest arithmetic with gradual underflow. Model error,
logic correlations and the original extractor's accuracy are separate.
