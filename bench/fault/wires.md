# Where along the wire could a leak matter?

A node-only search depends on where the extractor puts its nodes.
Both decks below have 999 kΩ between a 1 V rail and the output and a
1 kΩ load to ground. The output is nominally 1 mV. A leak at the output
needs to reach 8,991 Ω to pull it down to 0.9 mV.

```sh
out/mirch --fault bridge=.9m --to-ground bench/fault/whole.cir
out/mirch --fault bridge=.9m --wire Rtop --to-ground bench/fault/whole.cir
out/mirch --fault bridge=.9m --wire R1,R2 --to-ground bench/fault/divider.cir
out/mirch --fault bridge=.9m --wire Rtop --wire Rbottom bench/fault/whole.cir
```

In the first circuit the named nodes expose only the output and the
rails. Declaring the upper resistor to be a wire exposes **every point**
along it. A **2.25 MΩ** leak 500 kΩ from the rail can already cross the
limit. The result holds with a second contact free to slide anywhere
along the load. Splitting the upper wire at 500 kΩ gives the same answer.

## Physical assumptions and result

- Each `--wire` denotes an ordered path of resistors. A single segment
  starts at its first pin. In a list the first segment runs towards the
  second, and each subsequent segment continues through the shared
  terminal. Pin order can vary. Branches may attach at declared nodes.
  The coordinate is cumulative series resistance in ohms. On a uniform
  span the resistance fraction equals the length fraction.
- Supply `--to-ground`, `--to-node NAME` or a second `--wire`. A node
  specifies a fixed landing site, whose potential can vary. Two wires
  permit **every pair** of positions including shared endpoints. They
  can overlap. A bridge connects two sites through one added positive
  resistance. The command assumes no layout, spacing rule or probability.
  Expand `.parallel` before declaring physical sites.
- `critical_ohm` encloses the supremum destructive resistance over all
  contacts, clipped to zero if none exists. Every larger resistance is
  safe on that domain. On success its width before JSON rounding is
  at most 2 parts in 100 million of the upper end. The result certifies
  a threshold and a feasible witness, with no claim of a unique site.
  `path_ohm` encloses the witness coordinate. `split_ohm` gives the exact
  two binary64 resistances before and after that tap on its segment.
  A zero part denotes the corresponding endpoint. Their sum equals the
  parsed segment resistance exactly. `witness_critical_ohm` encloses the
  threshold at this particular site.
- The two witness circuits are rebuilt and solved independently, also
  when `--fresh` is omitted. `fail_ohm` and `pass_ohm` bracket the
  global threshold. Their voltage intervals apply **at the witness**.
  The measurement gives the failing voltage. `--scan` disables segment
  pair screening. Both methods can take quadratic work in the number
  of declared segments, but no spatial sampling tolerance is needed.

## Why the search covers every contact

Let x be the nominal potential, z the potential due to a unit test
current across the probe with the independent sources suppressed, and m
the nominal voltage margin above the limit. Let r be the effective
resistance between the two bridge sites. A bridge B drops the output by
`Δx Δz / (B+r)`. Maximize `F = Δx Δz / m − r` for m positive.

On a segment of resistance R between a and b, both x and z interpolate
linearly in the fraction t. Holding contact k fixed at an existing node,
the port resistance is

```text
r(t,k) = (1−t) r(a,k) + t r(b,k) + t(1−t) [R − r(a,b)].
```

Splitting the resistor and eliminating the tap distributes the unit test
current to a and b in proportions 1−t and t. The local resistance adds
R t(1−t). Expanding the remaining network energy gives the expression
above. Thus F on this boundary is just a quadratic. A tangent bounds a
concave upper envelope even if its estimated vertex rounds inaccurately.

For two **distinct** segments R and S, the effective resistance r(t,u)
is jointly concave. In a direction (h,k), its quadratic coefficient is
the minimum energy needed to route h and −k across the respective endpoint
pairs, minus R h² + S k². Routing each current directly through its own
resistor proves the coefficient is nonpositive. Through any interior
contact pair, take a line keeping Δx constant. Along this line Δx Δz
is affine, so F is convex and at least one boundary endpoint does as
well. **Four one-dimensional quadratics suffice.** On a shared segment,
with d the absolute fraction separation, F equals
`d² F(0,1) − R d(1−d)`, whose positive maximum occurs at full separation.

Replay `python3 tests/fault/wire.py out/mirch 1000` for randomized
checks. The oracle builds tapped MNA circuits over exact rationals,
fits the entire two-variable quadratic, and checks all stationary points,
including interior ones. It solves both reported witness circuits exactly.
