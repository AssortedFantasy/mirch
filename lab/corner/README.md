# Which resistor settings actually attain the voltage extremes?

[This lab](grid.cpp) proves optimal assignments over a continuous box of
resistor values. On a 128×128 square mesh with **32,512** independent 1 Ω
resistors, each allowed anywhere from 0.99 Ω to 1.01 Ω, inject 1 A into
vertex 0, ground vertex 16383 and measure vertex 16298. The result covers
all interior choices and all `2^32512` endpoint assignments.

| Objective | Voltage enclosure in V | Remaining undecided resistors after each round |
|---|---|---|
| Minimum | [2.972603976668, 2.972603976755] | 32,512 → 6,523 → 301 → 0 |
| Maximum | [3.040164692326, 3.040164692412] | 32,512 → 6,523 → 317 → 2 → 0 |

## Replay

Use a C++20 compiler with signed 128-bit integers and Python 3.10 or later.
Run from the repository root.

```sh
mkdir -p out
g++ -std=c++20 -O3 lab/corner/grid.cpp -o out/corner
out/corner 128 > out/corners.json
python3 lab/corner/check.py out/corner --large
```

The arguments are `N [source [probe [percent]]]`. Number the N×N vertices
from zero in row order. The last vertex is ground. The source defaults to 0,
the probe to `N²−N+floor(N/3)`, and the integer tolerance to 1 percent.
The experiment constructs this family directly. It accepts 2 ≤ N ≤ 128.
For a deck describing the same circuit use
`python3 bench/tolerance/grid.py 128 > out/grid.cir`.

Each proved extremum includes a `corner` string. Visit each vertex in order.
Take the edge to the right first if present, then the edge down if present.
A plus means the high resistance and a minus the low one. The two voltage
bounds are integer **picovolts**. Exit 0 means both proofs closed.
Exit 1 preserves any completed proof and marks the rest `unresolved`.
Invalid input or an arithmetic range failure exits 2.

## Why fixing signs suffices

Let B be the incidence matrix, R the diagonal resistance matrix, x the
voltage solution for the source injection and z the solution for a unit
injection at the probe. Use opposite injections at ground. Branch currents
are `i = R⁻¹ Bᵀx` and `j = R⁻¹ Bᵀz`. Differentiate the grounded system
`B R⁻¹ Bᵀx = b` and use symmetry. The derivative of the probe voltage with
respect to resistor e is **iₑ jₑ**. Its sign at the nominal point may
change elsewhere in the box.

If both branch currents keep strict signs throughout the remaining box,
the maximum and minimum each force that resistor to one endpoint.
Fix every such resistor at once for one objective. Recompute the center
with all undecided resistances still at 1 Ω. Continue separately for
the other objective. A proof stops if it cannot fix another sign, if the
bound fails to contract or after twenty rounds.

### Enclose branch currents without a dense matrix

Measure resistances in ohms. Let P be the orthogonal projector onto
`ker B`, the cycle currents of the unit mesh. If `i₀` is the center current,
`δ = i − i₀` is a cycle current by KCL. KVL gives `P R i = P R₀ i₀ = 0`.
Hence, with F selecting undecided edges and ε the fractional tolerance,

```text
δ = −P [(R − I) δ + (R − R₀) i₀]
|δ| ≤ ε |P| (|δ| + F |i₀|).
```

Absolute values of matrices are entrywise. Crucially, even **fixed** edges
participate in the first term. Reuse the same projector in every round.

The implementation builds a nonnegative upper bound M on `ε |P|` with
maximum row sum bounded by ρ. When ρ < 1, start at w = 0 and round
`v = M (w + F |i₀|)` upward. One valid upper bound for |δ| is
`v + ρ ‖v − w‖∞ / (1 − ρ)` componentwise. Applying the positive map to
this bound cannot increase it. Iterate with w ← v to reduce the tail.
Do the same for the probe injection. Compare only undecided currents
against their bounds. Their center resistance is 1 Ω.

### Build M with a periodic Green function

For a square mesh, assigning circulations to the (N−1)² internal faces
spans exactly the cycle currents. Write D for this map from faces to edges.
Each row takes a signed difference across two adjacent faces, using zero
for the exterior. Thus `P = D (DᵀD)⁻¹ Dᵀ`, and DᵀD is the five-point
Dirichlet Laplacian on faces.

Extend a face load by odd reflection across x and y boundaries onto a
2N×2N torus. The periodic solution vanishes on the four reflection axes
and restricts to the Dirichlet solution. Each edge contributes four
signed copies of a neighboring-face difference. At the exterior the
reflected boundary terms cancel. A target edge takes one further
difference. Thus each projector entry is a sum of four signed second
differences of the torus Green function.

Take absolute values and use the largest of the four orientation pairs
in each square annulus. Each torus site can receive one horizontal and
one vertical contribution, which gives the factor two in the row bound.
A summed-area table evaluates each annulus in constant time.
The number of annuli grows logarithmically with N. The kernel and working
storage occupy O(N²). The direct cosine transforms still take O(N³)
arithmetic per application. A fast transform could improve that cost.

### Numerical safeguards

Floating-point cosine sums propose both the Green function and the
center solutions. All subsequent bounds use integer arithmetic.
Given an approximate solution with balanced KCL residual r, no branch
current error can exceed `‖r‖₁/2` in a positive resistor network.
Take a potential level strictly between the two error potentials on the
branch. Every error current crossing the resulting cut has the same sign.
Their sum equals the residual injection inside the cut.

For the unit torus this bounds one difference of the Green function
error. Two differences cost at most `‖r‖₁`. Mesh resistances are below
2 Ω, so a mesh edge voltage error is also bounded by `‖r‖₁`.
A path of at most 2(N−1) edges bounds the final voltage error.
The center uses units of 2⁻⁵⁷ V. The integer factor `10000 − percent²`
clears the conductance denominators. The remaining current bounds and
kernel bounds round upward in units of 2⁻⁴⁰ A and 2⁻⁵⁴, respectively.

## Try to break the result

[The checker](check.py) solves every endpoint assignment on a 2×2 mesh and
two 3×3 cases by exact fraction-free elimination. It independently evaluates
the returned witnesses on 4×4 and 7×7 grids. With `--large` it repeats the
witness check at 16×16, compares optimal assignments with the nominal
derivatives and swaps the source and probe at 128×128 to check reciprocity.

On the 16×16 default case the nominal product rule chooses the wrong
minimum endpoints on 8–24 and 169–185, and the wrong maximum endpoint on
24–40. The naive minimum is 1.654484606323 V. The actual minimum is about
1.654484174301 V. A 1.6544844 V lower limit would change the decision.

Run `out/corner 3 1 3 30` to see a deliberate failure. The absolute bound
loses contraction. Exhaustive enumeration finds the minimum 48013/92760 V.
The nominal product rule gives 187/360 V. This lab returns no minimum claim
on that input. General topologies, tracking between resistors, dynamic
sources and device mismatch need separate treatment.

## Cost of this proof

At revision `bdcfa62`, five fresh child processes took 630 ms median
[468, 693] for the 128×128 case. A separate
`/usr/bin/time -v out/corner 128` reported 9,620 KiB peak RSS.
Profiling showed that generating the approximate Green function took
about 40% of the time. Pairing cosine modes and using all eight symmetries
of the square lets us compute just one octant. The integer residual check
still covers every torus site.

A later six-run comparison on shared x86-64 Linux used GCC 13.3, the
build above and Python 3.12. Runs were interleaved to account for load
variation. The clock includes child launch through decoding both corners
and checking their lengths and status. All twelve complete results agreed.
These are exploratory lab measurements with a generated topology and
warm filesystem cache. They establish no relative simulator speed.

| Version | Median ms [range] | Separate peak RSS, KiB |
|---|---|---|
| `bdcfa62`, full Green function sums | 450.8 [444.8, 458.6] | 9,620 |
| `7856b74`, symmetry | 269.7 [263.6, 276.0] | 9,344 |

The [full-sum patch](full-sum.patch) restores the earlier calculation
without requiring either historical commit. Run after the build above
with GNU patch and sha256sum. Stop on a digest mismatch. The checks
identify the source files used in the [historical comparison](../../docs/history.md).

```sh
(
set -e
patch --batch --fuzz=0 -p1 -o out/old.cpp < lab/corner/full-sum.patch
sha256sum -c <<'SUMS'
ea11eb2681c126b13d9b5588695005635650a95a8b2c255e594935a033ec42d6  lab/corner/grid.cpp
94a57bde97706a9118bbff34fbf85a8bda48d8a0d4e17d4bb2b15a9f89e28f69  out/old.cpp
SUMS
g++ -std=c++20 -O3 out/old.cpp -o out/old
python3 - <<'PY'
import json, statistics, subprocess, time
samples = {}
previous = None
for binary in ["old", "corner", "corner", "old"] * 3:
    start = time.monotonic()
    result = json.loads(subprocess.check_output(["out/" + binary, "128"]))
    for name in ("min", "max"):
        assert result[name]["status"] == "proved" and len(result[name]["corner"]) == 32512
    samples.setdefault(binary, []).append((time.monotonic() - start) * 1000)
    assert previous is None or result == previous
    previous = result
for name, times in samples.items():
    print(name, statistics.median(times), times)
PY
)
```
