# Linear systems

From the repository root, build with the same C++20 compiler as Mirch.
Both tests are silent without arguments.

```sh
mkdir -p out
g++ -std=c++20 -O3 -Isrc tests/linear/test.cpp src/linear.cpp -o out/test-linear
g++ -std=c++20 -O3 -Isrc tests/linear/mesh.cpp src/linear.cpp -o out/test-mesh
out/test-linear
out/test-mesh
```

The tiny dense and sparse cases exercise changing pivots, a singular
intermediate system, compensating duplicate stamps, homogeneous constraints
and low-rank edits. An 80-row version of the [three-node shunt
trial](../../docs/research/sparse.md) pads the circuit with independent
unit diagonals. The center edit changes one pivot, an end edit changes two,
and both change all three active voltages. A separate test covers a
50,000-node ladder sharing an ideal supply.

The sparse solver caches the entire triangular dependency graph, including
structurally present zeros. A change reaches later columns through their
upper factor entries. A weak saved pivot forces a fresh factorization. A
failed residual check triggers refinement and a fresh factorization if
replaying. The largest accepted componentwise backward error on the assembled
matrix is available in solver statistics. A small backward error alone cannot
guarantee accurate current through a near-short.

## What can wait until a check fails?

For each right side the solver measures the largest componentwise
backward error in extended precision where available. An accepted solve
usually needs only that number. On the first row over budget, restore
exact zeros and restart the test at row zero. This second pass checks
every equation and stores all residuals and denominators for refinement,
including rows already visited. The tradeoff is repeated work if many
solves fail near the end of the matrix.

Compact models can also supply many matching conductance and charge
entries. With more than two such pairs per unknown on average, assembly
records a change bit per column and collects the affected columns after
the pairs. A pair owns one matrix slot. Duplicate contributions still
take the usual accumulation path. The [paired stamp test](test.cpp)
mixes paired and single entries in one column, alternates stage buffers,
then injects a nonfinite value partway through assembly and checks that
the next two solves rebuild and reuse the factors respectively.

## Which end of a contact becomes the pivot?

The same branch current enters one node and leaves another. Its two KCL
coefficients can tie for the largest absolute value in a sparse column.
If one end is a shared terminal, taking that row can link every branch
in the remaining factor. For an exact tie on a fresh factorization,
prefer the candidate with the smaller accumulated absolute sum in the
pivot cancellation check. If that too is equal, prefer the row with
fewer original columns, counting stored zeros. Replay keeps the saved
row and the usual pivot and residual checks.

Run `python3 tools/test.py -j2 unit/linear` for the [contact test](test.cpp).
A bus feeds 16 pairs of coupled loads. With the bus ordered last, a
series resistance edit should reach only four factor columns, those
of the branch current, both local voltages and the bus. With the bus
stamp first, `cbc5735` revisited all 65 columns. The tie rule revisits
four. The solution can still change everywhere. The test manufactures
each right side as an exact integer product with a known solution.

The shortest row alone can fail. In the second fixture one candidate
reaches 1 after subtracting 2⁵¹ from 2⁵¹ + 1, while another starts at 1
and stays there. The shorter row fails the cancellation check. Both
stamp orders must pick the reliable candidate. Original row width only
estimates future fill, and a different pivot can change roundoff and
the number of refinement steps.

A good local choice can also expose a weak pivot later. The third fixture
ties at 1 in column 0. The shorter row leaves a peak of 2 in column 1,
which the cancellation check rejects. Taking the first maximum leaves
2.5 and passes. If a changed tie leads to an unresolved pivot, retry the
factorization once with the first maximum in every column and count both
attempts. All guards still apply. Making two rows proportional must fail
even when the right side is consistent.

## Zero updates behind a voltage source

At a settled input, an ideal source imposes an exact zero Newton
correction. A quiet resistor ladder behind it can still receive a tiny
nonzero update from pivoting. In an extracted flip-flop the resulting
componentwise backward error at a clock tap was 1.

After a failed residual check the solver first propagates exact zeros
through singleton equations. The remaining homogeneous rows can contain
a square block driven only by those zeros. Starting with columns whose
same-index row is unavailable or driven, propagate possible nonzeros
through the matrix. The unvisited block is closed. It must be nonsingular
when the factored system is nonsingular, so its solution is zero. The
solver rechecks **every** original equation after applying this result.

The five-unknown regression in [test.cpp](test.cpp) has two quiet nodes
joined by a 20 S link behind a pinned supply. Padding forces sparse
ordering. The previous solver reported a backward error of 0.843 in
row 2. Adding a 0.1 fA drive must restore both small, nonzero responses
with the same factors.

## Two nonzero currents behind the same clamp

The `isolated_scales` regression forces one branch with 0.3 A and the
other with 10⁻²⁸ A. An ideal voltage source between them holds the common
voltage at zero. The second node must reach 2×10⁻⁴⁰ V with its 5×10¹¹ S
shunt. The raw scales resemble a Newton correction on a charge model at
two adjacent timestamps. At `5691704` ordinary iterative refinement still
left componentwise backward errors of 5.6×10⁻⁶ (dense) and 1.1×10⁻⁵
(sparse). Roundoff from a correction to the large current was bigger
than the small row's entire error budget.

When fresh factors and up to three refinement steps fail, retry up to
three times with zeros in the correction RHS for rows already within
their budget. Every correction still solves the entire coupled system.
Test every original row again with the original RHS and 10⁻¹⁰ limit.
A change in one variable can put a previously good row over budget.

## The perimeter trap

Ordering only by increasing degree eliminates the edge of a rectangular grid
before its interior. Eliminating an entire long edge can couple almost every
node of the adjacent row to every other. Instead, two breadth-first walks
pick a median level and hold it back while recursively ordering each side.
This separates nearest-neighbor grids even with shuffled numbering.
Disconnected subgraphs, very broad levels and paths keep degree order.
The heuristic can still fill badly on irregular graphs. Unsymmetric entries
may bypass a separator and numerical pivoting can change the effective order.

Compare the current solver with a copy using only the initial degree order.
Each node has a 1 S shunt, 1 S links to its neighbors and a 1 A injection.
Increasing the center shunt and injection by 0.5 S and 0.5 A preserves every
1 V solution. The executable checks every node to 10 pV before reporting.
Use a virtual memory limit for degree order, especially on thin strips.

After the build above, disable the second ordering pass on a copy in
`out/`. The small cases below keep both the solver and the mesh driver
identical apart from that change. The command checks the source before
editing so a changed guard cannot silently produce two identical builds.

```sh
(
set -e
python3 - <<'PY'
from pathlib import Path
source = Path("src/linear.cpp").read_text()
guard = "if (n >= 128 && a.row.size()*2 >= size_t(n)*7) {"
if source.count(guard) != 1:
    raise SystemExit("ordering changed, inspect Sparse::factor")
Path("out/degree.cpp").write_text(source.replace(guard, "if (false) {"))
PY
g++ -std=c++20 -O3 -Isrc tests/linear/mesh.cpp out/degree.cpp -o out/test-degree
for solver in out/test-degree out/test-mesh
do
    (ulimit -v 524288 && "$solver" 64)
    (ulimit -v 524288 && "$solver" 4 256)
done
)
```

Try to predict the edit time from the number of changed columns. On
the 4 × 256 strip with GCC 13.3, the solver revisited **more**
columns than degree order (517 vs 253) yet spent less time on the edit
(0.047 vs 34.6 ms in one run). A narrow column can cost much less to
update. Compare the square too. The column counts there went the other
way (95 vs 1,891). These observations test the choice of metric. The
run used the commands above on Linux x86-64 with sources at `4a4a050`
(SHA-256 prefixes `efb0a8599b6c` for `src/linear.cpp` and `d5fd174af265`
for `tests/linear/mesh.cpp`).

The [historical comparison](../../docs/history.md) used a separate
degree solver from `3a25c59`, larger meshes and GCC 13.3 on Linux
x86-64. Times cover `Linear::solve` only. Peak RSS covers the test
process. These single observations motivate the ordering and carry no
end-to-end speed claim.

| Dimensions | Order | First solve | Center edit | Changed pivots | Peak RSS (KiB) | Worst backward error |
|---|---|---:|---:|---:|---:|---:|
| 128 × 128 | Degree | 7,387 ms | 2,294 ms | 7,875 | 332,848 | 1.32e−15 |
| 128 × 128 | Separators | 85.6 ms | 11.9 ms | 191 | 27,596 | 1.87e−15 |
| 4 × 16,384 | Degree | Allocation failed | — | — | 314,724 | — |
| 4 × 16,384 | Separators | 44.0 ms | 5.5 ms | 57 | 42,964 | 3.78e−16 |

An earlier uncapped degree run on the thin strip was stopped after peak RSS
exceeded 9 GiB. The historical capped run failed allocation instead.

The optional third argument shuffles unknown indices while preserving
connectivity. This exposes ordering sensitivity even on a regular grid.
With seeds 1 through 4 on the same build, all solution checks passed but
the first solve on the shuffled square took 271–365 ms and the center edit
revisited 85–177 columns. The strip took 60–62 ms initially and the edit
revisited 1–49 columns. See whether a different separator choice can cut
that sensitivity. The exact shuffle can vary by standard library.

```sh
for seed in 1 2 3 4
do
    out/test-mesh 128 128 "$seed"
    out/test-mesh 4 16384 "$seed"
done
```

## Subnormal rounding

A nominally quiet SRAM node can decay to a subnormal voltage during
Newton correction. For the smallest binary64 quantum u, even the scalar
system 3x = 4u has a best representable solution x = u with relative
backward error 1/7. Shrinking the time step cannot fix this.

After refinement, on platforms with extended exponent range, a failing
row of scale at most 10⁻³⁰⁰ may exceed its relative budget by at most
(u/2) times the sum of |aᵢⱼ| over subnormal or zero xⱼ. Larger residuals
and all larger-scale rows still fail. This allowance measures a necessary
rounding floor and does not certify the forward solution. The
`underflow_rows` counter counts affected rows across accepted linear solves.
`worst_backward_error` includes the full unadjusted discrepancy.

## Four columns, one scatter

A wide mesh can produce a run of lower triangular factor columns with
identical row sets below their internal triangle. The [solver](../../src/linear.cpp)
compares actual row identities after pivoting. It aligns these entries in
place, reusing the row rank map as scratch. Four columns can then share
a single visit to each destination while subtracting every contribution
in the same order. The forward solve uses each such block. Numeric replay
uses it only when all four dependencies occur consecutively in order.
A partial match takes the original scalar path. Fresh pivoting rediscovers
the blocks. Setup currently requires over 16 off-diagonal factor entries
per unknown on average and at least 12 common rows per block.

In the [broad factor test](test.cpp), a saved pivot shrinks from 2 to
six binary64 epsilons. Omitting just one product in the cancellation
history could let that pivot survive. All right sides are zero, so even
a perfect residual would miss the mistake. Move the product through
each of the four columns and require a singularity diagnostic in every
case. A second test checks exact manufactured solutions on changing
unsymmetric matrices with permuted pivot rows, including a sparsity edit.

For wide separators the solver also considers a second graph direction.
See the [stitched supply grid](../../bench/linear/README.md#does-a-narrower-cut-save-a-whole-simulation)
for the ordering rule, end-to-end measurements and limitations.

## Can a tiny remote correction survive elimination?

A three-column SRAM put 60.156 nV on the word line in a BDF projection.
The first reported bad row had a residual near 1.36e-84 and a scale
near 1.07e-74. The worst relative balance was 1.37e-7, above the
1e-10 limit. More selective corrections repaired that matrix but failed
on a later one, even with a limit of 32 corrections. The same circuit
with differently connected ideal supply probes exposed a similar failure.

After a fresh partitioned factorization exhausts its recovery attempts,
the solver now tries the original degree order before partitioning.
It retains all pivot, refinement and componentwise checks and limits
the new off-diagonal storage to twice the first factor size including
its diagonal. Changing the order can increase fill or still fail. A
failed alternative pivot or excess fill retains the original diagnostic.

For the optional ASAP7 comparison, run

```sh
python3 bench/asap7/bank_guard.py --case supplies --mirch out/mirch
```

At `47fcc29` only the common supply passed. With the retry, a common
supply, three equal supplies and three zero-volt probes delivered
3.91415008906e-16, 3.91415154909e-16 and 3.91415080825e-16 C.
Equivalent ideal sources should deliver the same total charge.
This tests the choice of wiring and the numerical solve. It cannot
validate transistor models or establish a write margin on silicon.

The offline [remote_scale test](test.cpp) reduces the numerical issue
to five active rows and stored structural zeros, without an external
model. Replace the clamp in `quiet_block` by a 10⁻¹⁵⁰ Ω resistor.
The 300 mA drive sends 18/34 of its current into the clamp to within
67 × 10⁻¹⁵⁰ relative. The remote divider sees 49 × 68 / 4292 of its
voltage, about 1.233e-151 V. This extreme resistance isolates an
arithmetic failure. The baseline reported unit backward error in row 2.
The test checks the small voltage relatively and reverses the drive
with the same factors. Run `python3 tools/test.py -j2 unit/linear`.
