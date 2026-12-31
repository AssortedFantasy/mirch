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
backward error with a [wide accumulator](#checking-the-assembled-rows).
An accepted solve usually needs only that number. On the first row over budget, restore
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

## Can 3 V be exactly wrong?

Connect six transconductances to the same node and control each from
that node. The values in siemens, in order, are 2⁹⁰, 1, 2⁻⁹⁰, −1, −2⁹⁰
and 2⁻⁹¹. Drive it with 3 × 2⁻⁹¹ A. The two opposing pairs cancel and
the voltage must be **1 V**. At `0d0c0a0` the direct compiled matrix
and the raw stamp solver both gave **3 V with zero backward error**.
The 2⁻⁹⁰ shunt disappeared inside the compensation for the larger pair.

Raw assembly now replays a sum as a floating-point expansion if the
estimated error in its compensation could exceed 10⁻¹² of the result.
The fixed part of a compiled matrix preserves tails lost from its
second addition while scattering stamps. These changes protect the
matrix supplied to the solver. They cannot recover errors already
present in a device output. Dynamic compiled contributions still
use one compensation word. Run all 720 raw orders, the compiled example
and a weak return in the original voltage coordinates with
`python3 tools/test.py -j2 unit/linear unit/nodal_linear`.

### Checking the assembled rows

The check needs both the residual and its scale. On x87 the native
extended accumulator is efficient. On Linux AArch64 a 113-bit
`long double` can require software calls for every operation.
With a 53-bit `long double`, a product gains no extra bits.
On these two targets [a compensated dot](../../src/wide_float.hpp) retains
multiplication tails with FMA and addition tails with TwoSum. Near the
acceptance threshold or at an extreme scale, recheck with native wide
arithmetic or normalize by a common power of two if the exponent range
is narrow. The 10⁻¹⁰ acceptance limit stays fixed.

The low word is itself rounded. Subtracting prescribed sources can
reveal a signal even smaller than that rounding error. On severe
cancellation, accumulate an expansion of the products if binary64
can hold their tails. The tests include the 2⁻¹⁰⁴ V remainder of
1 − (1 + 2⁻⁵²)(1 − 2⁻⁵²) and a 2⁻⁵⁰⁰ V drive between opposite
products. The arithmetic assumes round-to-nearest without reassociation.

### End-to-end measurements on Arm

Single pinned core, shared Linux AArch64 machine, GCC 13.3 `-O3`,
`0d0c0a0` versus that revision with `f790d3a`, `46ab630`, `00e080a`
and `a17d51a` applied. The [contact runs](../../bench/linear/contacts.py)
include circuit generation, fresh process startup, input and output.
Medians of nine pairs in milliseconds, ordered cold / three-point
sweep / topology edit. Both binaries passed every analytic check.

| Circuit | Before | After |
|---|---:|---:|
| Two heated diode branches | 72.2 / 213.2 / 597.8 | 23.5 / 66.9 / 108.4 |
| Weak RC return | 8.04 / 22.0 / 24.4 | 4.43 / 11.2 / 11.3 |

With the [FreePDK45 stress setup](../../models/bsim4/README.md#transients-with-simultaneous-gate-body-and-diffusion-contacts),
three alternating pairs gave these mode 311 medians. The 4×4 latch
array took 1.461 → 0.464 s, the ring 0.814 → 0.347 s and the eight-bit
adder 44.92 → 15.87 s. Modes 000 and 311 passed the circuit checks.
Adaptive step counts changed in five of six cases. The largest change
in any measured voltage was below 6.48 nV. Against ngspice 47 the four ring
and adder crossing discrepancies were under 0.983 fs. These checks
share the device equations. They cannot establish silicon accuracy.

Repeat in separate builds with the previous executables at `$OLD`.

```sh
export MIRCH_THREADS=1
python3 bench/linear/contacts.py --old "$OLD/mirch" --repeats 9
for exe in "$OLD/mirch-models" out/mirch-models
do
    python3 models/bsim4/networks.py "$exe" out/free45/process.lib \
        --circuit array ring adder --mode 000 311 --report
done
```

Add `--ngspice /path/to/ngspice` for the independent crossing check.
The speedup depends on the cost of wide arithmetic. On a shared Linux
x86-64 machine, 19 pinned pairs gave **2.2–2.7% longer** thermal
medians. Weak-return times changed by under 0.6%. With `weak(1024)`
from the same generator, five x86-64 CLI runs per build gave median
peak RSS of 9,192 and 9,448 KiB. The x87 dot remains in use there.
The matrix assembly and weak contact checks do extra work on both
architectures.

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
guard = "if (!degree_only && partition(a)) {"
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

## What happens at a separator?

Suppose a small interior vertex reaches one other vertex and six pins
of a delayed separator. Removing it can add six new neighbors to that
other vertex. Counting only the original edges crossing the boundary
makes the next elimination look deceptively cheap.

Each leaf of up to 64 vertices tracks two sets per vertex. One
word holds its current neighbors in the leaf. Another holds its
neighbors outside the leaf and these bits propagate on elimination.
If the leaf touches more than 64 distinct outside pins, the ordering
falls back to counting its original external edges. This affects only
the order. Numeric pivoting and every residual check still apply.
The [boundary regression](test.cpp) attaches two chains to 64 and 65
shared pins and checks an independently manufactured solution before
and after a local edit.

On a 96 × 96 driven RC mesh, the transient factor held 354,477
off-diagonal entries, down from 397,881 at `698ca44`. Counting each
structural update to a trailing row once gives 9,677,684 operations
per full refactor, down from 10,371,546. A stitched two-layer 48 × 48
power grid went from 156,236 to 144,718 off-diagonal entries.

The following are median script times in milliseconds on a shared
x86-64 host, three trials each on the generic path. A sweep reuses
the circuit for three parameter values. An edit adds an RC stub or
a strap across the planes. The [driver](../../bench/linear/script.py)
also checks independent passive bounds for the planes.

| Script | Cold before → after | Sweep before → after | Edit before → after |
|---|---:|---:|---:|
| Mesh 96 | 798 → 739 | 2,420 → 2,256 | 876 → 783 |
| Planes 48 | 509 → 482 | 1,500 → 1,421 | 497 → 466 |
| Clamps 48 | 131 → 124 | 377 → 351 | 136 → 126 |
| Bus 128 | 101 → 102 | 284 → 290 | 100 → 101 |

The largest observed differences across these and the mesh 48, Miller 64
and chain 64 trials were below 1e−15 V and 1.2e−24 C. The narrow bus
and the two chains showed no gain. An ordering change can alter
roundoff, particularly when a later pivot is marginal. Treat the speed
figures as workload-specific. To repeat with binaries at both revisions,
set `BEFORE` and `AFTER` to their paths and run from the repository root.

```sh
PYTHONPATH=bench/linear MIRCH_THREADS=1 python3 - "$BEFORE" "$AFTER" <<'PY'
import random, statistics, sys
from script import run, difference
rng = random.Random(471)
for family, n in (("mesh", 48), ("planes", 48), ("bus", 128), ("clamps", 48),
                  ("miller", 64), ("chain", 64), ("mesh", 96)):
    for mode in ("cold", "sweep", "edit"):
        times = [[], []]
        for _ in range(3):
            order = [0, 1]
            rng.shuffle(order)
            r = {i: run(sys.argv[i+1], family, n, mode) for i in order}
            for i in order:
                times[i].append(r[i]["ns"]/1e6)
            delta = difference(r[0], r[1])
            assert delta.pop("charge") < 1e-19 and max(delta.values()) < 1e-7
        print(family, n, mode, *map(statistics.median, times))
PY
```

## Can private contact equations stay out of the global factor?

A MOS model can introduce two internal terminal voltages and two
explicit series drops. A 16-bit adder has hundreds of these groups.
The [contact solver](../../src/contact_schur.hpp) recognizes the four
columns from their incidence and coefficients. It substitutes each
drop, solves the remaining 2 × 2 system and adds the resulting currents
and conductances to the external system. Reconstructing a drop from
current avoids subtracting two almost equal terminal voltages.

Try this after a full solve on a repeated transient stamp layout with
at least 128 unknowns. Disjoint groups must cover at least half the
matrix and leave more than 16 external unknowns. Each group has at
most four pins. Check contact coefficients again on every refactor.
Reject weak internal diagonals, severe cancellation in an external
entry or failed reduced pivots. Always test every row of the original
system, including the eliminated rows. A failed reduced solve after
refinement gets another attempt with ordinary full factors. The
`factor_columns` counter includes two private columns per processed
pair plus the updated external factor columns. Direct drop substitutions
have no pivot.

[Two artificial loads](test.cpp) expose a blind spot in a residual test.
Every pin receives 1 A through one contact and returns 1 A through
another. A shunt of 10⁻²⁰ S can still determine the entire pin voltage.
An early version lost a shunt and returned 2 V for a 1 V pin with a
relative row residual below 2 × 10⁻¹⁶. Keep the low bits when combining
a shared terminal's two conductances with its shunt and when summing
drives from different blocks. Separate tests change a contact sign,
weaken an internal pivot and make the external system singular with
zero right-hand side.

Mean seconds on one Zen 5 thread in two runs per binary, alternating
order. Compare `634f444` with the same tree plus `c26c7d6` and `2a28809`.
The script includes generation, launch, simulation and result checks.

| [ASAP7 replay](#when-is-the-whole-sum-ready) | Linear before → after | Script before → after |
|---|---:|---:|
| 16-bit tight timing | 2.068 → 1.174 | 10.389 → 9.414 |
| 16-bit tight charge and settling | 2.611 → 1.427 | 12.264 → 11.076 |
| 8-bit standard supply ramp | 0.754 → 0.451 | 4.034 → 3.714 |
| 8-bit standard reverse | 0.485 → 0.273 | 2.460 → 2.242 |

```sh
export MIRCH_THREADS=1
python3 tests/linear/ripple.py --process out/fins --method bdf --bits 16 --case timing charge --control tight
python3 tests/linear/ripple.py --process out/fins --method bdf --bits 8 --case power reverse --control std
```

For these BDF runs all words and integrated charge checks passed. Changes in settling time
stayed below 1 as and in supply charge below 5 × 10⁻²⁴ C. These bounds
compare runs of the same integration method. In particular, initialization
and step control can move the answer much more. On another x86-64 host
the 16-bit timing process used 15,652 → 15,760 KiB peak RSS in one pair.
The solver retains both layouts. For the [8 × 8 multiplier](../../bench/pdk/multiplier.py)
with trial controls, A changing from 0 to 255 and B held at 255, both runs
returned 65,025. Linear time fell from 2.94 to 1.95 s. The largest output
extremum change was 18 nV. Mesh, planes and clamps at size 48 had identical
step and factor counts. No speed gain is expected without matching blocks.
With explicit SDIRK2 the 8-bit reverse replay at standard tolerances
exceeded a 60 s budget on that host both before and after this change.

## Subnormal rounding

A nominally quiet SRAM node can decay to a subnormal voltage during
Newton correction. For the smallest binary64 quantum u, even the scalar
system 3x = 4u has a best representable solution x = u with relative
backward error 1/7. Shrinking the time step cannot fix this.

On hosts with a narrow exponent range, normalize tiny rows before
multiplication and carry their scaled residuals into refinement. The
regression includes a current of u/4 that drives a representable
correction of 2u, and a u² current that must still be counted.

After refinement, a failing row of scale at most 10⁻³⁰⁰ may exceed
its relative budget by at most (u/2) times the sum of |aᵢⱼ| over
subnormal or zero xⱼ. Larger residuals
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

## A large row can erase a small contrast

The transconductance example in `scaled_pivots` has the equations

```
2x + S(y + z) = 4
 x + y - z    = 1
 x + y + z    = 1 + u
```

Here u = 2⁻⁵². Subtraction gives z = u/2 and y + z = (2 − 2u)/(S − 2).
With S = 10¹⁶ the second and third rows become nearly identical after
the first pivot on 2. At `23a2f1d` the dense and padded sparse tests
fail with `E_SINGULAR`. The expected y and z are about 8.898 × 10⁻¹⁷
and 1.110 × 10⁻¹⁶ V for coefficients in S and drives in A.

After an unresolved pivot, if the row maxima span at least 24 binary
exponents, retry with each pivot candidate weighted by the inverse
power of two of its original row maximum. This implements scaled
partial pivoting without changing the matrix or right side. Column
scaling would multiply every candidate in a column by the same factor.
The weights are bounded to limit multiplier growth. Keep the cancellation
guard and original componentwise test. Cap extra sparse fill and preserve
the original diagnostic on a failed retry. The saved row order can be
reused, subject to the usual unscaled pivot checks. The algorithm cannot
recover information already lost in the input or assembly.

Run `python3 tools/test.py -j2 unit/linear`. The test checks both tiny
voltages relatively, repeats the solve, edits S to 10¹⁸ and makes the last
two equations identical with a consistent zero drive. That case must still
fail before testing the residual.

## When changing the column order is not enough

The 17-row version of `remote_scale` adds four stored zeros to each of
columns 3 and 4. There is no partition to undo. With pivot retries alone, normal
and selective refinement lose the response at the far end of the divider.
Its expected voltage is 18/34 × 0.3 × 10⁻¹⁵⁰ × 49 × 20 / 4292 V,
about 3.6264 × 10⁻¹⁵² V. Replay with the same command as above.

The unpadded five-row version also loses the far-end voltage with dense
elimination. At `d643c49` it failed the row 3 check with unit backward
error. This also affected a clocked feedback integrator (Zepto Z1-06).
Its ten-unknown solve failed on a quiet branch while adding independent
loads moved it onto the sparse path and yielded 0.24999997446 V average
output. Both sizes now give that result with BDF and trapezoidal integration.

On exhausted dense or sparse refinement, try one final pivot order. Use the same
bounded binary weights as in the scaled-pivot retry, this time normalizing
by the measured row scales `|A||x| + |b|`. A homogeneous row with zero
scale gets maximum priority. Bound sparse fill and check every
original equation. A poor initial solution can mislead this heuristic.

The motivating slow-corner ten-transistor stack drives a gate with
a correction near 10⁻¹⁴ V while the remote terminal needs about 10⁻⁸⁵ V.
The first failed BDF solve had componentwise backward error 2.64 × 10⁻⁶
despite a residual below 10⁻⁷⁹ A on the top node. The first weighted
retry reduced the error to 1.47 × 10⁻¹⁶. This is evidence about the
linear solve only. A small backward error cannot establish the stack's
initial bias or the integrator's time accuracy.

## Which contact equation measures a tiny current?

In `contact_current` the current through 1 kΩ, two 1 mΩ contacts
and 1 TΩ in series at 0.7 V is about 0.7 pA. Each contact drops
about 7 × 10⁻¹⁶ V. The high conductance side determines its current
by a subtraction that loses precision. The weak side still determines
the current accurately. Enforcing their shared terminal's KCL by
adjusting the wrong drop would spoil the weak side's equation.

For matrices large and connected enough for partitioning, a new
diagonal produced by elimination can now take the pivot if it passes
the usual replay guards. At a row with residual rᵢ, consider changing
one unknown by rᵢ/aᵢⱼ. Choose the candidate that disturbs its other
rows least relative to their own backward-error denominators. Skip
columns with more than 16 entries and changes over 0.1% of the
unknown. Trial residual updates only guide the next choice. Recompute
all original rows with a wide accumulator before accepting any change.
The 8 × 10⁻¹³ target for this pass leaves room below 10⁻¹² and
does not replace the 10⁻¹⁰ acceptance limit. On static matrices
a stalled pass can try one full correction. A less accurate result
is discarded. Run `python3 tools/test.py -j2 unit/linear` to verify
both signed drops at three biases with one solve per right side.

### Optional ASAP7 adder replay

[adders.py](adders.py) synthesizes three ripple chains from the majority
and parity functions. The 28t_out
and 28t_rail mirror cells place the parallel transistor group next to
the output or the supply, respectively. The alt_rail chain alternates
carry polarity and compensates with operand and sum inverters. All
devices use RVT models, 21 nm gates and three fins.

Prepare the [ASAP7 corner library and OSDI module](../../docs/pdk.md)
with `pdk init asap7 out/fins --all-corners --build-module --fetch`.
With an OSDI-enabled Mirch executable, run

```sh
python3 tests/linear/adders.py --mirch out/mirch --process out/fins >out/adders.jsonl
jq -s '{cases: length, solves: map(.solves)|add, newton: map(.newton)|add, eta: map(.eta)|max}' out/adders.jsonl
```

The generator sends each deck to Mirch over stdin. At the typical
corner the inputs alternate 1 and 0 on A, with B its complement and
carry-in high. Each 8-bit and 16-bit chain uses a 0.7 V rail, a series
0 V current probe and 100, 10 or 1 µΩ resistance. The script checks
every sum bit and the carry against their expected rails within 70 mV,
and reports the measured backward error and solve counts for each case.
Use the same command with an earlier executable to compare revisions.
All 18 sums should be zero with carry high. The largest sum voltage was
0.516 µV and the smallest carry voltage 0.69999919 V (rounded outwards).

| Linear solver | Solves | Newton iterations | Worst componentwise error |
|---|---:|---:|---:|
| 23a2f1d | 7,631 | 4,197 | 9.875 × 10⁻¹¹ |
| Local corrections and pivot retries | 4,263 | 4,191 | 8.000 × 10⁻¹³ |
| Including the DC contact and bias changes | 4,245 | 4,180 | 8.000 × 10⁻¹³ |

Individual solve counts reached 1.138 per Newton iteration. In six
alternating CLI runs the 16-bit 28t_out 100 µΩ median went from
288 to 276 ms. An 8-bit alt_rail 50 ps BDF transient went from
380 to 384 ms even though solves fell from 2,131 to 1,994. BDF
also solves for a projected defect on each attempted step. Its worst
error still reached 9.97 × 10⁻¹¹. These timings include process launch,
loading and JSON consumption on a shared machine. No general speedup
follows from the reduction in solves.

### When is the whole sum ready?

[ripple.py](ripple.py) reuses the 28t_out network for a transient test
with a 100 µΩ feed, a 1 fF load per sum bit and complementary operands.
The 10 ps carry ramp crosses half the rail at 25 ps. Allow twice the
pulse width and simulation interval for the 16-bit chain. Use the
all-corner process prepared above and the [optional reference
build](../../docs/references.md#build-ngspice-47) for the last command.

```sh
export MIRCH_THREADS=1
python3 tests/linear/ripple.py --process out/fins --bits 8 16 --case timing charge reverse power --control std very
python3 tests/linear/ripple.py --process out/fins --bits 8 16 --case power --control very \
  --ngspice out/references/bin/ngspice-47 --ref-step .125 --ref-fine --timeout 600
```

Use `--cache DIR` if the process was initialized with a custom source
cache. Pass `--osdi FILE` to either replay to load a separate CMG
module. Each JSON line includes the selected method and wall time
for deck generation, a new process and result checks. Mirch runs with
`--generic --profile`. The reference exports traces, so its wall time
includes different work. `std` uses reltol 10⁻⁵ and vntol 10⁻⁸ V.
`very` tightens both tenfold.

- `timing` asks only for the 50% carry delay. `charge` adds probes to the
  same deck. `reverse` alternates which operand is high and drops carry-in.
  `power` ramps all high inputs and the supply over 50 ps, then delays
  the carry pulse by 400 or 800 ps. Start measurement at that offset.
  The 8-bit carry already crosses 350 mV during startup at 39.68 ps.
- With probes, check the initial and captured words. A valid output
  must enter and stay within 70 mV of its rail through 5 ps before
  the opposite ramp. Check integrated KCL through the end of the run.
  The only paths to ground are the sources and the sum loads, so
  Σ∫I(source)dt + 1 fF × ΣΔV(sum) must vanish within 0.2 aC per bit.
- Compare times within 50 fs and supply charge within 1 aC per bit
  across requested controls, methods and the optional reference.
  A discrepancy or missing measurement fails the replay.

Measured from the input crossing on `0d0c0a0`, TT, automatic BDF, `std`.
The second number includes the last sum bit and the carry settling.

| Case | 8-bit carry / word (ps) | 16-bit carry / word (ps) |
|---|---:|---:|
| charge | 138.510 / 163.581 | 282.509 / 307.580 |
| reverse | 159.993 / 184.970 | 325.185 / 350.161 |
| power | 136.538 / 161.336 | 279.099 / 303.933 |

The DC-start deck failed to establish an operating point in our
ngspice 47 KLU run. Compare only `power` to the same ramped experiment
in ngspice. The change in initial conditions shifts the answer by
picoseconds. With Gear order ≤2, a 0.125 ps ceiling, reltol 2 × 10⁻⁷ and
chgtol 10⁻²² C, ngspice gave 136.540 / 161.339 ps and
279.103 / 303.938 ps. Both engines use the same CMG module.
This checks the numerics and event interpretation on a predictive model.

### Asynchronous operand changes

[skew.py](skew.py) exchanges 0101 and 1010 while carry-in glitches on
a four-bit adder. Each operand bit has an independent launch time.
Coupling from sum to carry and unequal loads let a narrow pulse reach
some stages and miss others. Check the same arithmetic word at startup
and after the bus settles. Report each output's extremes and mean as
well as both endpoints. The 5 fF rail capacitor and internal coupling
cancel from the integrated KCL check.

```sh
MIRCH_THREADS=1 python3 tests/linear/skew.py --process out/fins --seeds $(seq 0 35)
```

These seeds pair TT, FF and SS with 4, 20 and 0.8 ps edges respectively.
Use `--slew .8` to hold that variable fixed across corners. With seed 2,
`0d0c0a0` exhausted 8,500 BDF steps at 7.000078 ps, just past launch
at 7 ps. Reproduce the limit by substituting
`.tran to=500p maxstep=1p maxsteps=8500` for the positional card.
On `00e080a` all 36 default-control runs finished. The worst logic error
was below 0.40 µV and charge imbalance below 0.055 aC. Reversing only
the [directional predictor](../../models/bsim4/workers.md)
change (`69f4123` under `src/`) moved any reported voltage by at most
63 nV and any source charge by under 0.00050 aC. This comparison checks
sensitivity to the predictor. A common error in both runs can survive it.

To stress a tighter solve, add `--control very --seeds 2 9 10 --slew .8`
in place of the default-control seed sweep. Seed 2 alone exceeded a
60 s timeout on `00e080a` despite passing at the looser setting.
With the [compact charge quadrature](../bdf/README.md) change in
`95ec7e9`, a combined build completed all three 500 ps runs in
7,291, 6,407 and 7,397 BDF steps respectively. The largest endpoint
error was 0.285 µV and the largest integrated imbalance 1.07 × 10⁻²² C,
rounded up. Seed 2 drew 14.62645 fC from the supply. An explicit
SDIRK2 check on that case gave 14.62655 fC in 180,328 steps.
