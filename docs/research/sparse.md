# How much of an LU factorization must change?

[Sparse solve checks](../../tests/linear/README.md) expose how ordering changes update cost.

Test whether the cost of updating a circuit Jacobian is better predicted by the number of changed devices, the rank of the change or the fraction of factor columns that depend on it. Compare against the fastest passing [KLU replay](../numerics.md) including its reuse paths.

## Three nodes, four updates

Connect L–C–R with two 1 kΩ resistors. Ground each node through another 1 kΩ. Inject 1 mA into C. The conductance matrix in mS has diagonal `(2, 3, 2)` and adjacent entries −1. Eliminate L and R first, without scaling or permutation beyond this ordering. Restore the base after each trial.

| Change from base | Exact voltages (L, C, R) in V | Affected elimination pivots |
|---|---|---|
| None | (1, 2, 1) / 4 | Initial factorization |
| Double injection | (1, 2, 1) / 2 | None |
| Add 1 mS to C’s shunt | (1, 2, 1) / 6 | C |
| Add 1 mS to L’s shunt | (2, 6, 3) / 13 | L and C |
| Add 1 mS to every shunt | (1, 3, 1) / 10 | L, R and C |

Each single-shunt edit has rank one. Even the edit affecting only the last pivot changes **all** voltages. Repeat with C eliminated first to expose fill between L and R.

## Challengers

- **Partial refactorization.** Recompute only columns reachable from changed entries through [factor dependencies](https://doi.org/10.1109/TPWRD.2025.3574482). Include any changed scaling in the dependency set. Compare against a generated full refactor with the same fixed pivots. Expect generated arithmetic to win when updates spread widely and compilation amortizes. Count dependency tracking, compilation and recovery from pivot failures.
- **Rank-one correction.** For shunt change `d` at node `i`, solve `Az = eᵢ` with the base factors. Correct the base solution `x` for the current right-hand side by [Sherman–Morrison](https://doi.org/10.1214/aoms/1177729959), giving `x − z d xᵢ / (1 + d zᵢ)`. Charge for the extra solve and storage. At C, `zᵢ = 0.5 kΩ`. An active test stamp of −2 mS makes the denominator zero. Require a singularity diagnostic. Approach this value from both sides and retry suspect updates with fresh pivoting.
- **Supernodal LU.** Compare [SuperLU’s dense block operations](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1995/5830.html) on wide mesh separators against [Basker’s threaded sparse factorization](https://arxiv.org/abs/1601.05725) on low-fill traces. Record supernode widths and thread scaling. Drop dense packing where it costs more than the arithmetic saved.

## Decision experiment

Replay [multiplier activity](activity.md) and [coupled ladders](extraction.md). Measure update rank offline on small traces. Compare predicted and observed work across orderings. Freeze selection rules before testing unseen widths, step sizes and activity patterns. Reject stale answers or failed backward-error checks.

If solves and factors take 20% of script time, even a 4× improvement there saves only 15% overall before overhead. Require a reproducible [whole-script gain](../experiments.md) at matched error. Compare engineering effort and time saved with the next largest bottleneck before expanding the winning method.

## Can exact power-of-two scaling remove refinement?

Consider one elimination with identical pivot rows and operations before
and after scaling. Multiply row i by 2^rᵢ and column j by 2^cⱼ. At pivot
k the multiplier picks up 2^(rᵢ−rₖ), and the pivot row entry picks up
2^(rₖ+cⱼ). The product has the same factor 2^(rᵢ+cⱼ) as the entry it
updates. Correct rounding commutes with this shift while the operands
and results stay normal or zero. Induct over the remaining entries and
the triangular solves, scaling the right side by the row factors and
undoing the column scale on the solution. The original residual sees
the same rounded answer.

A local check on `92a4a83` used 80 trials each at n = 4, 80 and 400.
Set the diagonal to one and populate the nearest two neighbors on each
side with −(1 + k/1000)/64. For each row draw its right side first
(u/1024) and then draw each off-diagonal k in ascending column order.
Use successive outputs of one `std::mt19937_64(713)` modulo 1024 and
1000 respectively. Solve each system with and without multiplying every
row and its right side by 2^(30−|i mod 120−60|), indexing from zero.
All 240 pairs produced identical solutions and reported backward errors.

An equilibration experiment should report which pivots, operations or
exponent limits changed. The [scaled pivot test](../../tests/linear/test.cpp)
shows a case where a different pivot really does recover lost information.
