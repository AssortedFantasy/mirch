# A million links, seven count classes and one disappearing guarantee

A two-terminal reference has a series string of N segments. Each is 99 Ω
or 101 Ω. On a random unit, choose one, two or three **distinct** positions
uniformly. Production data give the chance they are all high. We would
like to know the fraction of units within a resistance window.

Assume first the reported fractions are exactly 1/2, 1/4 and 1/8. Use
a window of less than `2√N` ohms from nominal. For **1,048,576** segments
the possible yield is **75% to 100%**. Keep the one-position count exact
and allow an absolute error of just 0.00001 in the pair and triple
fractions. Now the range is **0% to 100%**.

```sh
make -s -j4 out/mirch
python3 -m lab.paired.bank
python3 -m lab.paired.bank --high 1 .5 .5 --high 2 .24999 .25001 --high 3 .12499 .12501
python3 -m lab.paired.bank --segments 1024
python3 -m lab.paired.bank --segments 1024 --counts 481 543 --high 1 .5 .5 --high 2 .24999 .25001
python3 tools/test.py cli/paired
```

The [host script](bank.py) certifies yield from exact integer resistance.
For each count included in the linear program it also runs the
[equivalent load](bank.mi) at 1 V in Mirch and checks supply current
against 1/R within a relative error of 1e−12. Both million-link cases
used seven count classes. No million-node deck is simulated.
`--counts FIRST LAST` specifies an inclusive range of high-segment counts.
Each `--high J LOW HIGH` bounds the all-high share for J distinct positions.
Providing any of these overrides removes **all** default observations.

## Check the result without software

Let K count high segments. Then R in ohms is 99N + 2K.
The first observation gives E[K] = N/2. The second gives
E[K(K−1)] = N(N−1)/4. Therefore Var(K) = N/4. For N = 1,048,576,
failure requires a deviation of at least 1,024 from the mean. The
fraction failing can be at most the variance divided by 1,024²,
which is 1/4. Here are populations attaining both bounds.

| Distribution of K | Yield |
|---|---:|
| 1/8 each at 523264 and 525312, 3/4 at 524288 | 75% |
| 1/2 each at 523776 and 524800 | 100% |

For each count choose the positions of the high segments uniformly.
Both distributions are symmetric with variance N/4 and thus have
the required third moment too. Even knowing **every individual triple**
is uniform would admit these populations.

With the stated measurement error, use 1/2 each at 523264 and 525312
for zero yield, or concentrate at 524288 for full yield. To see why this
works, write the all-high pair rate as `1/4 + e`. The variance becomes
`N/4 + N(N−1)e`. For symmetric count distributions the triple rate is
`1/8 + 3e/2`. Both alternatives fit the errors. At 1,024 segments the
same pair error with no triple constraint only takes the yield floor
from 75% to 73.977%. Independent fair bins there predict 95.1071%
by summing binomial probabilities from 481 through 543.

## What changes for asymmetric windows or biased bins?

On a unit with K highs the fraction of all-high samples of size j is

```text
qⱼ(K) = choose(K, j) / choose(N, j).
```

This holds for any arrangement. The [population solver](README.md#how-to-check-the-bounds)
takes qⱼ as exact within-class rates. A witness assigns probability
mass to counts. Conversely every mass distribution can be realized
by sampling positions uniformly conditional on each count. These two
directions make the reduction exact for the pooled observations.

Start with a few candidate counts. An artificial class with all rates
at their allowed lower bounds makes this first problem feasible. Maximize
mass on real counts. If that mass cannot reach 1 even after checking
omitted counts, the measurements are inconsistent. Otherwise remove the
artificial class and solve for both yield bounds.

How do we check a million omitted counts? For either signed objective
the supporting inequality is a polynomial of degree at most three in K
that must dominate a constant on each side of the window and inside it.
Check each interval's endpoints. Any interior integer minimum also
requires the forward difference to change sign or vanish. That difference
is at most quadratic. Test the integers around its real roots using
integer square roots with a one-integer guard for rounding. Add violating
counts and repeat. Termination is finite because each failed check adds
a count. The number of iterations can depend on the data.

## A tap breaks the argument

Put one 101 Ω segment and two 99 Ω segments in the [divider](../../bench/fault/divider.mi).
Moving the high segment from first to second leaves the supply draw at
1/299 A and moves the first tap **from 198/299 V to 200/299 V**. A detector
at 2/3 V would switch. The [test](../../tests/paired/check.py) exercises
both permutations. A load at that tap could also change the supply draw.
The count model excludes internal observations, leakage paths, continuous
part variation and position-specific constraints beyond the supplied data.
