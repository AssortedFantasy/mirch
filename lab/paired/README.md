# Would a better trim mode break boards already in service?

A factory tests a delay line in both modes. **75% pass in the original
mode and 87.5% pass in the new mode**. The factory kept both totals and
the complete bin histogram for every triple of resistors. It lost the
pairing between tests. Only passing boards shipped. How many could a
firmware change break?

```sh
make -s -j4 out/mirch
python3 -m lab.paired.trim --times
python3 -m lab.paired.trim --adaptive 2
python3 tools/test.py cli/paired
```

For a [million-segment bank](bank.md), a different representation checks
all possible counts with a cubic inequality. An error of just ten parts
per million in the production fractions can erase the entire guarantee.

The [example](trim.py) uses the [streaming client](../../bench/session/study.py)
and the Python standard library. The [population calculations](bounds.py)
run in the caller. All factory facts here are synthetic.

## Two lots the factory cannot distinguish

In the [test circuit](trim.mi), four installed segments stay the same
across a mode change. Each has a low bin of 95 Ω. In position order the
high bins add 10, 20, 30 and 30 Ω. The mode selects 20 Ω and 1 nF or
145 Ω and 750 pF. Ignore switch parasitics. After a 1 V step the
discharged output must reach 500 mV within the inclusive 280–322 ns window.

For total segment increment S in ohms, the times in ns are
`ln(2) × (400 + S)` and `ln(2) × 0.75 × (525 + S)`. All 32 Mirch
observations on the 5691704 core matched within 1 part in 10 billion.
Only **LLLL** and **HLLL** fail after the change. HLLL goes from
284.190 ns to 278.125 ns. It alone was good before and bad after.

| Equally likely assignments in a lot | Old passes | New passes | Loss among shipped units |
|---|---:|---:|---:|
| All eight assignments with an even number of H bins | 6 | 7 | 0/6 |
| All eight with an odd number | 6 | 7 | 1/6 |

Each triple is uniform in both lots. Specifying three bits determines
the fourth by parity. At most the entire 1/8 of new failures could have
shipped, so **0 to 1/6** is sharp. Independent fair bins predict 1/12.
An arbitrarily large independent sample would still miss the ambiguity.

## Which reading is worth keeping?

**Keep the direction of the original miss.** Only LLLL arrives before
280 ns. The lost fraction is exactly `(1/8 − P(old early)) / (3/4)`.
With ±0.005 absolute error on that reported population share, the widest
remaining interval is 1/75. This error concerns the reported fraction,
not the precision of the timing comparison.

A seemingly helpful alternative counts arrivals before 295 ns. That
separates the two lots above, and settles the question given uniform
triple histograms. With only uniform **pair** histograms it can leave
the full 1/6 gap. For example the odd lot and this equally weighted lot
both have 2/8 fast units and the same two yields. The second loses none.

```text
LLLL LLHH LHLL LHHH HLLH HLHL HHLH HHHL
```

## Use your own paired experiments

Give one row per possible unit. Columns are complete boolean events on
that same unit. A group of units can share one row if both the target and
the condition agree throughout. Other columns can then use a Python
`Fraction` for a known rate within the group.
Supply known population shares as fractions, decimal
strings, integers or pairs of inclusive limits. No independence assumption
or confidence interval is added. For a batch of a specified finite size,
the calculated mixtures may require more units than are available.

```python
from lab.paired.bounds import Population

rows = {
    "a": dict(sold=True,  fails=True,  early=False),
    "b": dict(sold=True,  fails=False, early=False),
    "c": dict(sold=False, fails=True,  early=True),
    "d": dict(sold=False, fails=False, early=False),
}
lots = Population(rows, {"sold": "3/4", "fails": "1/8"})
low, high = lots.bounds("fails", among="sold")
print(low.value, high.value, high.lots)
gap = lots.ambiguity("fails", among="sold", report={"early": "0.005"})
print(gap.value, gap.lots)
```

`bounds` returns two attaining populations. Leave out `among` for an
unconditional share. An inconsistent set of rates or an impossible
conditioning event raises an error. `ambiguity` returns **two** populations
with the largest possible gap after receiving the same new report.
Each reported event rate can be off by the specified absolute error.
For conditional questions the report also includes the exact fraction
selected, even if unknown beforehand.

For interrupted sweeps set the target flag to `None` on unresolved rows.
Use `lo, hi, todo = pending(rows, rates, "fails", among="sold")` from
[bounds.py](bounds.py). This temporarily allows both labels, even a mixture
within one unknown case. Its interval covers every consistent completion.
`todo` lists unqueried units used by either witness, largest combined mass
first. Resolve one and repeat. A failed solve leaves the flag unknown.
Only when both witnesses rely entirely on evaluated rows is the interval
proven sharp by this procedure. Equal endpoints alone can hide inconsistent
facts. The adaptive example needs 12 of 16 changed-mode runs with pair
histograms and all 16 with triple histograms. This heuristic can cost more
than simply running cheap cases.

## How to check the bounds

Let p be the unknown probability vector and d mark the selected units.
Use x = p/(d·p), so d·x = 1. A reported rate of event f in [a, b]
gives two rows `(a − f)·x ≤ 0` and `(f − b)·x ≤ 0`. Optimize the
mass on selected failures. For the value of a proposed test, introduce
two such populations with equal total scaled mass. Their reported rates
can agree exactly when their true shares differ by at most twice the
allowed error. Maximize the difference in selected failure mass.

The [small exact simplex solver](_simplex.py) returns the masses and
multipliers on the rows. The caller checks the witness, then checks that
the weighted row sum dominates the signed objective **on every unit**
with nonnegative inequality multipliers. At the witness the objective
must equal the multiplier on the normalization row. Inspect `prices`
for those terms. Lower bounds maximize the negative objective. Rational
arithmetic certifies the population calculation given the event table.
It cannot establish the physical completeness of that table or identify
an unknown process distribution from synthetic corners.
