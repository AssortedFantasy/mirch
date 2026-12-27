# Sparse edits in a trillion-section RC ladder

[The AC ladder comparison](../../tests/ac/README.md) expands every resistor
and capacitor. Here we change the input representation. One section repeated
N times, a map of replacements and K indexed probes suffice. This Python
experiment uses only the standard library. Run
`python3 lab/cascade/check.py` from the repository root.

For the [native CLI implementation](../../tests/ac/cascade.md), run
`out/mirch tests/ac/trillion.cir`. It embeds edited segments and loaded
taps in general AC networks. This standalone experiment also covers
log gains below the representable voltage range.

For a direct call in this directory, use

```python
from cascade import response

n = 10**12
x = response(n, 1000/n, 1e-9/n, 1e6, [0, n//2, n],
             edits={n//2: (100, 2e-10), n//2+1: (10, 1e-11)})
print(x[n].voltage, -x[0].current)
```

Drive node 0 at 1 V. Each section i has series R from i−1 to i, then a
grounded capacitor C. Arguments use Ω, F and rad/s. A replacement supplies
both R and C. An optional terminal `load` is a passive RC admittance in S.
The current at node i flows right into the remaining ladder, excluding its
local shunt. The source current entering its positive terminal is the negative
of the current at 0.

## Why this stays small

For a reciprocal two-port with transfer matrix `[[a,b],[c,d]]`, store the
input admittance Y = c/a with open load, output impedance Z = b/a with
shorted input, and log voltage transfer L = log(1/a) with open load.
Since ad − bc = 1, a downstream load U yields

- input admittance `Y + exp(2L) U / (1 + ZU)`
- log voltage gain `L − log(1 + ZU)`

Apply the first formula from both ends to combine adjacent blocks. Add the
second block's open gain in log form. Repeated doubling builds all binary
powers of the nominal section. Split at edits and probes, accumulate loads
backward, then propagate log gains forward. With M distinct cuts, the cost
is O((M+1) log N) time and O(M + log N) space since M ≤ N+1.
A full waveform over every node would still require N outputs.

For passive RC sections, the real part of ZU is nonnegative. This protects
the denominator from cancellation. A complex log1p keeps small terms, and
the log representation preserves attenuation even when ordinary transfer
matrix powers overflow. The `voltage` property raises if exp(log_gain)
rounds to zero. Read `log_gain.real` in that case. Intermediate attenuations
in reflected terms can still round to zero. No interval guarantees are
claimed. Inputs are limited to fewer than 2⁶³ sections, with positive
scalar quantities and ωC in [1e−60, 1e60] or exactly zero. This prototype
covers series R and grounded C only.

## Evidence and limits

The check compares small edited ladders with explicit KCL at every node,
including DC, near-DC and a complex load. At 10¹² sections, it independently
evaluates the closed-form voltage/current matrix powers for each unedited
run. The drive frequency is 10⁶ rad/s. Edits in the example change the far
voltage magnitude from 0.925663 V to 0.871470 V. Across eight probes the
maximum complex errors were 5.56e-16 V and 6.33e-19 A. Restoring the original
ladder restores its response. A separate stress case checks log magnitude
near −7.33e11 against the asymptotic form of the open-end solution.

One run of the 101-call loop measured 106 µs median (105–138 µs), including
rebuilding powers and reading every requested voltage and current. This
is an in-process calculation. It excludes interpreter startup, file I/O and
the reference. It requires a repeated-section input supplied by the caller.
Whether a simulator can recover this structure cheaply from a flattened,
nearly periodic extracted network remains open.
