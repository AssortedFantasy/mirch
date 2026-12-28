# A current kick at an unstable six-transistor bias

With the optional ASAP7 all-corner process, run both the default
integrator and projected BDF.

```sh
python3 tests/stability/retention.py out/process/asap7-corners
python3 tests/stability/retention.py out/process/asap7-corners --bdf
```

A 1 nA triangular current kick reaches its peak at 100 fs. At relative
tolerance 10⁻⁸ BDF proposes 10⁻²¹ s for its first step. On this scale,
subtracting two rounded terminal charges can swamp the actual motion.
At `47fcc29` shrinking the step 23 times eventually failed the linear
balance check at 1.42 × 10⁻³⁵ s. A square-root initial fraction alone
still failed during Newton iteration or at the next corner.

When a first solve at a current ramp corner fails, the OSDI path can
try one larger step bounded by 1% of the segment and the requested
maximum step. This proposal still has to pass every Newton, charge,
linear balance and local defect check. The failed attempt counts as
a rejection. Reversing the kick and cutting the step cap from 50 fs
to 5 fs tested the rate after the kick ended. At nominal bias, the
predicted one-pole growth rate was 4.68665198 × 10¹¹ /s and projected
BDF gave 4.68665152 to 4.68665202 × 10¹¹ /s. All three corners passed
the existing relative rate bound of 10⁻⁵. This comparison tests local
growth. The final state after a full write requires a separate test.
