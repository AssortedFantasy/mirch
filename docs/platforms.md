# Replaying a circuit on different CPUs

Can a move from a workstation to an Arm server change a design decision?
At `66c6aa3`, all five Linux builds agreed on the 19 decks in the
[design suite](../bench/unfamiliar/README.md), including one absent
crossing. Across 91 numerical measurements, the largest spreads by unit
were 2.80 µV, 0.123 fs, 1.36 zC and zero degrees, rounded up. The largest
voltage spread was the **minimum** supply voltage under a damped PRBS load.
Repeat with a finer grid before acting on a margin that small.

## What runs where

| Platform | Build | Checks |
|---|---|---|
| Linux x86-64 | [Core and optional models](models.md) | Offline CI on pushes and PRs. The larger checks below run separately. |
| Linux AArch64 | [BSIM4 and native OSDI modules](models.md#linux-arm64) | Same core CI. Tests exercise NEON kernels and [compensated residuals](../tests/linear/README.md#end-to-end-measurements-on-arm). |
| Apple Silicon | [GNU Make and GCC 15](../tools/testing.md#apple-silicon) | Experimental. Selected core suites and a separate [BSIM4 relocation check](models.md#apple-silicon) on main. OSDI requires Linux. |

The five Linux builds used Neoverse N1 and V2, Xeon Platinum 8581C,
EPYC 7B13 and EPYC 9B45. All used GCC 13.3 except the 9B45 with GCC 14.2.
Use native modules for each architecture. Compare the model source
revision and options before comparing results. The binaries will differ.

## Reproduce the comparison

Prepare a [mixed solver](models.md) and a compatible CMG 111.2.1 module.
Use one JSON output per build. Keep the decks and analysis settings fixed.

```sh
python3 bench/unfamiliar/run_suite.py --mirch out/mirch --osdi "$OSDI" \
    --out run.json --jobs 4
# After collecting each run under a distinct filename
python3 bench/unfamiliar/compare_runs.py arm.json intel.json amd.json
```

The checker compares input digests, units, result sets, missing events
and predicted decisions. It reports absolute spreads by unit. Choose a
margin for the measurement you care about. Use one job for timings.

| Additional check | What to look for |
|---|---|
| [ASAP7 logic and supply connections](../examples/asap7/README.md#check-logic-and-global-supplies-across-corners) with `--exhaustive` on the logic driver | At `66c6aa3`, all 190,272 vectors passed on each CPU. Worst rail error was 0.359 mV. Of 96 transient comparisons the extracted SRAM-flavor flop at SS missed **both** requested crossings with either rail connection. |
| [Reference translation](../bench/pdk/README.md#does-the-ground-reference-change-the-answer) | At `655c040`, 5,040 trials per CPU covered 14 public kits, 30 corners and three temperatures. A 1,440-case BDF run moved isolated circuits as far as +800 V. Check rail differences and net current or charge at the sole reference. |
| [32-bit multiplier](../bench/pdk/MULTIPLIER.md) | Check all 64 output voltages against integer arithmetic. Nine cold starts per CPU test bias convergence, leaving switching behavior open. |
| [Carry and charge](../tests/linear/README.md) | At `655c040`, with `--control very --case timing`, the 8-bit and 16-bit delays rounded to 138.510 ps and 282.509 ps on all five CPUs. Accepted steps varied from 3,396 to 3,398 and 6,427 to 6,429. |

These runs exercise different compilers, evaluation paths and rounding.
All five still share solver code and compact equations. Compare against
[physical predictions and independent controls](evidence.md) before
drawing conclusions about a circuit. Keep the revision with the results.
In particular, the mixed charge gradient check at `655c040` exposed
cancellation in the finite difference. [Refining the two forward
trajectories](../tests/gradients/shared.md) resolved it.
