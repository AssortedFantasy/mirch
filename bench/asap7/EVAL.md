# When a settled inverter can reuse both stages

A constant input alone says little about the state of a transistor.
In the 5 fF [ASAP7 inverter](README.md), both contacts, the output
capacitor and the supply current can still be moving. Compare *every*
state variable, including private voltages, contact drops and branch
currents, before deciding whether the two SDIRK stages can be reused.

## Reproduce the check

After building the [solver and 107 model](README.md), run

```sh
python3 bench/asap7/eval.py out/asap7 out/mirch-osdi out/bsimcmg_107.osdi
```

The [driver](eval.py) tests the generated inverter, short and long
plateaus, an equivalent PWL drive, a sinusoid, 16 distinct fin counts
and a seven-case batch. In the control run a zero-valued PWL current
source disables reuse without adding an unknown. Compare the full
precision trace bytes for every single deck, step counts, retries and
measurements including integrated supply current. The batch alternates
short and long runs, resizes one transistor, undoes the edit, adds a
capacitor between the output and rail, then revisits the first case.

Add `--repeats 7` for median end-to-end timings with GNU time recording
peak solver RSS. To interleave a matched pre-change executable, append
`--reference /path/to/baseline`. The script rejects differences in any
measurement, accepted step count or rejection count. Use the same model,
solver options and error controller for both binaries.

## What gets reused

The pinned BSIM-CMG 107 evaluator in this mode has no simulator history
or explicit dependence on time. Restrict reuse to that model, R, fixed C,
DC current sources, and DC or piecewise affine voltage sources. Within
one flat source segment the same initial state and identical step width
give the same stage equations. A committed step that returns to its
starting state *bit for bit* already solved those equations. This includes
the signs of zero. The accepted state and scratch state swap after a
commit, so both endpoint systems still represent that same state.

The next attempt keeps the stage increments, charge differences and
endpoint systems, and restores the static current magnitudes before the
charge check. It repeats the error estimates, rounded KCL check, feedback
updates, time advancement and sampling. There is no longer step, inferred
settling tolerance or omitted trace interval. A different step width, a
source corner, a retry, a nonzero source slope or a projection rules out
reuse. Steps close to the resolution of absolute time also take the full
path because charge evaluation can depend on that resolution. The observer,
initial tangent and separate stage-charge mode take the full path. Extra storage is one current vector of node count, allocated
only when the complete state repeats.

## Cost and counterexamples

One interleaved seven-repeat run used the pinned TT cards and the same
5 ps maximum step in both builds. The baseline combined 5a1ebbc with
58a5df8. The candidate added only the stationary stage check. Wall time
in ms includes deck and card generation, launch, solve and JSON reading.

| Case | Accepted steps | Baseline Newton | Reused Newton | Baseline ms | Reused ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0.8 ns pulse | 5,398 | 31,359 | 31,347 | 140.87 | 141.60 |
| 5 ns example | 6,239 | 33,882 | 32,490 | 153.30 | 147.25 |
| 105 ns pulse | 26,239 | 93,882 | 32,505 | 393.60 | 154.70 |
| 16 distinct static devices | 201 | 608 | 44 | 11.16 | 4.93 |
| Seven-case batch | 62,156 | 292,516 | 226,135 | 1,220.61 | 964.91 |

All cases passed. Maximum solver RSS was 7,936 KiB in the baseline and
7,680 KiB with reuse. Shared-host variation is comparable to the small
5 ns difference, and the short case showed a slight slowdown. Most work
on both short runs is still in the transitions. The large benefit
requires exact repetition during a long plateau.

Two narrower approaches had limited returns. In the original 5 ns
example each transistor had only one immediate exact repeat among
33,883 calls. About 1,430 biases recurred including earlier calls,
almost all three evaluations apart. A larger per-device cache helped
long plateaus but still repeated every linear solve. Requesting only
residuals in a separate instrumentation run took roughly the same time
inside the pinned evaluator as requesting both residuals and derivatives.
Compiling fixed model selectors also left the expensive active equations.
The solver retains the standard module and all original card fields.
