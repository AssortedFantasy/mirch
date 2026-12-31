# Consolidated circuit checks

The external archive for `e0ede08` lists 38 circuit and analysis reports
and 11 performance or interface observations. Count each numbered report
once, even when it includes several commands. Of the 38, **29 now run
and nine remain unresolved**. Three of the 29 already completed on the
baseline here (01.09–11). The channel tests use legal subcircuit names.
Several observations in the original shell harness print “REPRO” even
when the measurement improves.

Run these opt-in checks from the repository root. The first needs only
the core. The others use the [BSIM4 build](../../docs/models.md).

```sh
python3 tests/consolidated/channels.py out/mirch --jobs 1
python3 tests/consolidated/replay.py out/mirch-models --jobs 4
python3 tests/rf/gate_mixer.py out/mirch-models
python3 tests/transient/compact_feedback.py out/mirch-models
```

The [circuit replay](replay.py) keeps eight of the original inputs.
Cases 2 and 3 require the numerical refusal *and* separate runs with
a changed gate-current model. An unexpected success needs investigation.
The [channel replay](channels/README.md) keeps eleven source networks.
The rest of the checks live with their analyses or use earlier copies
of the same decks.

| Reports | What to check |
|---|---|
| 01.01–03 | [Differentiated constraints](../corner/README.md) recover 2π V on the current-driven winding. [Static bias](../../docs/history/transient.md#static-transistor-bias) survives a collector load and periodic replay. |
| 01.04, 03.02 | Replay 1. The buck averages 4.695984 V during startup. Its 5 µs [closed orbit](../../docs/shooting.md) averages 4.956484 V with 9.3514 mV ripple. Check volt-second and charge balance. The 25 ns restart is recorded. Contraction was not established. |
| 01.05, 01.07 | Replays 2–3. Both still give `E_NEWTON`. At the last accepted bias a single voltage bit changed a gate equation by about 8.8 or 0.94 nA. [Current reconstruction](../../models/bsim4/README.md) reduces cancellation. Choosing a different PIGCD changes the model. |
| 01.06, 01.08, 02.01–03 | [Switching bridges](../dc/README.md) and [winding drives](../bdf/README.md). Replays 4–5 check the two LLC versions. Tightening tolerances moves their outputs by several mV. The 10 V initial clamp is to ground, while the capacitor returns to an isolated secondary. |
| 01.09–11 | [Ronna 15, 16, 19](../ronna/README.md). The LCL example still takes about 12 s here. Its DC bias starts near 2 kA. |
| 03.01, 03.03–04, 07.07 | [Periodic tests](../pss/check.py) cover pulse tails and stationary noise. Replay 6 increases Wien phase-noise sidebands from 3 to 16 and refines the orbit. The 1 kHz result moves about 0.91%. The BSIM4 case uses frozen compact noise and retains the evaluator warning. |
| 03.05–07 | [Ronna 08, 28](../ronna/README.md) still exhaust the budget or fail to restart. Their probes drift between drive periods. [Quetta 12](../quetta/README.md) has no sustained quadrature swing in the longer control. |
| 04.01–04, 07.06 | [Quetta 09–10](../quetta/README.md), [two-tone mixers](../rf/gate_mixer.py) and [Quecto 08](../quecto/README.md). The Gilbert solve still stalls. Severe missing gate-current harmonics prevent accepting the other spectra. Faster diagnosis gives no new HB solution. |
| 05.01–05 | [Current controls](../../bench/gradients/README.md), [mutual flux](../magnetics/check.py), [line delays](../line/README.md), [conditional laws](../behavior/conditional.py) and [loop stability](../../bench/stb/README.md). Line derivatives use numerical reruns. Neither original stability circuit has a unique falling unity crossing. Both report null phase-margin gradients. |
| 06.01–08, 07.05 | [Off-grid and DC checks](channels/README.md) verify the emitted models. The six-port star fit went from about 22 s to 0.15 s locally. The archive's dotted labels for 06.02–08 cannot be used as native subcircuit names. |
| 07.01–04 | [BDF checks](../bdf/README.md) exercise automatic selection. Accepted steps fell from 450,921 to 33,940 for the Zeta, 348,289 to 43,092 for the sampler, 4,022 to 128 for the BJTs and 55,334 to 10,237 for the shunted winding. |
| 07.08–11 | Prescribed [ddt replay](../behavior/check.py) remains unsupported. Replay 7 checks the rejected rounded period and the exact period for 13.56 MHz. Replay 8 compares a hot [stream edit](../../docs/stream.md) to a fresh deck and checks recovery. [BJT base flicker](../../bench/noise/README.md#semiconductor-sources) uses total current, so AF = 1.2 need not give the same PSD as four independent devices. |
