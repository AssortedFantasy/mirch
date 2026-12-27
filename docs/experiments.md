# Measuring speed at a specified accuracy

How long does a script wait for usable answers? Measure that first. Use profiles to explain the result. The [RC harness](../bench/rc/README.md) implements the first experiment. The [results](results.md) compare several families on a common build.

## Go for light speed

Ask two questions. How far ahead of the strongest alternative are we? How far are we from the least work that could possibly answer the question? Keep asking the second after the first gets boring.

Suppose the user wants the first threshold crossing in a coupled mesh. Try to bound the probe voltage over entire intervals. Discard intervals that cannot contain a crossing and refine the earliest unresolved one. Break the method with a [short pulse](research/multirate.md) that crosses twice between samples. Charge for building the bounds and for every fallback. A million steps in the fastest existing solver says nothing about how many this question requires.

Separate a limit imposed by the requested answer from one imposed by our method. Writing a billion explicitly requested samples takes a billion writes to output slots. Reporting one peak does not. Even a hardware bandwidth estimate depends on which bytes really must move. State the assumptions, distinguish a proof from an estimate, and challenge the assumptions. See [one bound covering every bit history](research/histories.md).

## First experiment

Run the same RC circuit through ngspice and Xyce, then Mirch when available. Drive a 1 kΩ resistor with an ideal step from 0 to 1 V at time zero. Connect its output to a grounded 1 nF capacitor initialized to 0 V. Simulate through 5 µs. Specify the initial state explicitly so a DC solve cannot precharge the capacitor. A finite ramp needs its own reference.

For N identical parallel RC branches sharing only the ideal source and ground, use the [charging solution](https://web.stanford.edu/class/archive/engr/engr40m.1178/slides/transient.pdf) with τ = RC. Start with N = 1. Proposed absolute error budgets apply to every member.

| Observable | Exact value | At 1 kΩ, 1 nF per branch | Budget |
|---|---|---|---|
| First rising 0.5 V crossing | τ ln 2 | 693.147 ns | 1 ns |
| Output at t = 1 µs | (1 − exp(−t/τ)) V | 0.632121 V | 1 mV |
| Total current delivered at t = 1 µs | N × (1 V / R) exp(−t/τ) | N × 367.879 µA | N × 1 µA |

Score each branch against the formulas. Normalize source-current polarity. In a separate check, linearly interpolate the bracketing samples for each measurement and refine the output spacing until interpolation changes are below a tenth of each budget. Test the reader by injecting a missing crossing and a 2 mV error separately. Both must fail for the right reason. Add [metamorphic tests](metamorphic.md) before scaling up.

## Three scripted paths

| Path | Work included |
|---|---|
| Cold | A fresh process per case, including startup, parsing, elaboration, initialization and output. Record cache conditions separately. |
| Parameter changes | One batch with R = 1, 2, 0.5, 1 kΩ and N = 1. Include initial setup and record what each engine reuses. |
| Topology changes | One script with N = 1, 2, 4, 1 and R = 1 kΩ. Include regeneration and any rebuilds. Stale topology changes source current even when output voltage looks right. |

Compare each batch against fresh processes running its **same sequence**. Check every answer against the reference, including the return to baseline. Time externally from script launch through input generation, simulator shutdown and consumption of the last required result. Report total latency and cases per second. Separate first-case and subsequent costs where observable. Keep reference generation and scoring outside the clock. Next try transistor sizing versus chain growth and a precision current mirror from the [workload matrix](workloads.md).

## Evidence to keep

Explore cheaply. A quick probe can start with a question, a reproducer and a surprising observation. Use the following standard when a comparative claim will guide a decision.

- **Before comparing**, agree independently on the case ID, input and model hashes, effective parameters, stimulus seed, requested outputs, windows, interpolation, limits, timeout and reference. Without an analytic solution, check stability under tighter tolerances and smaller steps, then cross-check independently. Flag unresolved disagreements as inconclusive.
- **For each run**, save the revision, build flags, engine version, command, environment, resource limits, internal step controls and output sampling separately. Retain per-case values, units, errors, elapsed time, peak memory and status. Distinguish unsupported input, timeout, solver failure, truncated output, nonfinite value, wrong or missing event and excessive error. Never silently drop cases.
- **For diagnosis**, collect phase times and counters where available. Separate parsing, elaboration, operating point, device evaluation, assembly, factorization, solves and output. Count accepted and rejected steps and Newton iterations. Profile separately if tracing changes timings.

## Decide whether a change wins

Sweep each engine's tolerances and maximum step independently. Interleave repeated runs with equal output requirements and resources. Divide each absolute error by its own budget and take the maximum across all required measurements, cases and repetitions. Plot median wall time and spread against this score. Retain individual errors and failure counts. Compare the fastest settings meeting each common error target. A score ≤ 1 passes only if every required case completes correctly. Withhold a speed claim when noise obscures the gain or coverage shrinks.

Select one case, affected families or the full suite. Keep successful checks quiet. On failure print the case ID, observed value, limit, first divergence when known and a replay command. Store traces on demand. Shrink counterexamples into regression cases. Record negative experiments with their hypotheses and evidence. Mine [Xyce regressions](https://github.com/Xyce/Xyce_Regression) and [ngspice tests](https://ngspice.sourceforge.io/quality.html) for failure patterns to reproduce in small generated circuits.
