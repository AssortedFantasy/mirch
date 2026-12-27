# Measuring speed at a specified accuracy

After the [offline build](../README.md), run
`python3 bench/rc/run.py --waveforms` to compare automatic and generic
Mirch. The [RC harness](../bench/rc/README.md) also supports ngspice
and Xyce. See [measured comparisons](results.md) or choose another
[workload](workloads.md).

## Go for light speed

How fast are we against the best competitor? How much work does the
answer itself require? A billion requested samples cost a billion writes.
Reporting one peak need not. State which bytes must move and distinguish
a proven lower bound from a hardware estimate.

For the first crossing in a coupled mesh, try bounding the probe voltage
over intervals. Discard intervals that exclude a crossing and refine the
earliest unresolved one. Challenge this with a [pulse](research/multirate.md)
that crosses twice between samples. Count the cost of constructing bounds,
checking eligibility and falling back. See [one bound covering every bit
history](research/histories.md).

## First experiment

Drive N identical parallel branches sharing only ground and an ideal
0 to 1 V step at time zero. Start with one 1 kΩ series resistor and a
grounded 1 nF capacitor. Set the initial voltage explicitly to 0 V to
prevent DC precharge. Run to 5 µs. A ramp needs a different reference.

Use the [charging solution](https://web.stanford.edu/class/archive/engr/engr40m.1178/slides/transient.pdf)
with τ = RC. Check each branch and the total delivered current.
The harness scores `i(V1)` into the source, the negative of delivery.

| Observable | Exact value | At 1 kΩ, 1 nF per branch | Absolute budget |
|---|---|---|---|
| First rising 0.5 V crossing | τ ln 2 | 693.147 ns | 1 ns |
| Output at t = 1 µs | (1 − exp(−t/τ)) V | 0.632121 V | 1 mV |
| Total current delivered at t = 1 µs | N × (1 V / R) exp(−t/τ) | N × 367.879 µA | N × 1 µA |

The harness tests its scorer with a missing crossing, a 2 mV error
and reversed current. Separately, `--waveforms` checks linear interpolation
on recorded grids. Refinement changes and interpolation errors on exact
samples must each fit a tenth of the budget. Try the [split capacitor](metamorphic.md)
before scaling up.

## Three scripted paths

| Path | Cases in order | What to watch |
|---|---|---|
| Cold | One branch, 1 kΩ, fresh process | Include startup and record cache conditions. |
| Parameter | R = 1, 2, 0.5, 1 kΩ with N = 1 | Include initial setup and record reuse. |
| Topology | N = 1, 2, 4, 1 with R = 1 kΩ | Include regeneration and rebuilds. Stale wiring can change source current while leaving voltage correct. |

Compare each batch with fresh processes running **the same sequence**.
Check every case against the reference, including the return to baseline.
Time externally from script launch through input generation, parsing,
elaboration, solving, result consumption and shutdown. Keep scoring and
reference generation outside the clock. Report latency and cases per second,
separating first and subsequent costs when visible.

## Evidence to keep

A quick probe needs a question, reproducer and observation. For a comparison
that could change a decision, keep the following with the experiment.

- **Prediction.** Fix case IDs, input and model hashes, effective parameters,
  stimulus seed, outputs, windows, interpolation, limits, timeout and reference
  independently. Without an analytic answer, refine tolerances and step sizes
  and cross-check independently. Mark unresolved disagreements inconclusive.
- **Replay.** Save the command, revision, local changes, build flags, versions,
  environment, resource limits, internal step controls and output sampling.
  Keep [historical results](history.md) separate from reruns. Explain changed
  criteria and preserve comparisons under both when possible.
- **Outcome.** Keep full per-case values, units, errors, elapsed time, peak
  memory and status. Distinguish unsupported input, timeout, solve failure,
  truncated output, nonfinite values, wrong or missing events and excess error.
- **Diagnosis.** Profile separately if tracing affects timing. Separate parsing,
  elaboration, bias, device evaluation, assembly, factorization, solves and
  output. Count accepted and rejected steps and Newton iterations.

## Decide whether a change wins

Sweep each engine's tolerances and maximum step independently. Interleave
repeated runs with equal resources and output requirements. Divide each
absolute error by its own budget. For each setting, plot median wall time
and spread against the **largest ratio** across all measurements, cases
and repetitions. A score ≤ 1 passes only if every required case completes
correctly. Retain individual errors and failure counts. Compare
the fastest passing settings at each common target. Withhold speed claims
when coverage shrinks or noise obscures the gain.

On failure give the case ID, value, limit, first known divergence and replay
command. Shrink failures into regressions. The [Xyce regressions](https://github.com/Xyce/Xyce_Regression)
and [ngspice tests](https://ngspice.sourceforge.io/quality.html) suggest
failure patterns to recreate in small circuits.
