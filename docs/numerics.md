# Numerical research

The [adaptive method](../tests/transient/README.md), [sparse factorization](../tests/linear/README.md)
and [DC checks](../tests/dc/README.md) are implemented. A 1 V source feeding
10⁻¹⁶ Ω and 1 Ω in series exposed a zero residual with a 1 A current error.
Physical current checks now complement the backward error of the assembled
matrix. The [counterexamples](../tests/cases/README.md) explain other
limitations of the numerical controls.

Find the cheapest way to produce a trustworthy circuit measurement. Use the [experiment contract](experiments.md) and [workloads](workloads.md) to set error budgets and controls before tuning. These are proposed experiments. Each can rule out an optimization.

## An adaptive transient baseline

1. Run the [RC step and its three scripted paths](experiments.md#first-experiment) in ngspice and Xyce, then in Mirch when available. Sweep maximum internal step and error tolerances independently. Keep stimulus breakpoints and measurement rules fixed. Where exposed, save the actual time grid before output interpolation and count rejections by cause.
2. Localize any error floor. Compare accepted voltages to the exact exponential at those same times. Then pass exact samples on that grid to the crossing detector. This isolates the timing error introduced by sampling and interpolation. Check source current separately for stale parameters or topology.
3. In Mirch, force a rejected step. Compare the retry with a run starting from the same accepted state and using the retry step directly. Check device history and scheduled events as well as the three measured outputs. Return the speed–error curves and a regression case for any divergence.

[ngspice already adapts its transient step](https://ngspice.sourceforge.io/docs/ngspice-46-manual.pdf#page=377). [Xyce also adapts and retries](https://xyce.sandia.gov/files/xyce/documentation/AppNote-GenExt.pdf#page=21). A faster controller must beat a tuned adaptive baseline. Equal step counts can hide very different errors.

## Can we beat KLU over a full Newton sequence?

Start with two contrasting traces, a switching inverter chain and a parasitic RC network driven by nonlinear devices. Capture a short interval spanning quiet, switching and recovery. For every attempted solve, retain the sparse pattern once per change, original values, right-hand side, time, step, Newton index, scaling, outcome and retry boundaries. Make capture opt-in and time production runs with tracing off.

Replay in order. Compare [KLU](https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/dev/KLU/Include/klu.h) with fresh pivoting against KLU with symbolic reuse and guarded numeric refactorization. Separate ordering, first factor, refactors and solves. Report total, peak memory, fill and retries. Compare one thread first, then scale threads separately.

For `Ax = b`, check the largest componentwise backward error `|b − Ax|ᵢ / (|A||x| + |b|)ᵢ` on the original system. Treat zero over zero as zero. Reject nonfinite answers. Include a case with unchanged stored sparsity but a failing pivot. For example, in natural order start with `[[2,1],[1,1]]`, then change the first entry to zero. The second matrix is invertible but the old first pivot fails. On suspect pivots or excessive error, retry with fresh pivoting and charge the cost. A small residual can coexist with large solution error. Cross-check ill-conditioned small cases at higher precision and rerun the circuit to detect changed Newton trajectories.

If refactors dominate, test fixed-pattern generated elimination with pivot checks. [CKTSO](https://github.com/chenxm1986/cktso#design-philosophy) provides a useful comparison. Its fast factorization can resume partial pivoting when a pivot fails, whereas ordinary refactorization retains the original pivots. Count code generation and find the reuse count that repays it. For passive blocks, test exact factor reuse only while the entire numeric block `G + αC` is unchanged. Vary the step to expose stale factors.

## Where can we skip work?

- **Local timesteps.** Sweep coupling and time-constant ratio independently in two RC branches. Compare a shared adaptive grid with [coarse coupled steps and fine active-region substeps](https://pure.tue.nl/ws/files/1927452/586005.pdf#page=4). Move the partition boundary to expose [interpolation sensitivity](https://pure.tue.nl/ws/files/2418057/586018.pdf#page=6). Check both waveforms, crossing count and charge exchanged across the boundary. Retry on a common grid if interface checks fail. Include synchronization and rollback time. Confirm on sparse and dense switching and converter ripple.
- **Batched simulation.** Following [TinySPICE](https://ieeexplore.ieee.org/abstract/document/6560682), compare GPU batches of independent sizing runs against parallel CPU runs. Sweep batch size, then vary topology by adding stages. Include preparation, transfers, divergent iteration counts and result collection. Report latency and valid results per second separately.

Limit a speed claim to the operating range where the scripted advantage survives repeated runs at matched error. Check cold starts, parameter sweeps and topology edits. Choose a sensitive circuit from another family to expose regressions. For device bypass, try a 1:1 current mirror at equal then unequal drain bias. Preserve the smallest counterexample when an event disappears, convergence worsens or a precision budget fails.
