# Mirch documentation

Use these pages with the executable built from this checkout. For an
installed copy, check `mirch --version --json` and `mirch COMMAND --help`
first. [Build and run a filter](../README.md#build-and-run) or
[try a design problem](showcase.md).

## Run a circuit

| I need to… | Start here |
|---|---|
| Read a SPICE file | [Native syntax](native.md) · [ngspice import](../tools/import_spice/README.md) · [hierarchy](hierarchy.md) |
| Specify units or reuse a design | [Checked .mi language](language.md) · [model imports](language.md#reuse-model-cards) |
| Pick a device or process | [Device cards and behavioral sources](devices.md) · [compact builds](models.md) · [PDKs](pdk.md) |
| Check process spread or mismatch | [Sampling scope](native.md#choosing-the-sampling-scope) · [Seeded studies](stream.md#repeat-a-statistical-sample) |
| Choose the initial state | [DC bias](bias.md) · [transient controls](transient.md) · [DC sweeps](native.md#dc-source-sweeps) |
| Measure a waveform or frequency response | [Probes, windows and status](measure.md) · [trace files](trace.md) · [plot](plot.md) · [VCD](../tools/vcd.md) |
| Check an amplifier or oscillator | [Loop gain and margins](stability.md) · [PSS, PAC and noise folding](shooting.md) · [HB](native.md#more-cards) |
| Connect a measured or extracted network | [S-parameters and channels](ports.md) · [SPEF wiring](spef.md) · [Die-to-die links](spef-assembly.md) |
| Automate runs | [CLI and exit codes](interface.md) · [JSON and streams](stream.md) · [Python](python.md) · [C library](../lib/README.md) |
| Compare edits | [Step sweeps](step.md) · [sensitivities](sensitivity.md) · [requirements](comparison.md) · [sampled feedback](feedback.md) |
| Explain a missing result | [Diagnostics](errors.md) · [statistics](stream.md#run-statistics) · [verification limits](integration.md) |

## Work on Mirch

Follow a [single request](tour.md) or find the [source file](core.md#source-map).
Read [device equations](physics-ir.md), [numerical methods](numerics.md)
and [test selection](../tools/testing.md) for implementation details.

| Directory | Put this here |
|---|---|
| `examples/` | A starting circuit or script a user can adapt, like [the filter](../examples/filter.mi) |
| `lab/` | A small experiment to isolate an idea, like [two indistinguishable loads](../lab/observability/README.md) |
| `bench/` | A repeatable comparison with evidence, like [session reuse](../bench/session/README.md) |
| `tests/` | An automated correctness check, like [AC grid endpoints](../tests/ac_band/README.md) |

[Contribute](../CONTRIBUTING.md) · [Workflow and review](workflow.md) ·
[CI](ci.md) · [Cloud setup](cloud.md) · [Agent prompts](prompts.md) ·
[Release checklist](../packaging/RELEASE.md)

## Evaluate a result

[Experiment design](experiments.md) · [Metamorphic checks](metamorphic.md) ·
[Reference simulators](references.md) · [Platform comparisons](platforms.md) ·
[Evidence by decision](evidence.md)

For open problems see the [roadmap](roadmap.md), [workloads](workloads.md),
[frontier](frontier.md) and [counterfactuals](counterfactuals.md).
The [research index](research/README.md) collects proposals and design studies.
Use [case histories](history.md#case-histories), [earlier results](results.md),
[core measurements](core-results.md) and [design trials](design-trials.md)
to reproduce earlier work. Their timings and limitations belong to the
versions tested.
