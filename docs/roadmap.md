# Mirch roadmap

**Current state.** [Build Mirch](../README.md) with a C++20 compiler.
Use [checked quantities and experiments](language.md), [SPICE-style decks](native.md)
and [host scripts](stream.md). Mirch runs DC, small-signal AC, adaptive
charge-based transients, [multiport scattering](ports.md), [sampled
noise](../bench/noise/samples.md) and [harmonic balance](../tests/rf/README.md).
Several solvers exploit circuit structure to avoid time stepping or repeated
work. [Trace one edge from the CLI into the solver](tour.md) or explore
the [core implementation](core.md), [combined compact models](models.md)
and [process adapters](pdk.md). Start with the [engineering questions](evidence.md),
[measured gains](results.md) and [unresolved cases](integration.md).

## What could become possible?

Can a designer explore an entire sizing tradeoff while dragging one control?
Can we skip a million quiet devices and still catch the one disturbed memory
cell? Could we find the first crossing of a receiver threshold on a coupled
bus without marching through time? Bring a stronger question if you have one.

The people doing the work decide how to break it up, what to build first and
which decisions to defer. Pick a consequential uncertainty and get evidence.
Combine, replace or skip the ideas below. A dependency is real when you can
name what would be missing if you tried the work now.

Want a starting point? Browse the [open research questions](frontier.md),
[challenge a hidden assumption](counterfactuals.md) or run
`python3 tools/challenge.py` to draw a problem. Save the replay command
and revision to give two people the same starting point. See
[how to help](../CONTRIBUTING.md), [cloud setup](cloud.md) and
[agent prompts](prompts.md).

## Where the evidence runs out

- **What can we safely ignore?** Narrow one pull-down in a
  [four-cell memory](../bench/sram/README.md) and reading a cell can flip
  its neighbor. How much of an array can we skip if nominally quiet cells
  leak, share supply impedance or differ by one device? Try to catch a flip
  that recovers before the final sample.
- **Which quantities need more accuracy?** A [comparator test](../bench/pdk/HELDOUT.md)
  got six final bits right and two deadline decisions wrong at loose
  tolerances. Could we refine only the parts of a trajectory that can change
  a requested answer? Try a pulse the first trajectory misses entirely.
- **Do shortcuts compose?** [Independent receivers](../tests/regions/README.md)
  can rank a billion differential crossings even with different clock
  phases. One coupling capacitor joins the regions. Can you still skip
  cycles when leakage or jitter breaks the repeating drive? Check which
  pulse arrived first and a failure in an unobserved region.
- **Can we ask the wrong question perfectly?** In a
  [routing bus](../bench/pdk/SELECT.md), replacing a shared select line
  with an ideal voltage changes which switch wins. What would help a
  designer notice the assumption in time? Try a circuit from a field
  that our [workloads](workloads.md) miss.
- **What survives the next edit?** Go beyond a [width sweep](../bench/session/sizing.md).
  Change a process corner, cross a model bin boundary, replace an included
  file, then undo. Can a host script tell which physical device changed
  and whether a frozen snapshot or the latest file supplied its parameters?
  Compare with fresh runs on the corresponding inputs.

See [working together](workflow.md) for moving from an idea to a test,
a negative result or an integrated change.

## Ideas

| Topic | Opportunity | One useful test |
|---|---|---|
| FRONTIER | [Explore open research questions](frontier.md) | Choose a circuit, propose two ways to answer the question and try to break your favorite. |
| WHATIF | [Look for a missing observation](counterfactuals.md) | Which two situations agree on everything tested and call for opposite decisions? |
| RUN | [Get a trustworthy result from a script](interface.md) | From a clean checkout, run a circuit and a malformed variant. Can the caller tell exactly what happened? |
| REF | [Make reference runs reproducible](references.md) | Run an identical physical problem in ngspice and Xyce. Record inputs, build, settings, samples and failures. |
| ORACLE | [Catch plausible wrong answers](metamorphic.md) | Change a capacitor or reverse a current sign. The checker should explain the fault and preserve other measurements. |
| RC | [Measure end-to-end performance](experiments.md) | Compare cold starts, parameter changes and topology edits at matched error. Repeat an old case to expose stale reuse. |
| DIALECT | [Make a deck hard to misread](research/dialect.md) | Try the same override in two spellings. Check legacy import, ambiguous units and missing crossings. |
| LANG | [Make the next change cheaper](design-trials.md) | How many places in the C++20 core must change to add a waveform? Keep runtime, diagnostics and portability in view. |
| CORE | [Represent device physics](core.md) | Change a charge law or integration rule. How many analyses need edits? Can a failed step leak state? |
| INFER | [Find what terminal measurements can tell us](../lab/observability/README.md) | Can two circuits that look identical at the port disagree on an internal threshold? Find a test that separates them. |
| SOLVE | [Handle difficult operating points](research/convergence.md) | Distinguish a cycling iteration from an unstable but correct solution. Try DC, small-signal and transient checks. |
| MODELS | [Make modern models easy to use](models.md) | Can a clean installation run a documented transistor example? Verify model revisions and process-card provenance. |
| PDK | [Bring an existing device library](pdk.md) | Change a process corner and a dimension. Which card did each device use? |
| ASAP7 | [Compare extracted logic with the schematic](../examples/asap7/README.md) | Can a pulse that switches the schematic disappear after extraction? |
| IR | [Test an explicit device law](physics-ir.md) | Where does the energy go when the charge changes at fixed voltage? |
| DEVICE | [Validate transistor equations](models.md) | Compare bias, charges, derivatives, temperature and bin changes in an isolated model or a circuit. Include bulk and multigate devices. |
| CELL | [Characterize real logic](research/pdk.md) | Explain a measured delay against a published cell table. Check both edges and energy. Contrast a precision current mirror. |
| CASES | [Test the breadth of the design](workloads.md) | Choose a neglected family. Build a small independent check and an adverse variant that could change an engineering decision. |
| TRACE | [Beat sparse solver baselines](numerics.md) | Replay correlated systems from a switching design and a parasitic network. Include pivot recovery, memory and setup. |
| SCALE | [Skip expensive work safely](numerics.md) | Vary activity, coupling or sweep size. Find the crossover after counting retries, data movement and output. |
| VERIFY | [Challenge a numerical result](../bench/verify/README.md) | Reproduce a decision with a different formulation. What model assumptions do the two checks share? |
| AUDIT | [Make the next contribution easier](workflow.md) | Ask a fresh contributor to reproduce a claim or locate a seeded fault. Fix avoidable delays and unclear diagnostics. |

Run `python3 tools/guide.py` for just the titles or add a topic such as
`TRACE`. IDs are lookup keys. The [research index](research/README.md)
includes optional experiments for all seven workload families, including
longer-term questions about periodic analysis, model reduction and gradients.

Keep current capability here and working installation instructions in the
[README](../README.md). Link findings and decisions from their subject pages.
Keep unsuccessful trials discoverable. Retire stale ideas as evidence accumulates.
