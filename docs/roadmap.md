# Mirch roadmap

[Build and run Mirch](../README.md), [follow one edge through the solver](tour.md)
or start with a [design decision](evidence.md). Check the [measured gains](results.md)
and [unresolved cases](integration.md) before choosing a speed target.

## Find an entry point

```sh
python3 tools/guide.py Q31
python3 tools/guide.py where src/ac_sensitivity.cpp
python3 tools/guide.py where E_HB_ORDER
python3 tools/guide.py where "point samples"
```

A [question ID](frontier.md) opens its evidence and next experiment.
Try [Q31](frontier.md#q31-what-would-a-script-need-to-recognize-the-same-edge-after-an-edit)
when two designs appear to switch in the wrong order. Run the guide without
arguments for broad topics or give it an ID from the table below.

Use `where` to find what to read and what to run. The error lookup above
shows where harmonic balance rejects a solution. Compare those checks with
the [RF tests](../tests/rf/README.md), run `python3 tools/test.py cli/rf`,
then ask [what two orders can both miss](frontier.md#q21-can-a-mixer-hide-a-spur-on-every-grid-you-tried).

A file name takes precedence over text matches. For a source file,
`Used by` lists direct includes of its header. For text, the guide favors
likely definitions and headings. Results are capped. Use
`git grep -n NAME -- src` for every occurrence of a symbol. The
[focused runner](../tools/testing.md) supplies the suggested checks.
Inspect a partial mapping with `python3 tools/test.py --why src/meter.hpp`.

## Where the evidence runs out

- [One SRAM read can flip a neighbor](../bench/sram/README.md).
  [How much of an array can stay asleep?](frontier.md#q06-how-much-of-a-memory-must-wake-up-for-one-write)
- [Loose settings got six bits right and two deadline decisions wrong](../bench/pdk/HELDOUT.md).
  [Which interval deserved a smaller step?](frontier.md#q01-can-a-deadline-choose-the-time-steps)
- [Independent receivers](../tests/regions/README.md) can rank a billion
  crossings. One coupling capacitor joins the regions. Can we still skip
  cycles when leakage or jitter breaks the repeating drive?
- [At 12 fF all six uniform switch sizes failed](../bench/pdk/SELECT.md#what-if-one-lane-has-a-longer-route).
  [Which candidate did the search omit?](frontier.md#q42-what-is-the-most-valuable-candidate-nobody-simulated)

Bring a circuit we missed, [challenge a hidden assumption](counterfactuals.md)
or draw an experiment with `python3 tools/challenge.py`. Keep the replay
command and revision. See [how to help](../CONTRIBUTING.md), [working
together](workflow.md), [cloud setup](cloud.md) and [agent prompts](prompts.md).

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

The [research index](research/README.md) covers longer-term experiments
in periodic analysis, model reduction and gradients. Keep setup instructions
in the [README](../README.md) and link results, including unsuccessful
trials, from the [question they change](frontier.md). Run
`python3 tools/guide.py check` for broken links and duplicate question IDs.
It also warns about experiment READMEs in `bench/` and `lab/` that a reader
cannot reach from the README or contributor instructions.
