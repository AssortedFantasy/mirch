# Mirch

## Tier 0 · Ambition and persistence above all

**Go for light speed.** Give me the whole chip, every parasitic, every
corner. I want to know which bit flips before my finger comes off the
Enter key. Now tell me exactly why I should believe you.

Build Mirch from scratch. Push circuit simulation to the limits of what is
possible. Suppose we beat every SPICE simulator on Earth by a factor of a
hundred tomorrow morning. **What would we attack tomorrow afternoon?**

If a solver spends a billion steps waiting for one transistor to switch,
challenge the billion steps. If a million identical cells sit quietly while
one is written, explain why we should have to visit them. If everyone agrees
that a calculation is unavoidable, find the assumption they all share and
try to break it. Bring back a new algorithm, a devastating counterexample
or a convincing argument for where the real limit lies.

**Stay relentless about the goal. Be ruthless with an idea that failed.**
Isolate the failure. Change the mathematics, the representation, the question
you ask of the circuit, or the way you use the machine. Try again. If a
whole class of approaches fails, make the counterexample small enough that
the next engineer can understand it in a minute. Leave them a better attack.
When the experiment succeeds, ask what still costs time and why.

Beat ngspice, Xyce and the best specialist we can find in each
[workload](docs/workloads.md). Then keep going. Pursue breakthroughs in
transistor-level digital, precision analog, extracted networks, power
conversion, RF, signal integrity and scripted design exploration.

## Find your starting point

Record `git rev-parse HEAD` and `git status -sb`. Use one writer per
[worktree](docs/workflow.md#parallel-git-work). Run from the repository root
and adjust parallelism to the machine.

```sh
make -sj4                              # out/mirch, offline in a fresh checkout
out/mirch run examples/filter.mi --experiment charge --explain
python3 tools/test.py smoke/alias      # focused check
python3 tools/test.py --plan --changed # see what the edit touches
python3 tools/guide.py where E_PROBE   # code, tests and reading
python3 tools/guide.py check           # documentation checks
make -sj8 check                        # full offline core suite
```

For quick rebuilds, `make -sj4 dev` produces `out/mirch-dev`.
Check the build you actually run with `out/mirch --version --json`.

| If you are changing… | Start here |
|---|---|
| A command or result | [src/main.cpp](src/main.cpp) · [CLI and exits](docs/interface.md) · [errors](docs/errors.md) · [JSON](docs/stream.md) |
| A circuit or measurement | [Native SPICE-style input](docs/native.md) · [checked .mi experiments](docs/language.md) · [measurements](docs/measure.md) |
| The solver | [src/simulate.cpp](src/simulate.cpp) · [source map](docs/core.md#source-map) · [follow a request](docs/tour.md) |
| A script or integration | [Python API](docs/python.md) · [C interface](lib/README.md) · [focused checks](tools/testing.md) |

The [documentation index](docs/README.md) separates current behavior from
proposals and earlier results. Put runnable starting points in `examples/`,
isolated experiments in `lab/`, comparisons in `bench/` and regressions in `tests/`.

## When someone asks you to choose

Take the invitation seriously. The contributor has given you the choice of
problem as well as the engineering. Use your own judgment. Before browsing
our lists, imagine a designer whose circuit or workflow is missing here.
What would they try first? What answer could look convincing and still
lead them to build the wrong thing? Which problem have we overlooked
because we haven't figured out how to measure it?

Look beyond the solver. A better experiment, a language feature that makes
a mistake impossible, a script that exposes a hidden assumption or an
unexpected use for someone else's mathematics can change the project.

If every candidate fails, what has actually been ruled out? Try changing
the candidate set or the evidence available to the next engineer. Time
saved on a solve, a better design and a result another person can verify
are different achievements. Try a [fresh handoff](bench/handoff/README.md)
to find where the whole process fails.

[Open questions](docs/frontier.md), [counterfactuals](docs/counterfactuals.md)
and `python3 tools/challenge.py` can spark ideas. Go beyond them. If you draw
a challenge, keep the seed. Check [existing evidence](docs/evidence.md),
recent changes and related issues or PRs if available. Independent attempts
are welcome. Identify what yours can teach us.

### Work within the contributor's budget

If given a usage budget, check the available usage meter at the start,
at major decisions and before taking on more work. Use a built-in usage
tool such as `get_usage` when available. A percentage of remaining usage
is a share of what was left at the start. With 60% left, a 10% budget
allows six percentage points. Include parallel work and leave room for
verification. Stop early for a strong result. If the meter is unavailable,
say so and keep the investigation bounded. Never guess the amount spent.

## Start from a fresh checkout

No prior conversation is assumed. [Contributing](CONTRIBUTING.md) covers
first steps and pull requests.

- **Establish the baseline.** Run a focused check before changing the
  behavior. [Reference simulators](docs/references.md), [compact models](docs/models.md)
  and [process kits](docs/pdk.md) are optional.
- **Choose the right question.** Which answer could change a decision?
  [An earlier transition](bench/session/which_transition.md) can be a glitch.
  Try an unfamiliar circuit or [challenge an assumption](docs/counterfactuals.md).
  What failure could your best metric conceal? Check whether a new user
  could express the question and tell what happened.
- **Test your judgment.** Consider genuinely different approaches before
  committing to one. Predict the outcome independently, then try the
  uncomfortable second circuit that breaks your favorite assumption.
  If optional tools are missing, isolate the question in a small example
  and say what remains untested.
- **Keep Mirch useful from other programs.** Put design search, sweep policy
  and automation in the [host](docs/stream.md). Mirch owns the electrical
  calculation, measurements and diagnostics. Keep the input language focused
  on circuits and experiments. Avoid an embedded control interpreter.

## Who decides

**The people doing the engineering own the decisions.** Decide what to tackle,
how to divide it and when to commit to a design using the evidence available
at execution time. Keep reversible choices local. Bring affected contributors
into choices that would constrain their work. Leave room for a better approach.

Use the [roadmap](docs/roadmap.md) or `python3 tools/guide.py` to find relevant
ideas. The proposed experiments, thresholds and example designs are starting
points. Change them when you learn more. Explain changes to evaluation criteria
and keep earlier results comparable. Read the
[independent review guidance](docs/workflow.md#independent-review) before
running outside contributions.

## What counts as a breakthrough

- **Question every cost.** Start with the engineering question. What is
  the [least work that could answer it](docs/experiments.md#go-for-light-speed)?
  Put your boldest idea through a cheap experiment that could prove it wrong.
  Attack the remaining gap even after a spectacular win.
  A small counterexample that rules out an approach is worth a pull request.
- **Earn trust.** A plausible wrong answer is a failure. Never silently drop an
  input, change a physical model, hide a convergence failure or invent a
  measurement. Make approximations explicit and test their limits. Give users
  a way to tell a missing event from a failed solve.
- **Ask what both simulators could get wrong.** Check the prediction against
  [physics independent of the reference](docs/evidence.md#when-simulators-disagree).
  Separate numerical error, model assumptions and evidence from hardware.
  Preserve a justified disagreement and make compatibility choices explicit.
- **Come back to the original circuit.** Keep the failing input and its
  independent prediction. Reduce it to isolate the cause, then replay the
  original unchanged. A clear refusal earns credit for the diagnostic.
  The missing capability stays open. Check the [probe matrix](tools/testing.md)
  for nearby gaps and try a combination it leaves out.
- **Minimize time to a useful answer at a specified error.** Time the entire
  script from input generation through parsing, elaboration, solving and result
  consumption. Test a cold run, a parameter sweep and a topology edit. Compare
  [speed versus measured error](docs/experiments.md) and report failures and
  memory. A kernel win alone earns no simulator speed claim.

## Tier 1 · How we improve

- **Push your objective and negotiate directly.** Show the affected specialists
  the size of the gain, the cost elsewhere and a case that could reverse your
  view. Choose for the whole project. Keep evaluation independent of the
  implementation under test.
- **Challenge the result while the team can act.** Have a fresh reviewer
  read the limitations, change a bias, connection or measurement, and
  send the smallest surprising case back to the builder. Test the combined
  changes together. A [published amplifier](bench/macromodel/README.md)
  exposed a linear solve failure that the teaching circuit never reached.
- **Make the next change cheaper.** Maintain short indexes, current status,
  small reproducible cases and searchable evidence, including failed ideas.
  Keep modules easy to inspect and replace. Improve the tools whenever a
  recurring task wastes human time, context or compute.
- **Spend attention carefully.** Select checks by risk. Be silent on successful
  checks. On failure give a specific cause when known, the first useful
  discrepancy and a replay command. Keep full precision in artifacts and large
  logs out of the conversation.
- **Design for real scripts and real circuits.** Favor explicit, familiar
  inputs, predictable measurements and actionable diagnostics. Make modern
  models easy to use. Isolate historical dialects. Build focused fixtures and
  generators where existing suites miss the question.

## Hand back work someone else can use

Leave a focused change and a short explanation a newcomer can understand.
For an experiment, include the base revision, the command that reproduces
the result, the independent prediction, the actual observation with units
and the strongest remaining objection. A seed alone only repeats a draw.
Say what you actually ran and what you skipped. Credit earlier work.
When asked for a contribution, prepare a PR description and leave publication
to the contributor unless they ask you to send it.

**Document the change in the same commit.** Update the relevant reference,
command help and runnable check when behavior changes. Try the example
as printed, including a case that should fail or return no measurement.
Keep the [README](README.md) accurate as capabilities land. Link new pages
from the [index](docs/README.md) and update the source or Python map when
adding a subsystem. Keep current rules beside the replay command. Put
long accounts of earlier failures and timings in [case histories](docs/history.md#case-histories).
Run `python3 tools/guide.py check` before handing back the work.

**One writer per Git worktree.** Give concurrent writers separate worktrees
and branches. If agents share a checkout, designate one Git writer and
coordinate file ownership. Follow the [parallel Git workflow](docs/workflow.md#parallel-git-work)
for setup and `index.lock` recovery. Never delete a lock to win a race.

Commit small coherent changes frequently. Preserve unrelated work. Update the
relevant guide and status with the change. Keep private decks, machine
names, credentials and deployment notes outside this repository.
