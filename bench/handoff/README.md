# Can another engineer finish the job?

A simulation can be accurate and still leave a team stuck. Try handing an
unfamiliar circuit to someone who has never seen this repository. Give
them a requirement, the available parts, Mirch and its public documentation.
What do they manage to change? Can a colleague reproduce the change without
asking them a single question?

## Run the reset challenge

A board sometimes retains stale state after a supply interruption. The
[brief](reset/README.md) and [circuit](reset/board.cir) contain all the
design information. The existing measurements reflect the previous
engineer's choices. The specification takes precedence.

From a clean checkout, make an independent copy without the worked answer.
The copy includes the ordinary source, tests and documentation.

```sh
git rev-parse HEAD
trial=$(mktemp -d)
git archive HEAD -- . ':!bench/handoff/replay' | tar -x -C "$trial"
printf '%s\n' '[Read the reset brief](reset/README.md)' > "$trial/bench/handoff/README.md"
make -s -C "$trial" -j4
printf '%s\n' "$trial"
```

Give that directory to a new human or a fresh agent. Keep the previous
conversation and any proposed fixes out of their workspace. One possible
invitation is

> Solve the engineering problem in bench/handoff/reset. Use Mirch.
> Leave a change and a replay for the engineer who takes over tomorrow.

Give the next person the same starting files plus the handoff. Ask them
to check the proposal independently. For a harder test, have them choose
one realistic variation **before** seeing the proposed change. A failure
outside the original requirements tells you when to reopen a decision.
It does not retroactively invalidate the original brief.

## What happened on the first attempt?

Two agents started with separate source snapshots and the brief. The
first had the simulator and public docs. It looked up how to measure
extrema over a window in the tests. The second chose a stress case
before seeing the proposed fix, then reproduced the handoff from its
files alone. All 64 measurement rows matched byte for byte on the
same build. A change outside the brief exposed a hidden dependency.

After trying it, compare the [worked answer](replay/README.md) and
[independent check](replay/independent.md). The public replay also
tests a supply variation suggested by the first trial. The original
trial used a prebuilt binary and no Git history. It tells us about
one engineering handoff, without testing installation or comparing
agents.

## What to learn

The useful record might be a single surprising command. Did the engineer
notice a missing crossing? Did a familiar piece of SPICE syntax send them
looking in the wrong place? Did they try both supplied choices, then
mistake their failure for proof that no circuit works? Keep an example of
the first wrong turn and how the engineer recovered. Record task time,
simulation time, tool versions and any help given when they bear on a
comparison. Share public inputs and observed behavior. Leave private
sessions and proprietary circuits out.

For comparisons between tools, start each team from the same physical
problem and information. Account for translation and installation. Report
a failed handoff even if every circuit that ran converged. Separate the
quality of a design, the strength of the verification and how much effort
it took to get there. A single successful trial says little about the
next designer's odds.

Once a solution is public, treat the example as a regression. For a fresh
trial, bring a new problem or change an assumption that calls for a
different design. See [open questions](../../docs/frontier.md#engineering-handoffs).
