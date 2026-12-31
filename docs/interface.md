# Netlists and scripting

A script should be able to override one resistance, run a circuit and read one measurement without rewriting the netlist or parsing a log. Try the [checked circuit language](language.md) for explicit units and named experiments, or [native input and the batch interface](native.md) for SPICE-style decks. The rest of this page records design targets.

## One way to run

Use a single noninteractive command-line interface for individual circuits and sweeps. Keep loops and conditionals in the calling program. Provide no startup scripts, embedded interpreter or separate control mode.

- Accept explicit inputs, parameter overrides, analyses and output requests. Make it possible to check a deck and inspect the resolved circuit without solving it. Show the origin of each effective value on request.
- Resolve relative includes from the including file. Require an explicit base for relative includes from a stream. Repeat a run with decoy files in the home and working directories. Changing either directory must leave the resolved circuit and measurements unchanged.
- Keep successful checks silent. For a run, show requested results and brief timing, including simulated time per wall second for transients. Keep telemetry and diagnostics separate from machine-readable results. Make traces optional and allow queries by signal and interval.
- Give each case an ID and status. Return each requested measurement with its unit and status. Distinguish a missing crossing, a failed solve and an invalid deck. A required result missing in one case should yield a nonzero exit while preserving the other results.

Shared options may precede the command, follow it or follow the deck.
For example, `mirch --legacy run - --json` and `mirch run --json - --legacy`
both skip a title and read a SPICE deck from stdin. Keep a flag's operands
next to it. `mirch --experiment bias --mi run -` selects the checked
experiment named `bias`. The first positional argument can select a command.
Write `./run` for a file called `run`, or `./--json` for a file called
`--json`. For ordinary runs `--` ends option processing.

The selected command still validates the request. For example,
`--record-inputs` works with JSON inspection and `--record` with checks
and solves. Bias, noise and ports accept both record options on a circuit
deck. Their JSON records use the [stream schema](stream.md) and include
the selected analysis with its arguments in a full record. Ports cannot
record external `--network` files. Ports and noise return JSON by default. Use `--touchstone`
instead of `--json` for Touchstone export. A command that cannot honor an
option rejects it. Supply each trusted model library as `--osdi FILE` on
the command line, never in a stream row or deck. `compare` forwards one
trusted module and the selected dialect to both inspection and simulation.
Use `--text` or `--json` separately. A record requires JSON output.

When a solver command receives `--json`, even an option error before that
flag produces a JSON object on stdout. Read `error.code` and `error.message`.
A rejected request has `status=invalid` and `solve=not_run`. An analysis
failure has `status=failed` and `solve=failed`. These fields also apply to
`bias`, `ports`, `noise`, `skew` and `tolerance`. Use them to classify the
error because commands have different nonzero exit codes. A successful
bound calculation can still return a failing or unresolved `decision`.

If the first line of a native deck looks like a title and fails to parse,
Mirch suggests marking it with `*`. Only use `--legacy` if the file has
a title and needs historical scales such as `M` for milli. A native
`E_SCALE` diagnostic for `1nF` suggests `1n` and points to checked `.mi`
units. For `1MOhm`, choose `1Meg` for mega or `1m` for milli.

## First design trial

Compare [two proposed inputs and a partial result](research/dialect.md). Use
the SPICE sign convention for source probes. For a source V1 feeding a load
from its positive terminal, `i(V1)` is positive into that terminal and the
delivered current is `-i(V1)`.

Write the [RC experiment](experiments.md) by hand and with a generator. Put the voltage source on line one in native input. Select a legacy dialect explicitly for a second deck with a title followed by the source. Compare connectivity, initial state, current direction and measurements. Never retry invalid native input as another dialect. Confine vendor syntax to explicitly selected [model libraries](models.md) and legacy inputs.

1. **Familiarity.** Start with conventional device names, terminal order, ground `0` and probes like `v(out)` and `i(V1)`. Ask readers to predict the current sign and change one branch. Compare wiring mistakes, edit time and generator complexity across candidate spellings.
2. **Numbers.** Try `1m`, `1M`, `1Meg` and `1e6` as resistances. [ngspice 46](https://ngspice.sourceforge.io/docs/ngspice-46-manual.pdf#page=48) treats `M` as milli. Reading it as mega changes resistance by a factor of a billion. Compare rejecting ambiguous shorthand with accepting SI case and flagging migration hazards. Favor correct magnitude predictions. Reject native `10kk` at the second prefix and suggest `10k` if valid.
3. **Parameters.** Override resistance on only one of two identical instances. Check scope, precedence, dependency updates and return to baseline against fresh runs. Test unknown names, cyclic definitions and conflicting overrides. Compare the cost and error detection of explicit units versus inferred dimensions.
4. **Windows.** Apply the same `from` and `to` rules to crossings, extrema and integrals on live and saved data of equal resolution. Specify endpoint inclusion and interpolation. Test a crossing exactly at each boundary, a window after the crossing and reversed bounds. Never substitute zero for an absent event.

## Explain failures

Keep source spans through expansion. Report a stable code, location, instance path, relevant evidence and a specific next check. Test a node connected only by ideal capacitors, contradictory ideal sources and a nonlinear solve that stalls. Prove a missing DC path from connectivity before asserting it. For a stalled solve, report the iteration count, largest scaled residual with its physical value and unit, affected equation and contributing devices. Label uncertain causes as hypotheses.
