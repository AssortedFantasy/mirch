# Contributing to Mirch

**What decision would you like to make about a circuit?** You can help
without knowing how a SPICE solver works.

## Bring a circuit problem

- [Report a surprise or a blocker](https://github.com/AssortedFantasy/mirch/issues/new?template=unexpected_result.md).
  Where did you get stuck or stop believing the answer? If the
  [ngspice importer](tools/import_spice/README.md) can’t translate a
  measurement, share a public example and what it means to your script.
- [Propose an experiment](https://github.com/AssortedFantasy/mirch/issues/new?template=experiment.md).
  What has to work, what may change and how would you tell? A sketch
  with units is enough. Bring a field we’ve overlooked.

An issue can be the whole contribution. Keep private designs, paths and
credentials out of public reports. A made-up example that gets stuck at
the same step works well. [Report security concerns privately](SECURITY.md).

Use the [documentation index](docs/README.md) to find a command, a
source file or the right place for a new example.

## Pick a question

- **What happens when the board loses power?** The
  [reset repair](bench/handoff/replay/independent.md) passes 32 corners
  with an ideal supply that absorbs up to 1.42 mA. Where would that
  current go on your board? Sketch a path and tell the next designer
  what to measure. No build needed. [Q41](docs/frontier.md#q41-can-a-new-engineer-improve-a-design-without-its-author)
- **Which edge should a script compare?** After the [offline build](README.md#build-and-run),
  run `python3 bench/session/width.py`. Even a [pulse after launch](bench/session/which_transition.md#what-if-the-false-pulse-comes-after-launch)
  can fool a timing check. Move the launch in [this input](bench/session/after_launch.mi).
  How can a script tell when the first edge no longer predicts what the
  receiver will see?
  [Q31](docs/frontier.md#q31-what-would-a-script-need-to-recognize-the-same-edge-after-an-edit)
- **When does reuse cost time?** With the offline build, run
  `python3 bench/session/run.py --modes fresh live --repeat 3`.
  Shorten the [coupled wires](bench/session/README.md) by adding
  `--n 8 --out out/short.jsonl` for a second run.
  Compare a single request, 256 load edits and a wiring change with undo.
  Can you predict the cheaper mode before solving? Keep the error checks.
  [Q37](docs/frontier.md#q37-when-does-a-local-edit-require-a-global-factorization)

Look up a question offline with `python3 tools/guide.py Q31` or
[find the relevant code](docs/roadmap.md).

**Want a longer project?** Could we skip a million quiet cells and still
catch the [one a read disturbs](bench/sram/README.md)? Look at the
[evidence](docs/evidence.md), [challenge an assumption](docs/counterfactuals.md)
or pick an [open question](docs/frontier.md). A new algorithm and a tiny
counterexample that rules out a whole approach are both worth sharing.

## Try to change one decision

Will the [filter](examples/filter.mi) reach 90% in 5 µs? After the
[build](README.md#build-and-run), run these commands separately.

```sh
out/mirch run examples/filter.mi --experiment charge dut.c=2.17nF --json
out/mirch run examples/filter.mi --experiment charge dut.c=2.18nF --json
```

For this 1 kΩ filter, `R × C × ln(10)` predicts the 90% crossing.

| Capacitor | Prediction | What the script gets | Exit |
| --- | --- | --- | --- |
| 2.17 nF | 4.997 µs | `high` at 4.997 µs | 0 |
| 2.18 nF | 5.020 µs | No crossing for `high`, `final` is 899.1 mV | 1 |

The second solve succeeded. Look for `"solve":"ok"` and
`"status":"incomplete"`. How would your script distinguish a missed
deadline from a [failed solve](docs/tour.md#follow-the-result)?

## Working with agents

Give your agent the [short invitation](docs/cloud.md) or choose a
[prompt](docs/prompts.md). The [engineering instructions](AGENTS.md)
are already in the repository. Read the diff and check the central claim
before submitting. Say where agents helped and what you couldn't verify.

## Send a pull request

[Fork Mirch](https://github.com/AssortedFantasy/mirch/fork), work on a
branch and open a pull request back to `main`. Check related issues and
pull requests. Independent attempts are welcome. Link earlier work and
say what you can test differently. Coordinate early if you're changing
a shared interface. See [working together](docs/workflow.md) for parallel
work and independent review.

Use the [PR template](.github/PULL_REQUEST_TEMPLATE.md) to give a reviewer
one result they can check first. Keep just the parts that help.

| If you bring… | Show us… |
| --- | --- |
| Better instructions or diagnostics | Where you got stuck and how you verified the new path. |
| A bug fix | The smallest failing input you found and a regression check. |
| A model or solver | Where the equations came from, an independent check and what happens outside its limits. |
| A speedup | [Time versus measured error](docs/experiments.md) on the same task, including overhead, memory and failures. |
| A dead end | The experiment or counterexample, which assumption failed and what remains worth trying. |

Run [focused checks](tools/testing.md) relevant to your change. [Core CI](docs/ci.md)
skips external simulators, optional models and process kits. Missing a kit?
A public test case and the expected behavior let someone else try it.

## Give credit where the result lives

Link the original report beside the experiment or regression. Ask how to
credit the people who supplied the circuit, challenged the assumptions or
verified the answer. Honor requests for anonymity.

**Maintainers**, when closing substantial work, say what survived, where
to replay it and what remains open. If a report later changes a design or
a test, let the original contributor know.

Share only material you have permission to contribute. See the
[license](LICENSE), [third-party notices](THIRD_PARTY.md) and
[reference guide](docs/references.md) before adding outside code,
models or data. Follow the [code of conduct](CODE_OF_CONDUCT.md).
