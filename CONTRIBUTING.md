# Contributing to Mirch

**You can contribute without knowing how a SPICE solver works.**

- [Start a Codex Cloud task](docs/cloud.md). Bring your own idea or let your
  agent choose. Any coding setup is welcome.
- [Report a surprise](.github/ISSUE_TEMPLATE/unexpected_result.md).
  A circuit that exposes a wrong answer is useful even without a fix.
- [Propose an experiment](.github/ISSUE_TEMPLATE/experiment.md) we missed,
  [question an assumption](docs/counterfactuals.md) or browse the
  [open questions](docs/frontier.md).

## Bring a circuit problem

An issue is enough. Describe what has to work, what the designer may
change and how you would know it worked. A sketch with units or a
sanitized netlist helps. You can leave the solution open. For example,
[one board](bench/handoff/reset/README.md) boots normally and sometimes
keeps stale state after losing power. How would you fix it with two parts?

[Open an engineering question](https://github.com/AssortedFantasy/mirch/issues/new?template=experiment.md)
or try [handing one off](bench/handoff/README.md) to a new contributor.

## Try to change one decision

Will the [filter](examples/filter.mi) reach 90% in 5 µs? Follow the
[build instructions](README.md), then run these commands separately.

```sh
out/mirch run examples/filter.mi --experiment charge dut.c=2.17nF
out/mirch run examples/filter.mi --experiment charge dut.c=2.18nF
```

For this 1 kΩ filter the crossing time is `R × C × ln(10)`. That's 4.997 µs
in the first case and 5.020 µs in the second. The second command should
exit with status 1, report no crossing for `high` and still give a final
voltage. A script that treats every nonzero exit as a failed solve would
throw away useful information. Can you find another circuit where that
distinction matters?

## Working with agents

Give your agent the [short invitation](docs/cloud.md) or choose a
[prompt](docs/prompts.md). The [engineering instructions](AGENTS.md)
are already in the repository. Read the diff and check the central claim
before submitting. Say where agents helped and what you couldn't verify.

## Send a pull request

Look for related issues and pull requests. Independent attempts are welcome.
Link the other work and say what you can test differently. Coordinate early
if you're changing a shared interface. See [working together](docs/workflow.md)
for parallel work and independent review.

Fork the repository, work on a branch and open a pull request back here.
Use the [PR template](.github/PULL_REQUEST_TEMPLATE.md) to give the reviewer
a short way to check one result. Keep just the parts that help.

| If you bring… | Show us… |
| --- | --- |
| Better instructions or diagnostics | Where you got stuck and how you verified the new path. |
| A bug fix | The smallest failing input you found and a regression check. |
| A model or solver | Where the equations came from, an independent check and what happens outside its limits. |
| A speedup | [Time versus measured error](docs/experiments.md) on the same task, including overhead, memory and failures. |
| A dead end | The experiment or counterexample, which assumption failed and what remains worth trying. |

A reusable counterexample can be the whole patch. Run the
[focused checks](tools/testing.md) relevant to your change. See
[CI](docs/ci.md) for the project's automated checks.

Give credit in the pull request and in any write-up. Link earlier reports.
Say who built the circuit, found the failure, tested the fix or reviewed
the math, using their preferred public attribution. Carry those credits
forward when combining work.

Share only material you have permission to contribute. See the
[license](LICENSE), [third-party notices](THIRD_PARTY.md) and
[reference guide](docs/references.md) before adding
outside code, models or data. Keep private decks and credentials out of
issues and patches. Follow the [code of conduct](CODE_OF_CONDUCT.md) and
[report security concerns privately](SECURITY.md).
