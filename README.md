# Mirch

![A red chili pepper between a pulse train and a ringing waveform](docs/assets/mirch.png)

Mirch is an experimental SPICE simulator for circuit design.
**Our ambition is to build the world’s best circuit simulator for AI-assisted CAD.**

Give me the whole chip, every parasitic, every process corner. Tell me
which bit flips first before my finger leaves the Enter key. Then show
me why I should believe you.

That’s the target we’re chasing, all the way to the limits of what’s
mathematically possible.

[See Mirch in action](docs/showcase.md) · [Contribute with Codex](docs/cloud.md) · [Explore the research](docs/frontier.md)

## Two ways to describe a circuit

- [`.mi`](docs/language.md) is Mirch’s experimental circuit language. Name
  components, check physical units and define several experiments on one design.
- [Mirch’s SPICE dialect](docs/native.md) keeps familiar netlists and
  adds measurements you can change from the command line. It’s optimized
  for [repeated edits from a script](docs/stream.md).

Both use the same simulation engine. A program or AI agent can send edits,
read measurements as JSON and decide what to try next.

## Try Mirch

Build offline on Linux with GNU Make and a C++20 compiler. On Ubuntu 24.04,
`build-essential`, `python3` and `git` cover the build and tests.

```sh
make -j4
out/mirch run examples/filter.mi --experiment charge
```

The [filter](examples/filter.mi) takes **2.197 µs** to rise from 10% to 90%.
Double its capacitance without touching the file and the rise time doubles
to **4.394 µs**.

```sh
out/mirch run examples/filter.mi --experiment charge dut.c=2nF
```

Run `out/mirch --help mi` or `out/mirch --help native` for a complete
example you can paste into a shell.

[Process kits](docs/pdk.md) · [Known limits](docs/integration.md) · [Contributing](CONTRIBUTING.md) · [MIT license](LICENSE) · [Third-party notices](THIRD_PARTY.md)
