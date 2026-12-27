# Mirch

<p align="center">
  <img src="docs/assets/mirch.png" width="510" alt="A red chili pepper between a pulse train and a ringing waveform">
</p>

Mirch is an experimental SPICE simulator for circuit design.
**Our ambition is to build the world’s best circuit simulator for AI-assisted CAD.**

Give me the whole chip, every parasitic, every process corner. Tell me
which bit flips first before my finger leaves the Enter key. Then show
me why I should believe you.

**Would you make this transistor wider?** In [this six-device circuit](bench/session/which_transition.md)
the first output fall moves from 3.076 ns to 1.044 ns. That new edge
starts a **62 ps glitch**. Widening the transistor adds **4.8 ps** to the
data delay.

[Try the circuit](#try-mirch) · [Bring a problem](CONTRIBUTING.md#bring-a-circuit-problem) · [Pick a challenge](CONTRIBUTING.md#pick-a-question) · [Contribute with Codex](docs/cloud.md)

## Try Mirch

Build offline on Linux with GNU Make and a C++20 compiler. Scripts and
tests use Python 3.10+. On Ubuntu 24.04, `build-essential`, `python3` and
`git` suffice. Run these commands from the repository root.

```sh
make -j4
python3 bench/session/width.py
```

The [script](bench/session/width.py) widens the transistor from 500 nm to
1.5 µm, checks for a pulse before the data changes and undoes the edit.
Look for delays of **71.175 ps → 75.959 ps → 71.175 ps**.

[Trace the billionth rising edge through the code](docs/tour.md).
How does Mirch find it without stepping through a billion cycles?

## Bring your own circuit

Use [SPICE-style netlists](docs/native.md) or name components and check
physical units in [`.mi`](docs/language.md). Both use the same engine.
[Drive it from Python or another program](docs/stream.md) to edit a design
and read measurements as JSON. Try doubling the capacitor in a
[filter](examples/filter.mi). The 10–90% rise time goes from 2.197 to 4.394 µs.

```sh
out/mirch run examples/filter.mi --experiment charge
out/mirch run examples/filter.mi --experiment charge dut.c=2nF
```

**Already have an ngspice file?** Try
`out/mirch import examples/import_spice/sensor.cir` with your file in
place of the example. The [importer](tools/import_spice/README.md)
shows what transfers without running the deck. It covers a subset.
[What blocked your circuit?](https://github.com/AssortedFantasy/mirch/issues/new?template=unexpected_result.md)

Try `out/mirch --help mi` or `out/mirch --help native` for a complete example.

[More examples](docs/showcase.md) · [Device models](docs/models.md) · [Process kits](docs/pdk.md) · [Known limits](docs/integration.md) · [Contributing](CONTRIBUTING.md) · [MIT license](LICENSE) · [Third-party notices](THIRD_PARTY.md)
