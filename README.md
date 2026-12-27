<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/mirch-dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="docs/assets/mirch-light.svg">
  <img alt="Mirch — Programmable SPICE simulator" src="docs/assets/mirch-light.svg" width="660">
</picture>

**Would you make this transistor wider?**
In [this six-device path](bench/session/which_transition.md), widening `Mpass` from 500 nm to 1.5 µm moves the first output fall from 3.076 ns to 1.044 ns. That crossing is a **62 ps glitch**—the settled transition the receiver actually samples arrives **4.8 ps later** (71.175 ps → 75.959 ps).

Mirch is an experimental circuit and DAE simulator written from scratch in C++20. It is built for scripts, parameter sweeps, and automated CAD loops that edit circuits repeatedly and need structured, machine-readable results—separating a solved circuit that missed its spec from an unresolved event or a failed solve.

- **Analyses:** DC operating point, small-signal AC, adaptive charge-conserving transient, multiport S-parameters, stationary noise, harmonic balance, and compensated DC/AC adjoint sensitivities.
- **Structural shortcuts:** Exploits periodic LTI jumps, repeated cascades, decoupled regions, and incremental session reuse when preconditions hold; falls back to full charge-based integration when they don't.
- **Two frontends, one engine:** Familiar [SPICE netlists](docs/native.md) built for [streamed JSON edits](docs/stream.md) without an embedded control-script interpreter, plus [`.mi`](docs/language.md), a typed circuit format with checked physical units and named experiments.

## Build and run

Requires Linux, GNU Make, a C++20 compiler, and Python 3.10+ for test and comparison scripts (`build-essential`, `python3`, and `git` on Ubuntu 24.04).

```sh
make -sj4
out/mirch run examples/filter.mi --experiment charge
```

Override parameters from the command line without editing the [filter](examples/filter.mi), and inspect structured JSON when a signal misses its deadline instead of treating every nonzero exit as a crashed simulation:

```sh
out/mirch run examples/filter.mi --experiment charge dut.c=3nF --json
# solve: "ok", status: "incomplete" — v(out) reaches 811.1 mV by 5 us; 90% crossing absent
```

Already have an ngspice deck? The [migration planner](tools/import_spice/README.md) inspects what transfers without executing embedded control blocks: `out/mirch import examples/import_spice/sensor.cir` ([report a blocker](https://github.com/AssortedFantasy/mirch/issues/new?template=unexpected_result.md)). Run `out/mirch --help mi` or `out/mirch --help native` for standalone syntax examples.

## Examples

1. **Glitch vs. settled delay:** Run [width.py](bench/session/width.py) to widen the transistor, catch the 62 ps false pulse, and verify that undo restores the original 71.175 ps delay.
   ```sh
   python3 bench/session/width.py
   ```
2. **Jump to the billionth cycle:** Find the 1,000,000,000th rising threshold crossing of a 100 MHz pulse train (`9.9999999912278 s`) without marching through a billion transient steps, then [trace that path through the C++ core](docs/tour.md).
   ```sh
   out/mirch run tests/pulse/billion.cir --explain
   ```
3. **256 load edits on a coupled line:** Compare cold batch execution (`~484 ms`) against live structural reuse (`~45 ms`) across 2,000 RC sections—or test [whether one termination resistor rescues crosstalk across 256 loads](bench/ac/neighbor.md).
   ```sh
   python3 bench/session/run.py
   python3 bench/ac/neighbor.py
   ```

## Status and limits

Mirch is an active numerical-methods and EDA project, not a foundry-qualified signoff tool. On Linux x86-64, `python3 tools/models.py --fetch` compiles optional [BSIM4 and OSDI/OpenVAF compact models](docs/models.md) (`out/mirch run models/mixed/buffer.cir`) for selected [process kits](docs/pdk.md), and subsequent offline `make` builds retain that selection. Coverage varies by device family, wrapper, and analysis—see [verification scope and known limits](docs/integration.md).

[Showcase](docs/showcase.md) · [Open questions](docs/frontier.md) · [Bring a problem](CONTRIBUTING.md#bring-a-circuit-problem) · [Pick a challenge](CONTRIBUTING.md#pick-a-question) · [Contributing](CONTRIBUTING.md) · [Codex Cloud](docs/cloud.md) · [MIT License](LICENSE) · [Third-party notices](THIRD_PARTY.md)
