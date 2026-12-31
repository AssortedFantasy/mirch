<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/mirch-dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="docs/assets/mirch-light.svg">
  <img alt="Mirch — Programmable SPICE simulator" src="docs/assets/mirch-light.svg" width="660">
</picture>

Mirch is an experimental circuit simulator written from scratch in C++20.
Run a SPICE-style netlist or a unit-checked experiment, change a component
and read the result from a script. Mirch reports whether the circuit solved
separately from whether a signal crossed its threshold.

**[Documentation](docs/README.md)** · [SPICE-style input](docs/native.md) ·
[Checked .mi language](docs/language.md) · [Python API](docs/python.md) ·
[CLI and exit codes](docs/interface.md) · [Troubleshooting](docs/errors.md)

## Install

Run a voltage divider straight from the terminal. Expect 666.67 mV.

```sh
uvx mirch run - <<'EOF'
V1 in 0 1
R1 in out 1k
R2 out 0 2k
.op
.measure v v(out)
EOF
```

For the CLI and Python API, run `python -m pip install mirch` in a Python
3.10+ environment. Use `mirch` wherever the examples say `out/mirch`.
The [wheels](https://pypi.org/project/mirch/) and [standalone archives](https://github.com/AssortedFantasy/mirch/releases/latest)
include BSIM4 on Linux (glibc 2.28+, x86-64 and ARM64) and Apple Silicon
(macOS 15+). Linux uses OpenSSL 3 for hashes. Bring your own [PDKs](docs/pdk.md)
and [OSDI modules](docs/models.md).
[Windows x64 preview builds](docs/platforms.md#windows-x64) include BSIM4 and load Windows OSDI modules.

## Build and run

The main build uses Linux on x86-64 or ARM64, GNU Make, a C++20 compiler, and Python 3.10+ for test and comparison scripts (`build-essential`, `python3`, and `git` on Ubuntu 24.04).

```sh
make -sj4
out/mirch run examples/filter.mi --experiment charge
```

For the experimental [Apple Silicon core](tools/testing.md#apple-silicon),
use GNU Make 4 and Homebrew GCC 15 (`gmake -sj4 CXX=g++-15`).
For bulk MOS circuits, [build BSIM4 on the Mac](docs/models.md#apple-silicon).

If installed, [ccache](tools/testing.md#compiler-cache) shares compiled objects across worktrees for the default compilers.
For source-level debugging, build with [`make -j4 DEBUG=1`](tools/testing.md#development-and-optimized-builds).

Will the [filter](examples/filter.mi) still reach 90% in 5 µs with a
3 nF capacitor? This command **intentionally exits 1**. The circuit solved,
and the missing crossing tells you the larger capacitor misses the deadline.

```sh
out/mirch run examples/filter.mi --experiment charge dut.c=3nF --json
# solve: "ok", status: "incomplete" — v(out) reaches 811.1 mV by 5 us; 90% crossing absent
```

Already have an ngspice deck? The [migration planner](tools/import_spice/README.md) inspects what transfers without executing embedded control blocks: `out/mirch import examples/import_spice/sensor.cir` ([report a blocker](https://github.com/AssortedFantasy/mirch/issues/new?template=unexpected_result.md)). Run `out/mirch --help mi` or `out/mirch --help native` for standalone syntax examples.

For [parallel sweeps](docs/stream.md#use-several-cpu-cores), use `--threads 1` or `MIRCH_THREADS=1` to keep compact-model evaluation serial in each process. Python studies do this by default when using multiple workers.

## Choose an analysis

| Question | Start here |
|---|---|
| Where does the circuit bias? | [Operating point](docs/bias.md) · [DC transfer](docs/native.md#dc-gain-and-port-resistance) · [source sweeps](docs/native.md#dc-source-sweeps) |
| When does the output settle? | [Transient controls](docs/transient.md) · [measurements](docs/measure.md) · [Fourier spectra](docs/measure.md#harmonics-and-distortion) |
| How does the circuit respond across frequency? | [AC measurements](docs/measure.md#measure-a-frequency-response) · [ports](docs/ports.md) · [noise](docs/stream.md#ask-for-bias-noise-or-s-parameters) · [feedback stability](docs/stability.md) |
| What happens every cycle? | [Harmonic balance](docs/native.md#more-cards) · [shooting PSS and PAC](docs/shooting.md) |
| Which edit matters? | [Parameter and temperature sweeps](docs/step.md) · [sensitivities](docs/sensitivity.md) · [streamed edits](docs/stream.md) |

Bring a [local process library](docs/pdk.md) or [reuse named model cards](docs/language.md#reuse-model-cards).
For repeated circuits and periodic drives, Mirch can [skip work](docs/tour.md)
when the requested observations allow it. Use `--explain` to see which
method ran.

## Inspect a load step

The [500 kHz converter](examples/power/buck_switch.cir) sees its load jump
from 300 mA to 1.8 A. Its lowest sampled voltage precedes peak inductor
current by 1.72 µs. [Move the cursors](docs/plot.md) to check the timing.

```sh
out/mirch run examples/power/buck_switch.cir --trace buck.npy --trace-window 46u 90u
out/mirch plot buck.npy --only 'v(out)' --only 'i(Lfilter)' -o buck.html
```

[![Voltage dip and inductor current after a load step](docs/assets/buck.png)](docs/plot.md#find-a-short-voltage-dip)

Open `buck.html` offline. [Save SPICE raw or NumPy data](docs/trace.md)
for another tool, or [export VCD](tools/vcd.md) for a logic viewer.

## Differentiate a circuit from Python

Differentiate the time the output crosses 0.4 V. Mirch computes the
[Jacobian](docs/stream.md#read-a-jacobian-from-python) during the transient.
PyTorch reuses it in `backward()`. Run from the checkout with the
[mixed BSIM4/FinFET build](docs/models.md) and `PYTHONPATH=python`.

```python
import torch
from mirch import Differentiable

with Differentiable("models/mixed/buffer.cir", ["Mfn.nfin", "Mbp.w"],
                    {"output_rise": "s"}, osdi="out/models/bsimcmg.osdi") as sim:
    x = torch.tensor([3.0, 2e-6], dtype=torch.float64, requires_grad=True)
    rise = sim.torch(x)[0]
    rise.backward()
    fins, width = x.grad.tolist()
    print(f"{rise.item()*1e12:.2f} ps, {fins*1e12:+.2f} ps/fin, {width*1e6:+.2f} ps/µm")
    # 220.88 ps, +0.43 ps/fin, +23.45 ps/µm
```

A fourth fin on the receiver NMOS **slows the rising edge**. The extra
gate capacitance loads the BSIM4 driver. The output crosses at 221.31 ps.

You can also [build circuits in Python](examples/python/circuit.md),
[fit parameters with SciPy, PyTorch or JAX](examples/python/differentiable.md)
and load [`libmirch.so`](lib/README.md) for zero-copy NumPy waveforms.

## Examples

1. **[Glitch vs. settled delay](bench/session/which_transition.md)** — Run [width.py](bench/session/width.py) to widen the transistor, catch the 62 ps false pulse, and verify that undo restores the original 71.175 ps delay.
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

4. **[Check all 27 receivers on a routed net](bench/spef/snapshot.md)** — The first pin peaks at 132 mV. Another reaches 174 mV when 72 neighboring wires switch at different times.

For more demanding models, try a [PI loop and a voltage-controlled oscillator](examples/behavior/README.md),
[oscillator noise at a measured threshold](bench/pss/phase.md),
[a noisy latch](bench/noise/transient.md),
[routed wires](docs/spef.md) and [die-to-die links](docs/spef-assembly.md) or
[a measured channel driven in transient](docs/ports.md#drive-a-channel-in-transient).

## Status and limits

Mirch is an active numerical-methods and EDA project, not a foundry-qualified signoff tool. On Linux x86-64, `python3 tools/models.py --fetch` compiles optional [BSIM4 and OSDI/OpenVAF compact models](docs/models.md) (`out/mirch run models/mixed/buffer.cir`) for selected [process kits](docs/pdk.md), and subsequent offline `make` builds retain that selection. [Linux ARM64](docs/models.md#linux-arm64) can build BSIM4 locally and load verified ARM64 OSDI modules. Compare [the same decks on different CPUs](docs/platforms.md) and check [verification scope and known limits](docs/integration.md) for your device family and analysis.

[Showcase](docs/showcase.md) · [Open questions](docs/frontier.md) · [Bring a problem](CONTRIBUTING.md#bring-a-circuit-problem) · [Pick a challenge](CONTRIBUTING.md#pick-a-question) · [Contributing](CONTRIBUTING.md) · [Codex Cloud](docs/cloud.md) · [MIT License](LICENSE) · [Third-party notices](THIRD_PARTY.md)
