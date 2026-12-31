A receiver crosses 0.5 V at **79.82 ps** when the next wire rises with it. Reverse the neighbor and the crossing moves to **149.13 ps**. Mirch 0.3.0 can read the [distributed RC network](https://github.com/AssortedFantasy/mirch/blob/v0.3.0/docs/spef.md) from SPEF and measure both cases. Mirch remains experimental.

```sh
uvx mirch@0.3.0 run circuit.cir
python -m pip install mirch==0.3.0
```

For the standalone build, extract the matching archive and keep its directory together. Try these commands from its root.

```sh
bin/mirch spef examples/pair.spef --emit pair
bin/mirch run examples/pair.cir
bin/mirch pss examples/track_hold.cir --period 100n --probe out \
    --pnoise @all 10k 1024 --sample-at 90n
```

## Routed circuits

- Inspect a net, index a large extraction, choose a corner, keep coupling to aggressors and bind the wires to transistor pins from the CLI or [Python](https://github.com/AssortedFantasy/mirch/blob/v0.3.0/docs/spef.md#bind-by-pin-name-in-python). [Connect dies through an interposer](https://github.com/AssortedFantasy/mirch/blob/v0.3.0/docs/spef-assembly.md) with explicit pin joints.
- Find [which quiet receiver sees the largest glitch](https://github.com/AssortedFantasy/mirch/blob/v0.3.0/bench/spef/snapshot.md). Trace charge, current and wire loss at the same instant. Export sampled RC traces to CSV or NumPy.
- The importer supports line-oriented distributed RC. Supply device models, drivers and loads separately. Check the extractor’s pin capacitance policy before adding loads.

## Other changes

- [Sample periodic noise](https://github.com/AssortedFantasy/mirch/blob/v0.3.0/docs/shooting.md) at a clock phase. Continuous `VSWITCH` channels contribute thermal noise. Driven PNoise without frozen compact noise accepts up to 4,096 sidebands per side. The default remains a continuous observation.
- Behavioral voltage controls participate in noise residual checks. Source-current sensitivities integrate both stages on prescribed compact terminals. Transmission lines preserve distinct arrivals when the time grid permits.
- Choose [per-use statistical draws](https://github.com/AssortedFantasy/mirch/blob/v0.3.0/docs/native.md#choosing-the-sampling-scope) with `--sampling ngspice47`. Native sampling remains the default. Feedback replay flags a changing maximum step. `disturb` reports the absolute threshold, starting voltage and extremum alongside excursion.

## Downloads

Each wheel and its matching archive use the same solver build. SHA256SUMS covers all six files.

| Target | Artifact suffix |
|---|---|
| Linux x86-64, glibc 2.28+ | manylinux_2_28_x86_64 |
| Linux ARM64, glibc 2.28+ | manylinux_2_28_aarch64 |
| Apple Silicon, macOS 15+ | macosx_15_0_arm64 |

Python 3.10+ is required for Python and the CLI helpers. Linux uses the OpenSSL 3 runtime for hashes including version and record requests. macOS binaries are ad hoc signed and have no Apple notarization. PDKs, external OSDI modules and Python libraries for scientific computing are separate.

See the [release checks](https://github.com/AssortedFantasy/mirch/tree/v0.3.0/bench/qualification) for electrical controls and known refusals.

Mirch acknowledges the UC Berkeley BSIM Research Group for developing BSIM4. See the included notices for third-party components.
