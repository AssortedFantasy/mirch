Mirch 0.2.0 improves switching transients, coupled magnetics, transmission lines, noise integration and RF analysis. It also changes how scripts receive errors and how imported wrappers interpret dimensions. Mirch remains experimental.

```sh
uvx mirch@0.2.0 run circuit.cir
# For a Python project
python -m pip install mirch==0.2.0
```

For a standalone installation, extract the matching tarball, keep its directory together and run `bin/mirch run examples/mirror.cir` from inside it. The three wheels contain the same simulator builds. SHA256SUMS covers all six files.

| Target | Artifact suffix |
|---|---|
| Linux x86-64, glibc 2.28+ | manylinux_2_28_x86_64 |
| Linux ARM64, glibc 2.28+ | manylinux_2_28_aarch64 |
| Apple Silicon, macOS 15+ | macosx_15_0_arm64 |

Python 3.10+ is required for Python and the CLI helpers. Linux uses the OpenSSL 3 runtime for hashes including version and record requests. macOS binaries are ad hoc signed and have no Apple notarization. PDKs, external OSDI modules and Python libraries for scientific computing are separate.

## Changes to check in existing projects

- SPICE wrappers in `.mi` now apply the declared geometry scale to implicit parameter units, including squared areas. Specify explicit [units](https://github.com/AssortedFantasy/mirch/blob/v0.2.0/docs/language.md) to preserve a different convention.
- Read [JSON errors](https://github.com/AssortedFantasy/mirch/blob/v0.2.0/docs/interface.md) using `error.code` and `error.message`, including for failed `compare` requests. A completed solve may still lack the requested crossing.
- A low-order harmonic balance run can now return `E_HB_ORDER` when a requested phasor changes materially at higher order. Check `stats.hb_order_probe` for skipped comparisons. Some regenerative startups now return `E_GROWTH` when the accepted trajectory misses the growing mode.
- Regenerate fitted channel includes to benefit from the new treatment of dielectric relaxation and propagation delay.

Release tests now check [two BSIM4 oscillator startups](https://github.com/AssortedFantasy/mirch/tree/v0.2.0/tests/ronna) on every target. A charge roundoff fix prevents a false switching error when the channel reverses near zero drain–source voltage.

See the [release checks](https://github.com/AssortedFantasy/mirch/tree/v0.2.0/bench/qualification) and [Zepto cases](https://github.com/AssortedFantasy/mirch/tree/v0.2.0/tests/zepto) for electrical checks and remaining limits. Some magnetic circuits still need a larger step budget.

Mirch acknowledges the UC Berkeley BSIM Research Group for developing BSIM4. See the included notices for third-party components.
