Mirch's first packaged release includes the SPICE and .mi frontends, BSIM4, the OSDI loader, the Python API and the in-process C ABI. The simulator is experimental.

```sh
uvx mirch@0.1.0 run circuit.cir
# For a Python project
python -m pip install mirch==0.1.0
```

For a standalone installation, extract the matching tarball, keep its directory together and run `bin/mirch run examples/mirror.cir` from inside it. The three wheels contain the same simulator builds. SHA256SUMS covers all six files.

| Target | Artifact suffix |
|---|---|
| Linux x86-64, glibc 2.28+ | manylinux_2_28_x86_64 |
| Linux ARM64, glibc 2.28+ | manylinux_2_28_aarch64 |
| Apple Silicon, macOS 15+ | macosx_15_0_arm64 |

Python 3.10+ is required for Python and the CLI helpers. Linux uses the OpenSSL 3 runtime for hashes including version and record requests. macOS binaries are ad hoc signed and have no Apple notarization. PDKs, external OSDI modules and Python libraries for scientific computing are separate.

The release covers recent fixes for transient sensitivities, rectifier filters, transmission-line reflections and SRAM writes. The [verification circuits](https://github.com/AssortedFantasy/mirch/tree/v0.1.0/tests/seams) and [numerical notes](https://github.com/AssortedFantasy/mirch/blob/v0.1.0/tests/bdf/README.md) include the remaining limits.

Mirch acknowledges the UC Berkeley BSIM Research Group for developing BSIM4. See the included notices for third-party components.
