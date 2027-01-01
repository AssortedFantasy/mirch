# Mirch

An experimental SPICE simulator for circuit design and automated CAD. Run a
netlist, compare parameter changes and differentiate measurements from Python.

```sh
python -m pip install mirch
mirch --version
mirch run - <<'EOF'
V1 in 0 1
R1 in out 1k
R2 out 0 2k
.op
.measure v v(out)
EOF
```

Expect 666.67 mV. Change R1 to 2k and the output falls to 500 mV.

Or run `uvx mirch run circuit.cir` directly. With the GitHub archive, extract
the entire directory and run `bin/mirch run examples/mirror.cir` inside it.
Keep the folders together. Use Python 3.10+ for the API and helper commands.
The archive includes the Python package under `python/`.

```python
from mirch import Circuit, NativeSession

divider = (Circuit().voltage("V1", "in", 0, 1)
           .resistor("R1", "in", "out", "1k")
           .resistor("R2", "out", 0, "2k")
           .op().measure("v", "v(out)"))
with NativeSession(divider, ["R1.r"], {"v": "V"}) as sim:
    voltage, jacobian = sim.evaluate([1000.0])
    print(voltage[0], jacobian[0])  # 0.6667 V and -0.0002222 V/ohm
```

For [routed wires](https://github.com/AssortedFantasy/mirch/blob/main/docs/spef.md),
`mirch spef chip.spef --net clk` shows a net and its couplings. The standalone
archive includes a pair of lines and a sampled-noise example. From its root,
try `bin/mirch run examples/pair.cir` for the 149.13 ps crossing.

Try a [process corner](https://github.com/AssortedFantasy/mirch/blob/v0.4.0/docs/pdk.md)
with `mirch pdk init sky130 wire --analog-only --all-corners --fetch`.
Then run `mirch run wire/settle.mi fab.section=hh width=285nm`.
Expect 1.71060 V at the far end of the wire. The first command fetches
the pinned public inputs. The finished design runs offline.

The command and shared library include BSIM4. On Windows x64 use
`bin\\mirch.exe` from the ZIP or the Python wheel. The archive looks for
`python.exe` on PATH for helper commands. Set `MIRCH_PYTHON` to an absolute
interpreter path to choose one. The pip launcher uses its own interpreter.

Linux (glibc 2.28+, x86-64 and ARM64), Apple Silicon (macOS 15+) and Windows x64
support explicitly supplied native OSDI modules for the matching platform. Linux uses the
OpenSSL 3 runtime for hashes including `--version` and `--record`. Only load modules
you trust. PDKs and compiled Verilog-A modules are separate.

[Examples and documentation](https://github.com/AssortedFantasy/mirch)
· [Report a problem](https://github.com/AssortedFantasy/mirch/issues)

Mirch's own code is MIT licensed. We acknowledge the UC Berkeley BSIM
Research Group for developing BSIM4. The binary includes ngspice 47 device
code and GCC runtime components. See THIRD_PARTY.md and licenses/ inside
the archive or the Python package's `_runtime` directory for notices,
terms and the OSDI header source.
