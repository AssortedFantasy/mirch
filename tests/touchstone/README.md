# Which way does the buffer drive?

The [buffer](buffer.cir) senses port 1 without loading it and
drives port 2 through 75 Ω. The input resistor matches 50 Ω. If the file
reader swaps transmission terms, this circuit looks like an amplifier
pointing the wrong way. A reciprocal test cable would hide the mistake.

```sh
make -s -j2 out/mirch
out/mirch ports tests/touchstone/buffer.cir --port a,0,50 --port b,0,75 \
    --freq 1Meg --freq 10Meg --touchstone > out/buffer.ts
```

Both ports are matched and the ideal buffers block reverse transmission.
Forward, the gain of two cancels the output divider. The filter has a
100 ns time constant. For power waves this gives
`S21 = sqrt(50/75) / (1 + j 2π f · 100 ns)`, about 0.58539 − j0.36781
at 1 MHz. Check both points with an independent reader if you have
scikit-rf installed.

```python
from math import sqrt, tau
from skrf import Network

network = Network("out/buffer.ts")
assert list(network.f) == [1e6, 1e7]
for f, z, s in zip(network.f, network.z0, network.s):
    assert list(z) == [50, 75]
    assert abs(s[1, 0] - sqrt(50/75)/(1 + 1j*tau*f*100e-9)) < 1e-12
    assert max(abs(s[0, 0]), abs(s[0, 1]), abs(s[1, 1])) < 1e-12
```

Mirch writes [Touchstone 2.0](https://ibis.org/touchstone_ver2.0/touchstone_ver2_0.pdf)
with frequencies in increasing order, in Hz, and real/imaginary pairs.
Two ports use `S11 S21 S12 S22` with explicit order `21_12`. Larger
matrices use one row per receiving port. Port numbers and reference
resistances follow the order of `--port`. Keep the command with the
file to identify the terminals. The export omits node names and paths.
Each terminal pair is one port. No mixed-mode transform is applied.

Run `python3 tools/test.py touchstone` for the offline checks.
