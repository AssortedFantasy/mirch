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

## Can a passive channel hide a delay error?

The [integrity challenge](../../docs/research/integrity.md#challenge-a-channel-fit)
gives a matched 50 Ω cable with reciprocal transmission
`H(s) = exp(−s · 1 ns) / (1 + s · 100 ps)`. The [replay](channel.py)
generates a Touchstone 1.x file at DC through 20 GHz every 10 MHz, then
asks [ports](../../docs/ports.md#connect-a-measured-channel) for all 2,000
withheld midpoints. It compares to H evaluated directly at each midpoint.

```sh
python3 tests/touchstone/channel.py
```

With spacing `h = 2π · 10 MHz` in radians per second, the maximum chord
error is bounded by `h² max |H″| / 8`, differentiating with respect to
angular frequency. For delay d and pole time τ, the second derivative
magnitude is bounded by `d² + 2 d τ + 2 τ²`. Factoring out the known delay
leaves just `2 τ²`. In the experiment based on `e989348`, the measured
worst absolute errors in complex S21 were **6.01979 × 10⁻⁴** for the
ordinary chord and **9.86936 × 10⁻⁶** with `--network-delays 500p,500p`.
The initial separate wave unknowns produced `E_RESIDUAL` at 35 MHz on
this perfectly matched case. Using `V − ZI` and `V + ZI` directly keeps
the large terms in the residual when a wave cancels.

Passivity does not resolve timing ambiguity. Replace the delay by a 1 ns
advance. A 99 ns delay gives identical samples because the phase difference
is a whole number of turns. At 5 MHz the two hypotheses differ by half a
turn and **1.99999** in complex transmission. The delay argument supplies
external knowledge. Neither interpolation method fits a rational model or
validates transient causality.
