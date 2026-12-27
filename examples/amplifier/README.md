# When is a loaded follower ready again?

After the input returns from 2.4 V to 200 mV at 3.4 µs, require the
output to settle within **196–200 mV by 5.5 µs** and stay there through
6 µs. The heavier load enters the band first and fails. The lighter
load passes. This illustrative deadline was chosen after seeing the
waveforms to distinguish first entry from sustained recovery.

```sh
out/mirch bias examples/amplifier/gain.cir Xamp.Hdrive
out/mirch run examples/amplifier/gain.cir
out/mirch run examples/amplifier/follower.cir
out/mirch run examples/amplifier/follower.cir Rload.r=1k Cload.c=2.2n
```

The [original model](amp.inc) uses conventional linear [F and H
sources](../../docs/native.md#current-controlled-sources). Pins are
noninverting input, inverting input, positive supply, negative supply
and output. The [fixture](follower.inc) closes unity feedback, drives
through 1 kΩ, and holds the supplies at ±2.5 V. The
[transient](follower.cir) drives both polarities into clipping. The
[gain experiment](gain.cir) applies a unit AC drive at 500 kHz about
200 mV. The two loads are parallel combinations at the output.

| Quantity | 10 kΩ and 220 pF | 1 kΩ and 2.2 nF |
| --- | ---: | ---: |
| DC output | 198.008 mV | 197.920 mV |
| Gain magnitude and phase | 0.85224 ∠ −32.615° | 0.96680 ∠ −39.928° |
| Average slope from 0.5 to 1.5 V | 1.168 V/µs | 1.116 V/µs |
| Output at 3.2 µs | 2.083401 V | 1.994978 V |
| Output at 8.8 µs | −2.083401 V | −1.994943 V |
| First entry after 3.4 µs | 5.466778 µs | 4.981639 µs |
| Minimum through 6 µs | 198.124 mV | 183.786 mV |
| Settled through 6 µs | 5.466778 µs | 5.523394 µs |

## Why believe the result?

The differential stage generates 1 mA/V. Opposing diodes divert excess
current before the 2.2 kΩ resistor. F copies the remaining current into
the 200 pF dominant pole. At DC the 100 kΩ bleed resistor converts this
current to voltage until the rail clamps conduct. H reads that resistor's
current and reproduces the pole voltage behind 50 Ω. That resistance
and the changed capacitive load add a second time scale inside the loop.

Starting at revision `cbc5735`, the [offline check](../../tests/amplifier/check.py)
eliminates the ideal sources, solves the scalar DC balance by bisection,
and differentiates the diode pairs at that bias. With pole admittance
Yp, loaded output admittance Yo, effective transconductance gm and
Gi = 1/(1.001 MΩ), the predicted transfer is
`(gm/50 + Gi Yp) / (gm/50 + Yo Yp)`. Both predictions agree with
Mirch within 1 nV at DC and 10⁻⁸ V/V in gain. Separate primitive checks
replace F/H by E/G using a known sense resistance, reverse the ammeter,
change hierarchy and keep a grounded sensor in a regenerative loop.

```sh
python3 tools/test.py -j2 cli/amplifier
python3 tests/amplifier/check.py out/mirch --ngspice out/references/bin/ngspice-47 --report
```

The first command uses saved reference measurements. The second runs
[ngspice 47](../../docs/references.md) on the same model, supply voltages,
stimulus and loads. The [reference driver](../../tests/amplifier/reference.py)
uses Gear integration at 500 ps and 250 ps maximum step and finds the
last band entry from full precision samples. Halving that step moved
the measured times by under 2 ps. Over both loads, Mirch and the finer
reference differed by under 0.18 µV in the transient voltage samples,
0.10 nA in the two sampled currents, and 1.2 ps in the four timing
measurements per load. These are observed differences on this fixture.
They give no general error guarantee or performance comparison.

## Limits and the next blocked part

This is a teaching model written for Mirch. Its ideal sources supply
their own power. The 50 kΩ idle path draws 100 µA, and the clipping
diodes can send current **back** to a rail. A positive `i(Vpos)` during
clipping records this effect. Do not use this model to size a supply.
It has no input common-mode limit, output current limit, startup law,
device noise or data-sheet calibration. No vendor library was run.

A second family using a hysteretic switch is still blocked. This
minimal case returns `E_MODEL` on the switch declaration. Replacing the
switch with static gain would lose the history inside the hysteresis
band. Behavioral clamp expressions also remain unsupported. For a published
model using P-channel JFETs, affine POLY sources and diode clamps, see
the [TL072 checks](../../bench/macromodel/README.md).

```text
V1 p 0 1
S1 out 0 p 0 sel
.model sel sw (ron=1 roff=1Meg vt=.5 vh=.1)
.op
```
