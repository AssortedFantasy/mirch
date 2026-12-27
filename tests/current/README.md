# Is the unpowered rail safe after a second pulse?

A 3.3 V neighbour drives [this pad](pad.cir) through 1 kΩ. Suppose the
clamp must stay below 3 mA and the off rail below 0.30 V. These limits
and the pad are synthetic. Run both pulses with the same rail capacitor.

```sh
python3 tools/test.py -j2 current
out/mirch run tests/current/pad.cir
out/mirch tests/current/pad.cir tran.maxstep=5n tran.rtol=1e-7 tran.atol=1e-10
```

Before solving, the discharge time constant alone predicts that about
96% of the first rail rise survives the 90 µs gap. A 2.7 mA pulse for
10 µs can raise 100 nF by about 0.27 V. Expect a larger voltage risk
on the second pulse. The input also charges 100 pF at the pad, so the
supply and diode currents can peak at different times.

## What happened?

On base `cbc5735` plus the direct probes, the fine run measured a
**2.73494 mA** clamp peak and **3.14037 mA** delivered by the source.
Using supply current as a proxy would reject the clamp. The first rail
peak was 0.25960 V, with 0.24818 V left at the next pulse. The second
peak was **0.48309 V**. A single pulse would have missed the violation.

`i(Dclamp)` flows into the anode. Its integral over 115 µs was 49.70138 nC.
The [check](check.py) independently compares that charge to
`100 nF × final rail voltage + integral(i(Rbleed))`. It then inserts
a 0 V ammeter before the diode and repeats with reversed meter leads and
a heavier load.

| Discharge | Direct peak | Series meter at its peak magnitude | Direct charge minus storage and discharge |
| --- | ---: | ---: | ---: |
| 20 kΩ | 2.73494081 mA | +2.73493988 mA | −1.00 × 10⁻¹⁷ C |
| 5 kΩ | 2.73494085 mA | −2.73493992 mA | −7.29 × 10⁻¹⁸ C |

At the deck defaults the original four unknowns, all 5,385 accepted
steps and the complete state CSV matched a run omitting the three
device-current signals. The ammeter used six unknowns and 10,643 steps.
A direct question can still change which solver runs. It selects the
sampled path when a shortcut would otherwise use a reduced circuit.

The meter evaluates current at accepted states and interpolates those
values linearly. In JSON, `stats.extremum_at.peak` locates the winning
sample or clipped endpoint in seconds. `stats.sampling.peak` identifies
the contributing segment. On refinement the winning time shifted from
1.03560 µs to 1.03460 µs. The segment gives evidence for that run,
without bounding a continuous peak between samples.

## What is still missing?

The [ordinary diode](../diode/README.md) represents conduction only.
The experiment omits a regulator, avalanche, stored junction charge and
self-heating. The ammeter checks orientation and a different circuit
formulation using the same model. A separate closed-form check compares
a current-driven diode and capacitor at 750 ps and over the first 1.2 ns.
See [probe conventions and limits](../../docs/native.md#physical-conventions)
before applying this to a different device or analysis.
