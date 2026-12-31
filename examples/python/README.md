# Can a second probe settle the deadline?

Run scripts from the checkout with the executable as the first argument.

```sh
PYTHONPATH=python python3 examples/python/thermostat.py out/mirch
PYTHONPATH=python python3 examples/python/channel.py out/mirch
```

To build a circuit entirely in Python, try the [loaded sample input](circuit.md).

You have a [board](probe.mi) with one resistor and one capacitor.
With a 9 pF probe attached, the measured time constant is exactly 1 µs.
Will it reach 500 mV in 250 ns on a 1 V step once you remove that probe?
[Two boards with the same loaded voltage](../../docs/counterfactuals.md#would-the-board-work-if-you-took-the-probe-off)
can disagree.

Try another measurement at 1 MHz. You have a second probe rated 3 ± 1 pF.
Both voltage readings can be off by 1%. Can you still decide?

```sh
make -s -j4
PYTHONPATH=python python3 examples/python/probe.py out/mirch
```

The [script](probe.py) predicts a range for the unprobed half-rise using
only the two AC readings and the known loaded time constant. Then it
switches experiments on the same [Python design](../../docs/stream.md#use-ordinary-python)
to check the prediction. Here the actual second probe is 3 pF and the
readings have no added error. The prediction allows both uncertainties.

| Board | Predicted half-rise | 250 ns deadline | Unprobed transient |
|---|---:|---|---|
| 100 kΩ, 1 pF | 0–166.8 ns | Pass | Reaches 500 mV at 69.3 ns |
| 70 kΩ, 37/7 pF | 153.7–330.1 ns | Uncertain | 491.2 mV at the deadline |
| 50 kΩ, 11 pF | 300.6–439.0 ns | Miss | 365.3 mV at the deadline |

## How the prediction works

Assume an ideal source with the same amplitude for both readings, a
single RC pole and purely capacitive probes. A load with time constant
τ has gain magnitude `1 / sqrt(1 + (ωτ)²)`. Divide the heavy reading by
the light reading. The unknown drive cancels. With `τ9 = 1 µs`,
`ω = 2π × 1 MHz`, ratio `q` and light probe capacitance `p` in pF,

```text
τlight = sqrt(q² (1 + (ωτ9)²) − 1) / ω
τbare  = τ9 − 9 (τ9 − τlight) / (9 − p)
t50    = τbare ln(2)
```

The second line eliminates the resistor using the difference between
the loaded time constants. For physically possible readings, the delay
increases with the ratio and decreases with p. Combine the lowest ratio
(`q × 0.99/1.01`) with 4 pF and the highest with 2 pF. Intersect the
bounds with the physical range from zero to `τ9 ln(2)`. The result
describes the assumed model and error ranges. The displayed numbers
are rounded for reading.

## Break the prediction

Change the AC drive from 700 to 420 mV only for the light probe on the
100 kΩ board. The apparent range shifts to **300.2–438.7 ns**, a confident
miss on a passing board. The [check](../../tests/python/check.py) asks
for the input magnitude as well and divides each output by its own
drive. That recovers the passing verdict with exact input readings.
Real uncertainty in those extra readings would widen the interval.
