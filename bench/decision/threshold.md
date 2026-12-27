# At what receiver threshold does the better choice change?

Suppose either input of a two-input NAND can take a late rising signal.
Which one gets the output low sooner? A 50% measurement hides an assumption
about the next stage. We can find the intervals of receiver thresholds that
would change the answer from just two traces per operating condition.

## A process example

Use the [SKY130 NAND](../../examples/mi/sky130/README.md) with a 1.8 V
supply, a 10 fF load and ideal wires. The pin with the earlier first
falling crossing must lead by **strictly more than 0.1 ps**. The margin
is an engineering choice for this example. Keep the full intervals in
the JSON output for scripts. The table rounds voltages to the nearest mV.

| Input ramp | Process and temperature | Receiver threshold | Result |
|---|---|---|---|
| 100 ps | All tested combinations | 0.36 to 1.44 V | A wins throughout |
| 300 ps | Typical, 27 °C | Below 1.159 V | B wins |
| 300 ps | Typical, 27 °C | 1.159 to 1.176 V | Margin unresolved |
| 300 ps | Typical, 27 °C | Above 1.176 V | A wins |
| 300 ps | Fast, −40 °C | 0.36 to 1.44 V | A wins throughout |
| 300 ps | Slow, 125 °C | 0.36 to 1.44 V | B wins throughout |

Thus for the 300 ps ramp **no threshold in this range settles the choice
across all tested conditions**. A better next question is which corners
the receiver must actually tolerate. The 100 ps result is robust across
these samples. Intermediate input slew, temperature, device mismatch,
wiring and the receiver's dynamics remain open.

Generate 72 pairs from three process corners, three temperatures, two
ramps, Mirch and ngspice 47, and two resolutions per engine. Use the
[pinned public cache](../pdk/README.md) and a [combined build](../../docs/models.md).
The exporter records both raw and checked deck hashes, controls and
launch times beside the data. It preserves the first fall past 0.30 V.
`--match` selects a literal substring of the case name.

```sh
work=$(mktemp -d)
python3 examples/mi/sky130/thresholds.py "$cache" "$work/pairs.jsonl" \
    --mirch out/models/mirch --ngspice "$NGSPICE" --jobs 4
for subset in /100/ /300/ tt/27/300/
do
    python3 bench/decision/threshold.py "$work/pairs.jsonl" .36 1.44 \
        --margin 1e-13 --match "$subset"
done
```

The original 1,272,721 samples gave a maximum refined difference of
5.09 fs per midpoint delay and 5.51 fs for B minus A across engines.
The two engines share BSIM4 code. Their agreement checks deck lowering
and integration. It leaves possible shared physics errors. An early pulse
can still change which arrival the measurement selects. Always check
the [capture requirement](../session/which_transition.md).

## Use traces from another simulator

Supply one JSON object per line. Use unique names and arrays `a` and `b`
of [time in seconds relative to launch, voltage in volts] pairs. Times
must strictly increase. Start both traces above the whole requested
interval for falling arrivals or below it for `--rising`. For example,
this first signal touches 1 V, rebounds, then finally falls to zero.

```json
{"name":"rebound","a":[[0,2],[1,1],[2,1.5],[6,0]],"b":[[0,2],[4,0]]}
```

For thresholds from 0.5 to 1.5 V, B wins below 1 V. A wins at 1 V
and above. Preserve that exact endpoint. A plateau can change the
winner without any voltage at which the two arrival times coincide.

`--json` includes each pair and the combined decision. `A` or `B`
requires every supplied pair to clear the specified margin. `depends`
has witnesses on opposite sides of the margin. `close` includes a tie
or insufficient separation. `missing` means at least one trace did not
reach that threshold. A missing transition needs investigation before
comparison. The interval brackets and exact rational endpoints in JSON
distinguish even a singleton tie.

## How it works

Negate falling waveforms so a first arrival always sets a new running
maximum. Each record increase covers the levels strictly above the old
record through the new one, inclusive. Invert that original segment
linearly. Merge both lists by voltage. Over each common interval the
difference in first arrival times is affine, so solve for both margin
boundaries directly. Check knots separately because the next piece can
jump after a plateau or reversal.

The [implementation](threshold.py) compares the time ranges first.
Disjoint segments often settle the entire interval with one comparison.
Only overlapping ranges need rational arithmetic on the parsed samples.
This shortcut reduced one full run from 15.37 s to 1.39 s with identical
JSON. That timing includes reading 53 MiB and reporting all decisions.
It excludes generating the traces. The [test](../../tests/threshold/check.py)
rescans the original segments at boundaries and in open intervals, including
a decision interval only 2⁻⁴⁸ V wide.

The calculation is exact for straight lines between the given binary
samples. It cannot establish that a real waveform passed through a
threshold, rule out an unsampled pulse, or bound interpolation error.
In particular, restrict the interval to a resolved part of the swing.
[Near a rail](../../tests/cases/README.md), an apparent event can be a
numerical overshoot.
