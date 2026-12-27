# Transition time and supply energy

[rail.mi](rail.mi) asks two questions of one charging capacitor.

```text
transition = elapsed(low, high)
energy = delivered(drive, charge)
low = crossings(step.v(out), rising=supply/4).first
high = crossings(step.v(out), rising=3*supply/4).first
charge = integral(step.i(drive.p), from=250ns, to=1.5us)
```

The names may appear in either order. Each operation takes two names
from the same experiment. Both run after the trajectory has been measured.

* `elapsed(a, b)` returns the signed difference b − a in seconds. Select
  each event explicitly. A negative value means b occurred first. This
  operation does not search for a later event or infer causality.
* `delivered(source, charge)` returns net energy in joules over the charge
  integral's time window. The current reference enters the positive
  terminal, so delivery is −VQ. A negative result means the source
  absorbed energy. Mirch checks that the charge comes from this particular
  independent DC voltage source, including inside a component. The voltage
  comes from the experiment after parameter and source edits. A varying
  source would require integrating instantaneous power and is rejected.

A missing or uncertain event gives the interval that status with no
numeric value. Uncertainty takes precedence when one event is missing
and the other uncertain. Unrelated measurements remain available.
Energy outside the numeric range gets `out_of_range`. These operations
carry the accuracy limits of their inputs. Subtracting two late crossing
times can lose relative precision on a very short interval.

## Replay

```sh
make out/mirch out/check-mi_derived
out/mirch run tests/mi_derived/rail.mi
out/check-mi_derived
python3 tests/mi_derived/check.py out/mirch
```

Here τ = RC = 1 µs. The capacitor rises from 25% to 75% in τ ln 3,
about 1.098612 µs. The 1 V source delivers
CV²(exp(−0.25) − exp(−1.5)) ≈ 555.671 pJ during the specified window.
This measures source delivery including resistive loss. The checks cover
both the exponential and general transient paths, reversed polarity,
a capacitor driving energy back into the rail, nested source overrides,
a second load and a missing event.

## Which rail delivers less?

Ask for the full run alongside the existing late-window measurement.

```sh
for r in 250Ohm 1kOhm; do
    out/mirch run tests/mi_derived/rail.mi feed.value="$r" \
        --ask 'total = delivered(drive, q_total)' \
        --ask 'q_total = integral(step.i(drive))'
done
```

| Feed | 25–75% rise | Delivery from 250 ns to 1.5 µs | Delivery from 0 to 3 µs |
|---:|---:|---:|---:|
| 250 Ω | 274.653 ns | 365.401 pJ | 999.994 pJ |
| 1 kΩ | 1098.612 ns | 555.671 pJ | 950.213 pJ |

The window reverses the ordering. The faster circuit has already drawn
more of its charge by 250 ns. The slower one still has charging to do at
3 µs. Let both settle fully and both draw 1 nJ.
