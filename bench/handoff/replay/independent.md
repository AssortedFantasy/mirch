# Independent check of the reset discharge path

Run from the repository root with Python 3.10+, a C++17 compiler named
`c++`, ngspice on PATH (tested with 42), and the offline build.

```sh
python3 bench/handoff/replay/verify.py
python3 bench/handoff/replay/replay.py
```

The first command regenerates the handoff CSV. The second builds
`out/handoff/check`, compares every handoff row to a separate scalar
integration and runs independently written decks through ngspice and
Mirch. It leaves the first corner's two decks, two shorter outage decks
and `out/handoff/corners.csv` for inspection. Positive current in this CSV
flows out of the rail. This reverses the SPICE source sign.

## What was checked

With 15 kΩ, 10 nF and the new stock diode plus 1.2 kΩ discharge branch
at the specified endpoints, all 32 corners pass. Running the handoff
in a fresh directory reproduced its 64 rows byte for byte. The example
without a series resistor returned 17.820 mA.

The independent calculation in [check.cpp](check.cpp) solves
`j + Rdis Is expm1(j/Vn) = v − u` for junction voltage j using Newton's
method. Here v is reset voltage, u is instantaneous rail voltage and
Vn = 1.1 kT/q at 300.15 K. Given diode current D = Is expm1(j/Vn), it
integrates `C dv/dt = (u − v)/Rcharge − D − v/Rin` by classical RK4.
Steps end at every rail and window boundary. Reducing the plateau
step from 100 to 25 ns with ramps 40 times finer changed the four
voltages by at most 4.4 pV. The handoff's refined measurements differed
from RK4 by at most 5.9 nV and 1.5 pA. The ngspice measurements at a
20 ns step cap differed by at most 1.23 µV and 7.35 nA. These comparisons
measure agreement for the stated model.

The constant-rail ODE has a strictly decreasing right hand side in v,
so v approaches equilibrium monotonically. Before each high window
it rises from below equilibrium. To see why, normalize by H. On
a 2 µs rising ramp the maximum increase is bounded by
2 µs × (1/14850 Ω + 100 nA / 1.62 V) / 9 nF < 0.015.
Even the second rise therefore ends below 0.201, using the
[low-window bound](README.md#independent-continuous-checks). At full
rail the equilibrium ratio is at least 1 MΩ / (1 MΩ + 15150 Ω) > 0.985.
At zero rail it falls. To check the
ramp current, let d = v − u and m = du/dt during each ramp. Then

```
C d'' = −(1/Rcharge + D'(d) + 1/Rin) d' − m/Rin .
```

On each rise d' starts negative and cannot cross upward through zero.
On the fall it starts positive and cannot cross downward. Rail current
is a decreasing function of d, so its ramp extrema occur at endpoints.
The largest delivered current was 0.132619 mA at 2 µs, and the largest
returned current was 1.419568 mA at 401 µs. For ngspice, window extrema
can miss exact endpoints. The script also requests the limiting endpoints
explicitly with FIND AT and takes the more adverse result.

## How short an interruption can it tolerate?

A separate stress check samples five evenly spaced values on each of
the five independent axes. None of the 3,125 points produced a worse
margin than the endpoints. A finite grid alone cannot certify every
interior point. See the handoff's independent analytical bounds.

Keep the fall at 400–401 µs and move the recovery ramp earlier. Require
six full microseconds below 0.30 H immediately before recovery. Leave
the other windows fixed. This changes the test question. It is extra
evidence about margin, outside the specified waveform.

The latest downward crossing occurred at 419.665415 µs with 1.62 V,
10 MΩ, 14.85 kΩ, 11 nF and 1212 Ω. The time at zero rail therefore
needs to exceed approximately 24.6654 µs for this hold at that corner.
Both simulators found a failure at 24.6 µs and a pass at 24.7 µs.
Mirch measured low margins of −1.508 mV and +0.795 mV respectively.
The exact crossing time depends on the ideal rail's ability to absorb
current. A lifting or floating rail needs a different model.
