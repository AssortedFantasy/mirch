# Close a sampled loop from Python

For continuous small-signal loop gain and phase margin use [`mirch stb`](stability.md).

Should the heater turn off at 80 ms? A 10 Ω heater at 2 V dissipates
0.4 W. With 100 K/W thermal resistance and 1 mJ/K heat capacity its
temperature rise tends to 40 K with a 100 ms time constant. Read the
rise every 10 ms. Command 2 V below 18 K, 0 V above 22 K and hold
in between. Each change takes 100 µs.

```sh
make -s -j4
PYTHONPATH=python python3 examples/python/thermostat.py out/mirch
python3 tests/feedback/check.py out/mirch
```

The [thermostat](../examples/python/thermostat.py) reads **22.014872 K**
at 80 ms. It turns off for the next interval. Every decision uses the
preceding measurements. Mirch recomputes the history from zero through
each new tick, including the heat stored in the device. No device state
is saved between solves.

## Try a different plant

Here a 1 kΩ, 1 µF filter should charge whenever its voltage is below
620 mV. Start a [Python study](stream.md#use-ordinary-python) with the
same two flags as the heater. The [helper](../python/mirch/feedback.py)
uses the general integrator's accepted samples and checks the recorded
stop time, point measurements and units.

```python
from pathlib import Path
from tempfile import TemporaryDirectory
from mirch import study
from mirch.feedback import PwlDrive

drive = PwlDrive(ticks=6, period=.001, ramp=.0001, initial_drive=0)
with TemporaryDirectory() as directory:
    path = Path(directory) / "filter.cir"
    path.write_text(f"""{drive.source("Vcmd x 0")}
R1 x y 1k
C1 y 0 1u
.tran to={{fb_stop}} maxstep=80u rtol=1e-6 atol=1e-8
.end
""")
    with study(path, mirch="out/mirch", generic=True, record=True) as plant:
        result = drive.run(plant, probe="v(y)", unit="V", initial_reading=0,
                           decide=lambda history: int(history[-1].value < .62))
        for point in result.samples:
            print(point.time, point.drive, point.value)
```

The first row at zero checks the known starting reading. Omit
`initial_reading` to measure it with an extra solve holding the initial
drive for one tick. Each subsequent row gives the time in seconds, the
drive just applied and the resulting reading. Use `result.answer` to
inspect the final solve, including the status of any extra measurements.
A callback receives an immutable tuple ending at the decision time.
Keep callbacks deterministic and free of side effects. They can run
many times on earlier histories and on predictions.

Generate the source for the largest tick count you need. On a frozen
plant, run another `PwlDrive` with the same or fewer ticks to change
the ramp, period or initial drive. The whole source follows the edited
clock, including knots after the requested stop. All knot times must
remain representable. Regenerate older saved sources with fixed knot
times before shortening a run.

Keep the `fb_` names private. Only the generated source may use command
parameters, and only the transient stop may use `fb_stop`. Reusing a
future command as a component value could change the past.

Use a fixed maximum step, for example `.tran to={fb_stop} maxstep=20n`.
A positional `.tran 200n {fb_stop}` can change the integration limit from
20 ns to 40 ns as the horizon grows from 1 µs to 2 µs. The replay checks
the effective limit in each record before comparing earlier decisions.
It still requires every earlier reading to agree exactly.

## When prediction helps

The default `lookahead=1` solves through the next tick. With a longer
window, `predict(history, command)` estimates the next reading. Omitting
it holds the last reading constant. This proposes commands for one
longer solve. Python checks every earlier reading for exact agreement
and recomputes the decisions in order from the returned measurements.
At the first wrong guess it discards that interval and everything after
it. A changed accepted reading or inconsistent decision raises
`ValueError`. Solver and worker failures propagate even during prediction.

The filter shows why the checks matter. An ideal 1 V step predicts
632.12 mV at 1 ms and would command zero. The ramp leaves **613.10 mV**.
The [test](../tests/feedback/check.py) verifies that five proposed
commands are discarded and the second interval stays at 1 V.

The heater forecast assumes an immediate step and an estimated equilibrium
rise at 2 V. On the [cbc5735](https://github.com/AssortedFantasy/mirch/tree/cbc573589d151becce8d8d5c7d329324e3240e43)
source tree with this client, every strategy returned the same 64 commands
and readings. Counts include all replays. Accepted steps omit Python,
parsing, initialization and rejected attempts, so they cannot establish
a wall-time speedup.

| Window | Forecast | Solves | Accepted steps | Discarded intervals |
|---:|---|---:|---:|---:|
| 1 | Causal | 64 | 117,446 | 0 |
| 8 | Hold | 20 | 40,041 | 87 |
| 8 | 32 K | 11 | 22,052 | 18 |
| 8 | 40 K | 8 | 15,547 | 0 |
| 8 | 48 K | 11 | 22,474 | 19 |
| 64 | 40 K | 1 | 2,859 | 0 |
| 64 | 48 K | 11 | 33,454 | 300 |

## What could still be wrong?

- **The reading uses future information.** Keep the generated PWL knots
  even for a constant command. The helper requires a point measurement
  whose accepted interpolation interval ends at the tick. A
  [crossing](../tests/meter/README.md#when-could-a-controller-act) can
  need later confirmation. Even at zero, `init=given` can use the first
  ramp's slope. With a 1 nF capacitor across the source, commanding 1 or
  2 V in 100 µs gives −10 or −20 µA at time zero. The helper refuses
  that initialization mode.
- **The plant depends on the forecast.** Checking a measured prefix
  cannot establish that every hidden state is identical. A successful
  single forecast has no earlier run to compare against. Verify the
  commands and readings against `lookahead=1` on each new plant.
- **A small integration error flips a bit.** The independent test
  integrates squared ramp voltage against thermal decay, then solves
  the hold exactly. The largest nominal discrepancy is 16.9 µK. With
  half the maximum step and tenfold tighter tolerances it falls to
  1.76 µK or less. Move the threshold to 22.014860 K. The nominal run
  turns off at 80 ms. The refined run stays on, agreeing with the
  independent 22.014855 K prediction. Forecast agreement alone cannot
  resolve such a close decision.
