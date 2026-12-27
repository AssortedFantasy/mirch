# Where did the billionth edge go?

Follow one [pulse through an RC filter](../tests/pulse/billion.cir). Each
cycle lasts 10 ns. Mirch can locate the billionth rising edge in almost
10 seconds of *circuit time* without visiting each preceding cycle.

```sh
make -s -j4
out/mirch run tests/pulse/billion.cir --explain
```

Look for `pulse-rc` and `riseN` near 9.99999999123 s. Before trying
`--generic` or `--trace`, **shorten the run**. Both can trigger time
stepping. Keep the request for the billionth edge so we can see how
Mirch handles a question that has no answer in the first two cycles.

```sh
python3 - <<'PY'
import json, math, pathlib, subprocess

deck = pathlib.Path("tests/pulse/billion.cir").read_text()
short = deck.replace("to=10", "to=20n").replace("at=10", "at=20n")
path = pathlib.Path("out/two.cir")
path.write_text(short)
expected_ns = 1 + math.log(2 * (1 - math.exp(-1)))
for flags in ([], ["--generic"]):
    p = subprocess.run(["out/mirch", "run", path, "--json", *flags], stdout=subprocess.PIPE)
    row = json.loads(p.stdout)
    assert (p.returncode, row["solve"], row["status"]) == (1, "ok", "incomplete"), row
    stats, results = row["stats"], row["results"]
    assert results["riseN"]["status"] == "no_crossing_in_window"
    error_ns = results["rise1"]["value"] * 1e9 - expected_ns
    print(stats["method"], stats["steps"], "steps, first edge error", error_ns, "ns")
PY
```

You can check `rise1` on paper. The time constant and input ramp both
last 1 ns. At the end of that ramp the capacitor has reached 1/e volts.
The gap to 1 V then decays exponentially until it reaches 0.5 V. This
gives the formula above. Matching the first edge alone tells you little
about late ones. [The pulse test](../tests/pulse/check.cpp) also uses
half-cycle symmetry to predict the limiting waveform.

## Follow the result

1. [run](../src/main.cpp) passes the request to [BoundCase](../src/frontend.cpp).
   For this deck, `Observations::query` in [parser.cpp](../src/parser.cpp)
   turns `.measure` into a [Query](../src/query.hpp). A checked
   [.mi experiment](../src/mi_experiment.cpp) reaches the same representation
   through `crossings`.
2. In [simulate.cpp](../src/simulate.cpp), `local` tries methods eligible
   for the circuit and requested observations. [rc_pulse](../src/rc_pulse.cpp)
   checks the wiring and builds a [signal](../src/pulse_load.cpp). For this
   load, [Pulse::select](../src/pulse_wave.hpp) counts eligible cycles by
   binary search. The long run needs zero integration steps. A method can
   decline an unsupported case before returning results. A missing edge
   is itself a result.
3. With `--generic`, [the integrator](../src/transient.cpp) advances the
   circuit using `sdirk2`. [Meter::segment](../src/meter.cpp) counts
   crossings between accepted samples. Inspect `stats.sampling.rise1` for
   the interval used. A pulse can fall entirely between samples.
4. [report](../src/main.cpp) preserves the first edge even though both
   runs exit 1. Try adding `maxsteps=1` to the short deck's `.tran` line
   and run `out/mirch run out/two.cir --generic --json`. Now `solve` is `failed` with
   `E_STEPS`. An invalid probe instead gives `solve=not_run`. A
   [Python client](stream.md#use-ordinary-python) can distinguish all three.

## Choose a starting point

Run `python3 tools/test.py` with the [check IDs](../tools/testing.md) below.

| What surprised you? | Where to look next | Checks |
| --- | --- | --- |
| A node is stuck at the wrong voltage | [Trace its connections](../tests/diagnose/README.md) | `cli/diagnose` |
| The wrong probe was selected | [Native input](native.md) and [checked expressions](language.md) | `unit/parser unit/mi_experiment` |
| Results changed with solver choice | [Pulse derivation](../tests/pulse/README.md) and [event rules](../tests/meter/README.md) | `pulse meter cli/transient` |
| Adding an unrelated circuit changed the answer | [Region splitting](../src/regions.cpp) | `cli/regions` |
| An edit followed by undo disagreed with a fresh run | [Session state](../src/session.cpp) | `cli/session` |
| A new device needs different equations | [Device extension guide](core.md#change-the-physical-equations), [stamp checks](../tests/device/README.md) and [model compiler](physics-ir.md) | `unit/device unit/compiler` |

Try to break the shortcut. Connect two loads with a resistor and predict
which independence assumption fails. Use the short deck first, inspect
`--explain` and keep the smallest example that contradicts your prediction.
