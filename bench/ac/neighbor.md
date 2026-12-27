# Can one resistor rescue a quiet wire?

Two long wires run side by side. Drive one with a 1 V sine wave and hold
the other at 0 V at its source. A receiver needs **at least 500 mV** at the
far end of the driven wire. How much signal leaks onto its neighbor?

At 1 kHz, 122 of 256 receiver loads work with a 50 mV interference limit.
Tighten that limit to **25 mV** and every choice fails. You have room for
one more resistor at the quiet end. Would adding a second 12 kΩ resistor
in parallel with the first fix it?

```sh
make -sj2
python3 bench/ac/neighbor.py
```

Run from the repository root with the offline core and Python 3.10+.
The last two columns follow one load, **13,745 Ω in parallel with 10.66 nF**.
Of the original choices delivering enough signal, it gave the least
interference. Both voltages are AC magnitudes.

| Change | Loads meeting both limits | Signal | Quiet wire |
|---|---:|---:|---:|
| Original, 1 kHz, 50 mV allowed | 122 / 256 | 501.820 mV | 31.850 mV |
| Allow just 25 mV | 0 / 256 | 501.820 mV | 31.850 mV |
| Add 12 kΩ in parallel | **94 / 256** | 502.036 mV | 22.216 mV |
| Double the frequency to 2 kHz | **0 / 256** | 378.520 mV | 34.086 mV |
| Restore 1 kHz and the original resistor | 0 / 256 | 501.820 mV | 31.850 mV |

The extra resistor gives the current coupled through the capacitors an
easier path to ground. At 2 kHz the capacitors conduct more readily.
Even among the 41 loads still delivering 500 mV, the quietest gives
**40.124 mV** of interference. Picking another load from the list cannot
save the 12 kΩ fix.

## Find one load that works at both frequencies

Try a smaller resistor. Then give the quiet driver some resistance of its own.

```sh
python3 bench/ac/neighbor.py --extra-ohm 3900
python3 bench/ac/neighbor.py --extra-ohm 3300
python3 bench/ac/neighbor.py --extra-ohm 3300 --driver-ohm 1000
```

| Extra resistor | Quiet driver | Least interference at 2 kHz with enough signal | Same load passes at 1 and 2 kHz |
|---|---:|---:|---:|
| 3.9 kΩ | Ideal | 25.159 mV | 0 / 256 |
| 3.3 kΩ | Ideal | 22.840 mV | **31 / 256** |
| 3.3 kΩ | 1 kΩ | 25.634 mV | **0 / 256** |

Among loads delivering 500 mV at 2 kHz, **20,639 Ω in parallel with
5.24 nF** gives the least interference in all three cases.
With 3.3 kΩ and the ideal driver it receives 615.717 mV at 1 kHz and
502.507 mV at 2 kHz. The extra 1 kΩ weakens the path back to ground.
It costs us every passing choice even though the signal still reaches
502.057 mV at 2 kHz.

**Try a constraint of your own.** Keep the 1 kΩ driver. How large can the
extra resistor be if you need one load to work at both frequencies? Bring
a passing pair and a nearby miss. You can also add `--limit-mv 26` to the
last command to change the receiver requirement. The limits here are
illustrative. A pass covers these two tones with exact components. It says
nothing about intermediate frequencies, tolerances, transient glitches or
what happens when the quiet wire must drive a signal.

## Check the numbers

The [script](neighbor.py) uses the [session benchmark](../session/run.py)
to generate 256 distinct resistor and capacitor pairs. Each wire has
1,000 sections of 10 Ω series resistance followed by 10 pF to ground.
A 3 pF capacitor connects corresponding nodes after each resistor.
The quiet receiver has 12 kΩ in parallel with 2 nF. Adding a second
12 kΩ resistor makes 6 kΩ, so the script edits that single resistance.
At the source, the quiet driver's resistance adds directly to the first
10 Ω because no other element connects between those two resistors.

The independent calculation starts with a guess for the two far-end
voltages. Add the load currents, including the extra resistor separately.
Walk back one section at a time, adding shunt currents and then the
voltage drop across each series resistor. The coupling current enters
one wire and leaves the other. Two guesses, (1, 0) and (0, 1) volts,
give two source voltage pairs. Solve for the linear combination that
produces (1, 0) volts **at the sources**. The same combination gives the
drive current, with its sign reversed to count current entering the source.

Each of the four script runs above completed 1,024 solves in a single
[Python study](../../docs/stream.md#use-ordinary-python).
Both calculations agreed on every decision. Each real or imaginary component
has an allowance of 10 nV or 1 pA. The largest difference used less than
2.15 × 10⁻⁶ of that allowance. Undo reproduced all six readings exactly for every original load.
Both calculations assume the same physical model.

Add `--output out/neighbor.jsonl` to save all rows to a new file.
Each `measured` and `predicted` array contains real and imaginary parts
in order for the driven voltage (V), quiet voltage (V) and drive current (A).

## When reuse pays

**256 loads in 44.55 ms, down from 483.71 ms** in an earlier local run.
That clock covers the original 1 kHz electrical sweep only. The receiver
limits, second termination and 2 kHz follow-up above are separate.

Both modes of the [session harness](../session/README.md) keep one Mirch
process alive and name the file on every request. Ordinary batch
(`fresh`) solves the whole network each time. Live reuse (`live`) adds
`--reuse`. It checks for file changes and can solve just the terminals
after computing how the interior responds to their voltages. Ask only
once, or add a 7 kΩ bridge between the far ends and remove it again,
and there is little chance to recover that setup cost.

| Script (1,000 sections per wire unless indicated) | Ordinary batch | Live reuse | Busy host, ordinary | Busy host, reuse |
|---|---:|---:|---:|---:|
| One query | 31.34 | 35.24 | 86.60 | 81.70 |
| 256 loads | 483.71 | **44.55** | 1081.90 | **150.89** |
| Bridge and undo, three queries | 42.41 | 50.49 | 82.24 | 122.71 |
| Shorter wires, 8 sections each, 256 loads | 38.64 | 32.91 | 92.25 | 72.41 |

Median wall milliseconds over six trials, alternating mode order. Each
trial starts a fresh Python worker. The timer includes circuit generation,
simulator startup, reading all six measurements per case and returning
the results to the controller. Checking the benchmark's independent
even and odd mode calculation happens outside the timer.

The long sweep took 475.18–489.30 ms versus 43.85–45.05 ms, a **10.86×**
ratio of medians. A repeat during concurrent builds gave 918.12–1176.47
versus 83.19–193.45 ms (**7.17×**). The busy ranges overlap for every
other row. Peak simulator RSS on the long sweep went from 10.34 to
11.25 MiB in the first series and 10.44 to 11.50 MiB in the repeat.
Python worker peaks reached 112.50 MiB including inherited pages.
All 72 scripts per series passed the same 10 nV and 1 pA limits.
The worst component used less than 1.51 × 10⁻⁶ of its allowance.
All bridge undos reproduced the first readings exactly.

### Replay the timing

The earlier measurement and the busy repeat used the core and harness from
[cbc5735](https://github.com/AssortedFantasy/mirch/commit/cbc573589d151becce8d8d5c7d329324e3240e43),
Makefile defaults, GCC 13.3, Python 3.12.3 and a shared Ryzen 9 7950X
with warm files. The first series allowed four logical CPUs. The repeat
allowed all 32. Executable SHA-256 prefixes were `741d703c4bfe` and
`88bc61cb14be` respectively. The receiver experiment used the latter.

```sh
(
  set -e
  for n in 1000 8; do
    for i in 1 2 3 4 5 6; do
      if [ $((i % 2)) = 1 ]; then set -- fresh live; else set -- live fresh; fi
      python3 bench/session/run.py --n "$n" --edits 256 --modes "$@" \
        --out "out/reuse-$n-$i.jsonl"
    done
  done
)
```

Each JSONL file has a header with executable and script hashes, then
one record per mode and task. Group `wall_ns` by size, `question` and
`mode`. The records also include every load, measurement and signed error.
