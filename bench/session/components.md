# What does a large cell library cost when I use one cell?

Each worker writes 5,000 [checked components](../../docs/language.md#share-components-between-designs).
Each wraps one resistor. The design instantiates only the last cell,
connects it to 1 V and measures the current into the source.

```sh
make -s -j4 out/mirch
python3 bench/session/components.py out/mirch --runs 5 > out/components.jsonl
python3 bench/session/components.py out/mirch --runs 5 --cells 1 > out/one.jsonl
```

Pass multiple executables as positional arguments to alternate their
order between trials. [The script](components.py) reports nanoseconds
from the launch of a fresh Python worker through returning every answer.
This includes generating and writing both library and design, launching
Mirch, solving, parsing all replies and shutdown. The worker uses
`--stream --reuse`. Scoring is outside the timer.

* **Cold** runs just the initial binding with the cell's default 5 MΩ.
* **Sweep** starts there, edits through 1–39 kΩ on frozen input and
  restores the default on the last of 41 rows.
* **Experiment** also switches to a second experiment with an additional
  1 MΩ on every odd row, using the same source snapshot.
* **Topology** alternates two *named* root files with and without a 100 kΩ
  shunt. Each live request must see any library changes.

The expected current equals the negative sum of branch conductances
times 1 V. The added branches draw 1 µA and 10 µA respectively. A missing
response or relative error above 1e−12 fails the comparison.

## Results

Median full-script wall time in ms over five alternating runs on shared
Linux x86-64 hardware with Python 3.12.3 and GCC 13.3, Makefile defaults.
The first prototype reparsed the library on each experiment
or topology change and indexed every definition on each binding. The
second prototype shares immutable, indexed definitions for a lexical
path when its contents match. Each alias still gets its own parameter
bindings and model selections. A live request checks every source,
including nested imports. Frozen requests use the captured sources.

| Definitions | Implementation | Cold | Sweep | Experiment | Topology |
|---:|---|---:|---:|---:|---:|
| 1 | First | 19.33 | 18.87 | 22.49 | 21.77 |
| 1 | Indexed | 19.98 | 18.93 | 19.71 | 20.32 |
| 5,000 | First | 38.25 | 65.14 | 360.89 | 324.40 |
| 5,000 | Indexed | 39.13 | 40.70 | 40.25 | 40.49 |

All 2,480 replies met the current check. For 5,000 definitions the
experiment scripts took 327–365 ms before and 38–42 ms after. Peak Linux
child RSS including inherited pages fell from 35,964 to 17,792 KiB in
that comparison. Cold times overlapped. With just one definition most
time went into starting the worker and simulator.

This deliberately stresses parsing and binding. The circuit is tiny.
A circuit using many compact devices can spend much more time evaluating
those devices or solving their interconnections. See the separate
[SKY130 geometry comparison](sizing.md).
