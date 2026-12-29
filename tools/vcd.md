# Inspect a transient in GTKWave

Open the accepted samples alongside a logic interpretation of the output.
Run from the checkout root. Use fresh filenames and check the solver exit
status first. A failed simulation may leave a partial CSV.

```sh
out/mirch examples/filter.mi --experiment charge --trace out/rise.csv \
  --trace-probe high --trace-probe charge_in &&
python3 tools/vcd.py out/rise.csv out/rise.vcd --logic 'high[V]=0.1,0.9'
gtkwave out/rise.vcd
```

Expand `mirch` and add `ch1_high_V`, `ch1_high_V_logic` and `ch2_charge_in_A`.
Choose an analog display for the real signals. The last one shows the
current behind the charge integral. The converter streams
[Mirch CSV, NPY and native-endian RAW](../tests/trace/README.md) with
Python 3.10+. Use the exact trace column name. For this probe, RAW uses
`v(high)` where CSV and NPY use `high[V]`. Each VCD reference includes its
column number. A comment records the original name.

Repeat `--logic 'COLUMN=LOW,HIGH'` for additional wires. Give both bounds
in the signal's SI units. Values at or below LOW read as 0 and values at or
above HIGH read as 1. Anything between reads as x, including at startup.
Each change appears at the **first recorded sample** with the new value.
A short glitch between samples can disappear. For a crossing time use a
[native measurement](../docs/native.md) and check sensitivity to step size.

For digital inspection alone, keep only the decoded changes and the first
and last sample times. The optional second command uses GTKWave's FST tool.

```sh
python3 tools/vcd.py out/rise.csv out/events.vcd --logic 'high[V]=0.1,0.9' --logic-only
vcd2fst out/events.vcd out/events.fst
```

## Time resolution

The default tick is 1 fs. Set `--timescale 10ps` for a coarser grid.
Use 1, 10 or 100 with s, ms, us, ns, ps or fs. Times stay relative to the
simulation origin, including for windowed traces. Each timestamp rounds
once to the nearest tick, with ties rounded up. A tick beyond signed
64-bit range needs a coarser scale. Unless `--logic-only` is selected,
`time_s` keeps each original binary64 time in seconds.

Mirch can mark the two limits of a jump with adjacent floating-point
times. When these share a tick, the file stores the changes in order and
the converter warns. Other collisions stop the conversion unless you
give `--allow-same-tick`. Viewers can hide earlier changes on a tick.
Keep the original trace for numerical work. The converter publishes
a completed file using a hard link and never replaces existing output.

## Check the reader

```sh
python3 tests/vcd/check.py out/mirch
# Optional round trip with PyVCD and vcdvcd installed
python3 tests/vcd/check.py out/mirch --independent
```

A 1 pF capacitor on a triangular drive draws +1 mA then −1 mA at 1 ns.
Both changes survived GTKWave 3.3.116 conversion through FST. Its text
re-export rounded both timestamps to 1 ns. The original VCD retains the
two distinct values of `time_s`.
