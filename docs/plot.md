# Explore waveforms offline

Does the supply current settle before the output reaches its final voltage?
Save one transient and inspect both signals together.

```sh
out/mirch run examples/filter.mi --experiment charge --trace rise.csv
out/mirch plot rise.csv -o rise.html
```

Open `rise.html` in your browser. The file includes the samples, names and
plots. It works offline and needs no server. Keep it private if the data
is sensitive. Both commands expect a new output path.

- Drag across a feature to zoom all panels. **Fit** restores the full
  window. Use **+**, **−** and the arrow keys to zoom and pan.
- Click twice to pin cursors A and B. The toolbar shows B − A along the
  horizontal axis. Each signal reports its nearest recorded samples and
  their difference. On different time grids, check each sample time
  before interpreting the difference. Select **A** or **B** to move one.
- **Min** and **Max** pin the first visible sample at the indicated
  extreme. Select either cursor and press `[` or `]` to move through the
  recorded coordinates of the visible signals. Hover over a cursor
  button to inspect its unrounded coordinate.
- Use **Solo** to inspect a small signal hidden by another on the same
  scale. Toggle individual signals to change the vertical range.
- For large runs, restrict the data at the source with
  [`--trace-probe` or `--trace-window`](native.md#transient-steps-and-initial-state).
  Use `--only 'v(out)'` to select a named signal from a saved file.
  Repeat `--only` to select more signals. Omit a trailing unit like
  `[V]` when naming a measurement.

## Find a short voltage dip

The [switched buck](../examples/power/buck_switch.cir) steps its load
from 300 mA to 1.8 A. A narrow dip in the output may occur between
clock ticks. Set cursor A with **Min** on the voltage panel and B with
**Max** on the inductor current. The difference gives the separation
between sampled extrema in the visible window.

```sh
out/mirch run examples/power/buck_switch.cir --trace buck.csv --trace-window 46u 90u
out/mirch plot buck.csv --only 'v(out)' --only 'i(Lfilter)' -o buck.html
```

## Compare waveforms

Pass files together to overlay curves on their original time grids.
The reader accepts CSV, binary SPICE `.raw` in the host byte order and
structured `.npy`, all in Mirch's time-first trace layouts. A raw file
uses names like `v(high)` where a selected CSV or NumPy field would be
`high[V]`. Always verify the solve first. A failed run can leave a
partial CSV indistinguishable from a shorter successful run.

```sh
out/mirch run examples/filter.mi --experiment charge --trace base.npy
out/mirch run examples/filter.mi --experiment charge --trace load.raw dut.c=2nF
out/mirch plot base.npy load.raw --only 'v(out)' -o overlay.html
```

For a [periodic steady state](shooting.md), plot the saved orbit.

```sh
out/mirch pss examples/pss/pwm.cir --period 2u --probe out --wave --json > orbit.json
out/mirch plot orbit.json
```

## Bode plots and families of curves

Plot voltage gain and phase at every AC sweep frequency. The following
[stepped amplifier](../tests/step/bandwidth.cir) misses the unity-gain
crossing in two cases. The sweep returns exit status 1. Each trace is
still available and the page flags the incomplete measurements.

```sh
out/mirch step tests/step/bandwidth.cir --json \
  --ask 'gain vdb(out)' --ask 'angle vp(out)' > ac.jsonl
out/mirch plot ac.jsonl -o bandwidth.html
```

A [DC sweep](native.md) works the same way. Mirch draws a separate curve
for each outer drive in a two-source sweep. If a [step study](step.md)
asks only for scalars, the first step variable is the default horizontal
axis. Use `--axis` to choose another or to see scalar measurements from a
swept analysis. Step coordinates are the raw numbers from the JSON report.

```sh
out/mirch step tests/step/divider.cir --json > divider.jsonl
out/mirch plot divider.jsonl --axis temp --title 'Tap voltage vs temperature (°C)'
```

## Reading the result

The HTML stores selected data as binary64. For dense curves each
horizontal pixel keeps its first, last, lowest and highest samples
in original order. Cursor lookups use the underlying samples.
Gaps mark unresolved measurements. A failed solve stops plot generation.
Step curves sort by the selected coordinate and split repeated points
into separate passes. Lines between samples are visual guides. A peak
or crossing between recorded samples can still be missed. Check
critical decisions with the solver and refine the input grid.
