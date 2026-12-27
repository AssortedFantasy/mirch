# Can the multiplier start at every word?

Predict the answer with integer multiplication. Then ask the electrical
questions. Will every output start at the right rail? How late does the
last bit settle after a carry propagates? If two choices of time grid
agree on that delay, will they agree on the charge taken from the rail?

[The driver](multiplier.py) builds an unsigned 4×4 column compressor using
the public [ASAP7 RVT schematic library](../../examples/asap7/README.md).
Sixteen AND2x2 cells form the partial products. Each of twelve FAx1 cells
takes the next three signals in one column, with ground for a missing
third input. A pair of INVx1 cells restores the complemented sum and carry.
Append the sum to that column and the carry to the next. The resulting
52 cells contain 432 CMG 107 transistors. Use TT at 25 °C, 700 mV,
ideal drivers and 2 fF per product bit. There are no extracted wires.

## Replay

Prepare a model-enabled binary and the single-corner TT design with
`process.osdi` and the positional RVT library as in the
[cell example](../../examples/asap7/README.md). Run its process and cell
verification commands before measuring. Use trusted model modules only.
Continue from the project root in that shell.

```sh
export MIRCH="$solver" ASAP7="$design"
run=$(mktemp -d)
python3 bench/pdk/multiplier.py dc --jobs 4 --report "$run/dc.jsonl"
python3 bench/pdk/multiplier.py tran --b 15 --report "$run/many.jsonl"
python3 bench/pdk/multiplier.py tran --b 9 --report "$run/carry.jsonl"
tail -1 "$run/dc.jsonl"
tail -1 "$run/many.jsonl"
```

Each case starts a new process. A failing case remains in the report.
The script exits nonzero for any failure or excessive grid difference.
For a quick replay, isolate one DC word or one transient control. The
single-control run checks logic and measurements only.

```sh
python3 bench/pdk/multiplier.py dc --a 7 --b 9 --report "$run/one.jsonl"
python3 bench/pdk/multiplier.py tran --width 2 --controls trial \
    --emit "$run/decks" --report "$run/small.jsonl"
"$MIRCH" --osdi "$ASAP7/process.osdi" "$run/decks/u2-1-3-trial.cir"
```

Reports and emitted decks require new filenames. Keep them outside Git.
Use `--width 3` for an intermediate topology. Use `--timeout` to change
the 600 s limit per child process.

## Read the result

* DC covers all 256 ordered input pairs. Checks require eight finite
  voltages, each within 70 mV of its predicted rail. A bit in the
  opposite rail band gives `wrong`. Other misses give `out_of_band`.
  A failed solve retains its error code, separate from both verdicts.
* Transients start at A = 7 and ramp to 8 over 50–70 ps with B fixed.
  Check the products at 40 and 800 ps. With B = 15 expect 105 → 120.
  With B = 9 expect 63 → 72. Use `--a`, `--after` and `--b` to change
  the launch. Measure the latest entry into each final logic band
  (high ≥ 630 mV or low ≤ 70 mV) through 800 ps, starting at 50 ps.
  The reported `ready_s` is the latest of these eight absolute times.
  A bit that ends where it started can leave the band and return.
  This is a sampled estimate and can miss intersample excursions.
* Also record min and max on each output and signed Vdd charge from
  50 to 800 ps. The current reference points **into** the source.
  Multiply by −0.7 V for energy delivered. Compare all bit times,
  both extrema, each sampled voltage at 40, 250, 400 and 800 ps,
  and the charge against the last requested profile in the table below.
  Missing comparisons stay absent if the reference fails. Screen with
  the [ASAP7 cell budgets](../../examples/asap7/README.md) of 100 fs,
  0.5 mV and 5 aC. These are sensitivity checks on this grid family.
  The same engine can share a timing or charge error at every resolution.

| Profile | Maximum step | Relative tolerance | Absolute tolerance (V) |
| --- | --- | --- | --- |
| loose (opt in) | 5 ps | 10⁻³ | 10⁻⁵ |
| trial | 2 ps | 10⁻⁴ | 10⁻⁶ |
| fine | 1 ps | 5 × 10⁻⁵ | 10⁻⁷ |
| default | automatic | 10⁻⁵ | 10⁻⁸ |

The first JSON line records the request count, executable, model and cell
hashes, allowed CPUs and load. Each `case` includes the deck hash, full
reply in SI units and wall seconds from generation through consumption.
Read `case.reply.stats` for the method, unknowns, accepted steps,
rejections, Newton iterations, linear solves, factorizations and
factor columns. Timed-out processes can have no reply. The final
`summary` gives case counts, differences, total simulator CPU seconds,
largest child peak RSS (KiB on Linux) and campaign wall seconds including
setup and row writes. Per-case CPU seconds apply only to sequential runs.
The child RSS also includes the launcher's footprint at fork.
