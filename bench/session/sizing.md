# How much should a width edit cost?

A single SKY130 transistor can import hundreds of geometry bins. Measure
the drain supply current at 1 V drain, 1.2 V gate and 150 nm length. Cycle
through 650, 970, 1,030 and 1,500 nm width three times. Each case must
select its own model and effective instance geometry. The first width
draws 107.84 µA and the last draws 244.91 µA.

## Reproduce

Use a BSIM4 build and a generated SKY130 TT `process.inc`. The example
below fetches the pinned inputs once. Omit `--fetch` for a populated
cache. Put an earlier executable before the current one to compare both.

```sh
out/mirch-models pdk init sky130 out/tt-design --cache out/sky-cache --fetch --corner tt
python3 bench/session/sizing.py out/tt-design/process.inc out/mirch-bsim4 \
    --output out/widths.jsonl
```

The [driver](sizing.py) alternates engines, launches a fresh Python
interpreter per script and returns all answers. The timer includes
generating the circuit, starting the simulator, binding, solving, decoding
and returning the results. Card generation and correctness scoring happen
outside the timer. A new JSONL artifact records hashes, observations,
in-process timings, wall times and child peak RSS.

* Cold sends one request. Frozen sends twelve width requests and names
  the original deck only on the first row. Live names it on every row.
* Topology keeps the first width, adds a 10 kΩ shunt at the drain, then
  returns to the first design. The current through the voltage source
  should change by −100 µA and return to its original value.
* Independent native bindings at each width supply the current reference.
  The limits are 1e−12 relative or 1e−16 A absolute. This checks reuse,
  parsing and equivalence of the two inputs. The physical model is shared.

## Measured results

Three alternating trials with warm files on Linux, Python 3.12.3,
GCC 13.3 `-O3 -g0 -std=c++20`, BSIM4 build. Compared `0842ecb`
with `933b453`. The TT library had 807 models in 3,455,949 bytes,
SHA-256 `e377e42d6210449eb41bb53782e00e7f8779c90fbdd73270fd265312149c0938`.

| Input and implementation | Cold ms | Frozen ms | Live ms | Topology ms | Later frozen row µs |
|---|---:|---:|---:|---:|---:|
| Native before | 163.74 | 1,541.31 | 1,528.02 | 431.76 | 125,188 |
| Native after | 54.22 | 54.34 | 57.92 | 105.39 | 10.36 |
| Checked before | 97.80 | 100.03 | 100.99 | 229.38 | 46.04 |
| Checked after | 56.55 | 52.86 | 57.36 | 55.27 | 17.18 |

The first four columns are median full-script wall times. The last column
uses the median of simulator `stats.seconds` after the first row, excluding
transport and JSON. Live rows still took 287 µs native and 284 µs checked
after the change. They read and compare all input bytes. Across all paths,
peak child RSS was 25,172 KiB before and 20,784 KiB after. No case failed,
and all reported currents matched the reference exactly.

The full frozen script ran 28.4 times faster for native input and 1.89
times faster for checked input. The three native wall times ranged from
1,500 to 1,573 ms before and 52.89 to 54.90 ms after. Checked times
ranged from 97.39 to 102.05 ms before and 52.70 to 54.65 ms after.
The short scripts now spend most of their time starting Python and loading
the library. A native topology replacement still loads the whole new deck.

## What gets reused?

A diagnostic build counted calls to `mirch_bsim4_build` in the twelve-row
frozen run using the linker's `--wrap` option. Native input built four
contexts in both versions. Checked input went from twelve to four. The
[identity tests](../../tests/model_library/check.cpp) retain the old
objects while checking reuse, bin selection, temperature changes, failed
edits and changed source bytes.

The earlier native rebind validated 807 cards twice per direct width
edit, first to discover patchable fields and then to bind the circuit.
The new native binding keeps one immutable table per source snapshot.
It records every parameter value read by the model cards. A change to
any such value invalidates the table, even on an unused card. Every
geometry edit still selects a bin and binds new device dimensions.

Checked designs already kept parsed imports within a frozen source. Each
new checked root can reuse imports at identical lexical paths only after
checking all the corresponding source bytes. It builds a new circuit and
new device contexts. Within one snapshot both input forms retain at most
32 BSIM4 setups, keyed by revision, polarity, card, temperature, geometry,
instance parameters and worker lane. Larger working sets can evict entries.
See [script and snapshot semantics](../../docs/stream.md#sweep-geometry-through-a-model-family).
