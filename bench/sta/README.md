# Which NAND pin gets the slower input?

Route `x` to **U1.B** for this 11 fF example if both inputs may switch
together. Routing it to U1.A wins for `x` alone. At 12 fF **neither**
pin meets the same 189 ps limit. The deadline is illustrative, chosen
after a slew survey to expose the decision. The ordering changes even
without a deadline.

```text
 x (70 ps) ─┐
            U1 NAND2 ── y1 ── U2 INV ── y
 z (35 ps) ─┘           6 fF           11 fF
```

[handoff.py](handoff.py) measures the cells in Mirch, writes a Liberty
library and runs OpenSTA on two Verilog designs differing only by the
U1 input assignment. The connected path and simultaneous launches are
absent from the characterization data. Mirch and ngspice then simulate
both designs at transistor level.

## Replay

Use Python 3.10+, [Mirch with BSIM4](../../docs/models.md),
[ngspice 47 with KLU](../../docs/references.md) and
[OpenSTA](https://github.com/The-OpenROAD-Project/OpenSTA). From the
repository root with `sta` on PATH, `out/mirch` and the default
reference installation, run

```sh
work=$(mktemp -d)
cache="$work/sky130"
python3 bench/pdk/sky130.py fetch "$cache"
python3 bench/sta/handoff.py "$cache" "$work/11" --show
python3 bench/sta/handoff.py "$cache" "$work/12" --load-ff 12 --show
(cd "$work/11" && sta -no_init -exit B-xz.tcl)
out/mirch --trace "$work/b.csv" "$work/11/B-xz-mirch.cir"
```

With a [verified cache](../pdk/README.md), skip `fetch` for an offline run.
Use `--mirch out/mirch-bsim4`, `--ngspice PATH` or `--sta PATH` to select
other installations. Use `--limit-ps` for a different deadline. A load
outside 3–18 fF stops the experiment before simulation. Each output
directory must be new. Keep third-party inputs and generated decks local.

The reader test needs neither models nor SPICE. Passing `--sta` exercises
an actual Liberty import and a deliberately changed slew axis.

```sh
python3 bench/sta/test_timing.py --sta "$(command -v sta)"
```

On compatible Linux x86-64 hosts, the tested [Debian bookworm
package](https://packages.debian.org/bookworm/amd64/opensta/download)
can also be unpacked locally with its runtime dependencies already present.
Use `--sta "$work/tool/usr/bin/sta"` and that executable for direct replays.

```sh
curl -fL https://deb.debian.org/debian/pool/main/o/opensta/opensta_0~20191111gitc018cb2+dfsg-1_amd64.deb -o "$work/sta.deb"
echo "a7e48ea4fb0c3d96c3cf9f65514f6d5e557ebbd6f4a4b9017c6b511b117c7dbc  $work/sta.deb" | sha256sum -c - &&
    dpkg-deb -x "$work/sta.deb" "$work/tool"
```

## The counterexample

Base `cbc5735`, [BSIM4 build](../../models/bsim4/README.md) with
`--mirch out/mirch-bsim4`, SKY130 HD TT, 25 °C, 1.8 V, OpenSTA 2.0.17.
Times in ps from the input midpoint to the output midpoint, with `x`
on the named pin. Either hold the other input high or align the two
midpoints. Each run includes rising and falling edges.

| Launch | Output | OpenSTA A / B | Mirch A / B | Refined ngspice A / B |
|---|---|---:|---:|---:|
| x | rise | 179.048 / 179.938 | 183.506 / 184.881 | 183.506 / 184.882 |
| z | rise | 168.834 / 166.395 | 174.361 / 171.722 | 174.362 / 171.723 |
| x and z | rise | 179.048 / 179.938 | 189.740 / 188.318 | 189.741 / 188.319 |
| x | fall | 166.660 / 176.032 | 168.964 / 177.176 | 168.963 / 177.175 |
| z | fall | 159.626 / 150.621 | 160.835 / 153.030 | 160.834 / 153.029 |
| x and z | fall | 168.590 / 176.032 | 116.959 / 116.827 | 116.959 / 116.826 |

**Can better isolated timing data rescue the choice?** Predict the rising
arrival by taking the larger of the two *connected ngspice* single-input
delays. This removes Liberty interpolation and pin capacitance estimates
from the prediction. A still wins by 1.376 ps. Simultaneous rising inputs
add 6.235 ps to A and 3.437 ps to B relative to those maxima. B wins by
1.422 ps. More accurate single-input maxima alone cannot recover it.

It starts at U1. With `x` alone the NAND midpoint arrives at 67.829 ps
for A and 69.158 ps for B. With both rising it arrives at 73.984 ps for
A and 72.557 ps for B. The series pull-down has both gates changing
during discharge. For both inputs falling, two parallel pull-ups charge
the NAND output, and the isolated timing estimate errs in the other
direction. At 12 fF the worst refined arrivals are 196.477 and 195.056 ps.
OpenSTA still predicts both meet 189 ps.

## Artifact and checks

- `cells.lib` contains 72 new delay and transition pairs. Each of INV.A,
  NAND2.A and NAND2.B has both output edges on a 4 × 3 grid. Linear ramps
  have 20–80% slews of 20, 60, 100 and 180 ps. Loads are 3, 9 and 18 fF.
  Units in Liberty are ns and pF. Pin capacitances come from the pinned
  public TT data. U1 sees 6 fF plus the published 2.302 fF input of U2 in
  STA. The connected simulations include the transistor input directly.
- `A.v`, `B.v`, six Tcl scripts and their logs let another process rerun the
  check. [timing.py](timing.py) independently interpolates the measured
  points and checks load, slew, cell delay and arrival in each OpenSTA
  report within 0.001 fF or 0.001 ps. It requires the expected directions
  and endpoints. A warning or unrecognized report fails closed.
- `*-mirch.cir` uses flattened devices. `*-ngspice.cir` and `*-refined.cir`
  retain original subcircuits and model wrappers. The
  [connected checks](../pdk/connected.py) count crossings in accepted
  samples. The script verifies input slews and midpoints at 1 and 2.5 ns.
  Both outputs must settle within 1 mV of their rails at 1.75 ns. Mirch
  uses a 5 ps maximum step and relative tolerance 10⁻⁴. ngspice goes
  from 2 ps and 10⁻⁶ to 1 ps and 10⁻⁷. Both earlier estimates must agree with refined ngspice within
  0.05 ps at **both** stages. The largest Mirch endpoint difference at
  11 fF was under 0.002 ps.
- `report.json` records timings, limits, worst arrivals, passing pin sets
  and SHA-256 hashes. The script rechecks input hashes
  before publishing the report. A launcher hash identifies only the launcher.
  A failed solve, missing transition or failed reader check stops the run
  before a verdict. An empty passing set is a completed comparison.

This extends the [isolated cell study](../pdk/README.md) and
[receiver threshold comparison](../decision/threshold.md). Mirch and
ngspice share BSIM4v5 equations. Agreement checks the wiring, lowering,
integration and measurements. It cannot validate those equations against
silicon. These six launches cover one schematic corner, ideal drivers,
lumped capacitors and one relative launch time. A different skew, extracted
wire, supply or threshold can change the choice.
