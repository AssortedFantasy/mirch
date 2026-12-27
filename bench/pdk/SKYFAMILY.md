# Size a transistor with the SKY130 process cards

Use a [BSIM4-enabled Mirch](../../docs/models.md) and the
[process tool](../../docs/pdk.md). The generated inverter uses a 650 nm
standard NMOS and a 1 µm standard PMOS, both 150 nm long. Increasing the
NMOS width by 2 nm crosses a bin boundary.

```sh
m=out/mirch-models
cache=$(mktemp -d)
"$m" pdk init sky130 "$cache/design" --cache "$cache" --corner tt --fetch
deck="$cache/design/inverter.mi"
"$m" inspect "$deck" pull_down
"$m" inspect "$deck" pull_down pull_down.w=652nm
"$m" run "$deck" pull_down.w=652nm
"$m" pdk verify "$cache/design" --cache "$cache"
```

Expect NMOS cards `.98` and `.89` in that order. Try `pull_down.w=300nm`
for an `E_BIN` diagnostic. Keep the family name in a sizing study. Naming
an individual numbered card explicitly bypasses automatic selection.

Use the adjacent `process.inc` in another checked design with
`models process from "process.inc"`. In a native deck, the equivalent
four-terminal connection uses SI dimensions.

```spice
.include "process.inc"
Vd d 0 1
Vg g 0 1.2
M1 d g 0 0 sky130_fd_pr__nfet_01v8 w=650n l=150n ad=0 as=0 pd=0 ps=0 nrd=0 nrs=0 sa=0 sb=0 sd=0 nf=1
.temp 25
.op
.measure drain_source i(Vd)
.end
```

At TT this gives about −108.01145 µA through the voltage source.
The explicit zeros reproduce the pinned wrapper defaults. For an extracted
device supply actual areas in m², perimeters and stress distances in m, and
drain and source resistance in squares. Use total width for `w`. The models
apply finger geometry internally. Use separate devices for independent
terminals or an explicit `m` for identical parallel copies. Wrapper `mult`
appears in the statistical terms and is not an electrical replica count.

## Available geometry

The five deterministic sections are `tt`, `ss`, `ff`, `sf` and `fs`.
Prepend `sky130_fd_pr__` to each family below. The first seven span continuous
rectangular grids up to 100 µm in each dimension. Card coverage says nothing
about layout rule compliance or safe voltages.

| Family | Minimum W | Minimum L | Bins per section |
| --- | ---: | ---: | ---: |
| nfet_01v8 | 360 nm | 150 nm | 180 |
| pfet_01v8 | 420 nm | 150 nm | 108 |
| pfet_01v8_hvt | 360 nm | 150 nm | 198 |
| nfet_01v8_lvt | 420 nm | 150 nm | 88 |
| pfet_01v8_lvt | 420 nm | 350 nm | 48 |
| nfet_g5v0d10v5 | 420 nm | 500 nm | 88 |
| pfet_g5v0d10v5 | 420 nm | 500 nm | 88 |
| nfet_03v3_nvt | discrete | discrete | 9 |

The 3.3 V native NMOS has ±5 nm windows around these (W, L) centers.
Lengths of 500 nm accept widths centered at 420, 700, 1000, 4000 or
10000 nm. At 600 nm the centers are 420, 700 or 1000 nm. At 800 nm
only 420 nm is present. The pinned 5 V native NMOS has a bare `include`
on line 16 of its template. Raw ngspice 47 parses that as an incomplete
current source. This adapter excludes that family.

The per-family `.bins … ngspice47` rule follows the wrapper's last matching
card in source order, including points less than 1 nm from an edge. At
exactly 1 nm past a cut, SI parsing and ngspice's decimal-to-micrometre
scaling can round to different sides of this strict test. Inspect the
selected card when operating that close. The tolerance also applies to
outer edges. Stay within the tabulated ranges.

## Reproduce the comparisons

Set `NGSPICE` to a KLU-enabled ngspice 47 executable. Use the filled cache
and `m` from above. These scripts run offline and write new JSON Lines files.
Pass `--corner tt` to limit a replay. The DC driver also accepts `--device`.

```sh
python3 tests/skyfamily/check.py
python3 tests/skyfamily/replay.py "$cache" --mirch "$m" --ngspice "$NGSPICE" --report "$cache/dc.jsonl"
python3 tests/skyfamily/replay.py "$cache" --mirch "$m" --ngspice "$NGSPICE" --low-resistance --report "$cache/contacts.jsonl"
python3 tests/skyfamily/ac.py "$cache" --mirch "$m" --ngspice "$NGSPICE" --report "$cache/ac.jsonl"
python3 tests/skyfamily/switch.py "$cache" --mirch "$m" --ngspice "$NGSPICE" --report "$cache/switch.jsonl"
```

**DC.** [The replay](../../tests/skyfamily/replay.py) obtains each reference
bin from ngspice `showmod` on original X devices under `.option scale=1u`.
It checks the model chosen by Mirch and the signed current through the
drain bias source. With the library at `29e853a`, all 4,962 points agreed
on bin identity. The largest current difference was 0.505 fA against
a tolerance of 10 fA or 1e−7 relative, whichever is larger. This includes
all 4,035 bin and section midpoints, weak and strong inversion probes,
body bias, and two-finger devices with layout. TT covers every internal
grid cut at offsets −0.5, 0, +0.5 and +1.5 nm. TT, SS, FF, SF and FS
use 25, 85, 0, 40 and −20 °C respectively.

The second run changes the 105 explicit layout points from `nrd=1 nrs=2`
to `nrd=.1 nrs=.2`. The largest difference was 4.84 fA. A useful regression
is TT `pfet_01v8_hvt.32` at W=2.6 µm, L=625 nm, two fingers, drain −1.4 V,
gate −1.6 V, bulk +0.15 V and grounded source. Rounding the private drain
voltage used to leave more than 1 fA of residual and fail convergence.
The low-resistance replay now gives 43.56643254488 µA versus
43.56643254599 µA in ngspice.

**AC.** [The amplifier study](../../tests/skyfamily/ac.py) uses a 1.8 V
supply, 5 kΩ drain resistor, 200 Ω input resistor, 20 fF load and 1 fF
gate-drain feedback. Fifty points across the five corners vary geometry,
temperature, bias, multiplicity and frequency from 100 MHz to 5 GHz.
The reused checked study and fresh native solves agreed exactly on real
and imaginary output voltage, supply current and input current. Compared
with raw wrappers using explicit parallel copies, the largest component
errors were 3.36e−11 V and 6.71e−15 A.

**Transient.** [The switching test](../../tests/skyfamily/switch.py) runs
the generated design and width edit against independent X-wrapper decks,
each at 25 °C with a 1.8 V supply, 50 ps input ramps and 5 fF load.
At FF and SF the wider NMOS increases fall delay. At the other three
corners it decreases fall delay.

| Corner | Mirch fall delay change, fs | ngspice change, fs |
| --- | ---: | ---: |
| TT | −20.93 | −20.92 |
| SS | −102.68 | −102.62 |
| FF | +13.20 | +13.12 |
| SF | +20.53 | +20.49 |
| FS | −130.03 | −130.05 |

The largest absolute delay difference across ten designs and both edges
was 0.206 fs. Refining the ngspice maximum step from 0.5 to 0.25 ps changed
a delay by up to 0.640 fs. The largest supply energy difference was
0.000422 fJ. In addition to the existing [cell budgets](measure.py), the
test checks the sign of each width-induced delay change and requires
agreement within 2 fs. These comparisons test the adapter and solvers
using shared BSIM4v5 equations. They establish no silicon accuracy.

## Source and scope

[The converter](skyfamily.py) verifies [existing](files.sha256) and
[additional](skyfamily.sha256) SHA256 pins against the public
[SkyWater primitives](https://github.com/google/skywater-pdk-libs-sky130_fd_pr/tree/f62031a1be9aefe902d6d54cddd6f59b57627436).
It resolves the zero statistical multipliers, layout offsets and native
3.3 V corner adjustments of these templates. All 807 BSIM4v5 cards stay
in the generated library for that section. The cache and generated
libraries belong outside version control. The process adapter covers
these electrical families only. It does not implement stochastic mismatch,
other passives or arbitrary PDK wrappers. For fixed-size HD standard-cell
timing and Liberty comparisons, use the [cell suite](README.md).
