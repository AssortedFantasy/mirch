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

To add standalone junctions, see [SKY130 junctions](../../docs/pdk.md#add-sky130-junctions).
The full five-corner extension adds 18 pinned inputs to the 87 used for MOS.
A MOS-only initialization still reads the same files as before.

## Wire settling

The [analog project](../../docs/pdk.md#check-a-sky130-wire-and-mim-load)
includes 21 sheet and contact resistor cards, 43 geometry capacitors,
two diffusion wrappers with a bulk connection, a poly sheet, both
`sky130_fd_pr__cap_mim_m3_*` cells, the four-terminal
`sky130_fd_pr__pnp_05v5_W0p68L0p68` and nine level 3 junctions.
The adapter checks the pinned include paths, resolves the deterministic
coefficients and preserves the MIM metal and via resistances separately.
It covers single cells without mismatch, optional additive resistance
or wrapper multipliers. For poly, the source wrapper starts its resistor
line with `S`. The generated cell implements the sheet equation, which
the replay checks independently.

```sh
python3 tests/pdk/skyanalog.py out/mirch "$cache" --ngspice "$NGSPICE"
```

Use the all-corner source cache from the analog project. Add `--mos`
to check an all-corner `--analog` cache with BSIM4. Without `--ngspice`
the check still rebuilds offline, compares single and mixed sections,
and computes the far-end voltage from the three RC poles averaged over
the 50 ps input ramp. Across the five RC choices, the default transient
agreed within 2 µV at 1.025 ns. At HH and 240 nm the width slope was
+1.52503 mV/nm and the MIM width slope was −17.0948 mV/µm. Each agreed
within 3 ppm with a centered perturbation of the pole calculation.

The ngspice 47 comparison covers 69 branches at two aspect ratios and
−40, 27 and 125 °C across nine sections. The 3,726 DC and complex AC
comparisons against the original library had a maximum relative error
below 0.25 ppm, with zero capacitor DC current checked separately.
This grid tests the selected biases. It does not bound errors elsewhere.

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

## Does the cheaper two-stage OTA survive mismatch?

Use the filled SKY130 cache above. [The host study](ota.py) generates
eight-transistor Miller amplifiers with a 2 pF load, then ranks four
sizes at TT (27 °C, 1.80 V), SS (85 °C, 1.62 V) and FF (0 °C, 1.98 V).
The optional first command leaves editable decks in a new directory.

```sh
python3 bench/pdk/ota.py --cache "$cache" --emit out/ota
python3 bench/pdk/ota.py --cache "$cache" --mirch "$m" --ngspice "$NGSPICE" > out/ota.json
```

The three rankings change one requirement at a time. Cost is TT power
in µW plus 2.5 times drawn gate area in µm² plus 15 times Miller capacitance
in pF. The area omits contacts and routing. The ±8 mV source shifts one
input gate. It represents a deterministic input offset, with no assumption
about the probability of process mismatch.

| Ranking | Required at all three corners | Lowest cost among the four |
| --- | --- | --- |
| `screened` | DC error ≤12 mV at 0 and ±8 mV offset. At zero offset require ≥25 MHz unity gain, ≤0.5 dB closed-loop peak, ≥5 mV M5 saturation margin and ≤90 ns settling both ways. | `trim`, 164.67 |
| `margin` | Also check M5 at ±8 mV | `wide`, 168.49 |
| `absolute` | Also settle a rising step at +8 mV within 4 mV of the original target | None |

Why does the ranking change? Lowering the input moves the common source
of the differential pair toward ground. At SS the 15.2 µA design's
M5 drain voltage minus VDSAT falls from +5.884 mV to −0.135 mV at −8 mV
offset. Widening M5 and its diode-connected reference from 2.634 to
3.2 µm while keeping the second-stage sink twice as wide restores
+12.458 mV. Yet a follower also passes an input offset to its output.
At +8 mV, even the wider design ends near 1.10944 V at SS.

The 0.7 ↔ 1.1 V steps start at 5 ns, last 2 ns and must stay in the
absolute ±4 mV band through 140 ns. At TT, `trim` takes 8.28/20.37 ns
to traverse 20–80% on rise/fall, but 20.77/89.90 ns to settle.
The minimum on the falling edge is **0.476 V**. `settling_s: null`
records a solved waveform ending outside the band. Failed solves and
uncertain events block ranking and exit nonzero.

The 5,856 cases include 36 bias solves, 36 strict transients and
5,784 streamed AC points. The open-loop sweep uses DC feedback through
an inductor. Both AC grids sample 40 intervals per decade from 1 kHz
to 1 GHz, so narrow peaks between samples can escape detection.
The ngspice 47 check uses pinned X wrappers and independently measures
each transient at 50 and 25 ps maximum steps. Its input pulse includes
the offset directly and the feedback is a wire. This removes an ideal
source chain that could stop ngspice at 7 ns on the TT falling step.
Mirch retains both sources at `rtol=1e-5 atol=1e-7 maxstep=.5n`.
The largest differences from the finer trace were 0.136 ps for settling
and 0.397 µV for extrema. Run without `--ngspice` for exploration only
(`verified: false`). The scripts keep all generated cards local.

### Can a higher phase at today's crossover give less phase margin?

Append `--adjoint` to the second command. The study refines the single
sampled downward unity crossing of `trim`, then differentiates the gain
condition to move the evaluation frequency. For gain magnitude A,
frequency f and edit p, `df/dp = −(∂A/∂p)/(∂A/∂f)`. Add the phase slope
times this shift to the fixed-frequency derivative. Both input MOS
widths move together, so the host sums the two device partials.

At SS, make the input pair 1% wider and add 0.05% Miller capacitance.
The fixed-frequency prediction is **+0.00815°** at 25.1063 MHz. Accounting
for the higher unity frequency predicts **−0.01416°** in phase margin.
Fresh raw wrappers gave **−0.01391°**. The sign also reverses at TT and FF.
The check additionally refinds the crossing after centered log edits
of ±0.001 and ±0.0005 to each parameter separately. These derivatives
are local to the selected bins. This open-loop AC screen alone cannot
establish closed-loop stability.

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
