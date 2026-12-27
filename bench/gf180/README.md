# GF180MCU MOS families and a mixed AC filter

For a loaded inverter driven through a process resistor and MIM capacitor,
[screen the filter at independent MOS and passive corners](FILTER.md).
That zero-bias AC workflow uses the same cache as the MOS library below.

Use the [BSIM4 build](../../models/bsim4/README.md) and Python 3.10+.
The [adapter](gf180.py) reads two files from the
[GF180MCU primitives at 9f992d5a](https://github.com/google/globalfoundries-pdk-libs-gf180mcu_fd_pr/tree/9f992d5a9186d1f7820c58f039c484ad35b2edea/models/ngspice).
Only the fetch command uses the network. Keep the original inputs and
derived model files outside Git. A checkout's `models/ngspice` directory
also works if the original line endings are preserved.

```sh
cache=$(mktemp -d)
python3 bench/gf180/gf180.py fetch "$cache"
python3 bench/gf180/gf180.py inspect "$cache"
python3 bench/gf180/gf180.py library "$cache" --corner typical > "$cache/typical.lib"
cat > "$cache/current.cir" <<'SPICE'
.include typical.lib
.temp 25
Vd d 0 6
Vg g 0 3
Mn d g 0 0 nmos_6p0 w=1.2u l=600n ad=0 as=0 pd=0 ps=0 nrd=0 nrs=0 sa=0 sb=0 sd=0 nf=1
.op
.measure drain i(Vd)
.end
SPICE
out/mirch-bsim4 "$cache/current.cir"
out/mirch-bsim4 --inspect "$cache/current.cir" Mn.l=800n
```

Each of `typical`, `ff`, `ss`, `fs` and `sf` has 36 level 54 cards.
The 16 bins each of `nmos_3p3` and `pmos_3p3` and the two bins of
`nmos_6p0` use BSIM4.5. The single bins of `pmos_6p0` and
`nmos_6p0_nat` use BSIM4.6. The sections for the 3.3 V devices change
with the corner. The 6 V cards share sections and use different corner
coefficients. The adapter resolves the expressions and preserves bin order.

The upstream design file turns global variation and mismatch on by default.
For deterministic runs we explicitly set `sw_stat_global=0` and
`sw_stat_mismatch=0`, retaining the default `fnoicor=0`. This zeros the
wrapper's mismatch offset. Use four-terminal M devices in D, G, S, B order
with explicit total W, L and layout values as shown. The MOS library contains
only the numeric cards. It excludes Monte Carlo, SAB devices, diode, passive
and bipolar sections. The reader checks the exact input bytes and wrapper
connections before resolving values.

## The 700 nm boundary

Each generated family specifies `.bins FAMILY ngspice47`. The NMOS 6 V
cards appear in descending length order. At 700 nm both match. ngspice
takes the later declaration, and its tolerance also admits 700.5 nm.
The ordinary Mirch family rule takes the card that starts at 700 nm.
At SS, 25 °C, W = 1.2 µm, VGS = 3 V and VDS = 6 V that changes the
drain current by 1.42%. Test it with the example above.

```sh
python3 bench/gf180/gf180.py library "$cache" --corner ss > "$cache/ss.lib"
sed 's/typical.lib/ss.lib/' "$cache/current.cir" > "$cache/edge.cir"
out/mirch-bsim4 "$cache/edge.cir" Mn.l=700n
sed '/^\.bins /d' "$cache/ss.lib" > "$cache/strict.lib"
sed 's/typical.lib/strict.lib/' "$cache/current.cir" > "$cache/strict.cir"
out/mirch-bsim4 "$cache/strict.cir" Mn.l=700n
```

The supply current is −197.042034 µA with `nmos_6p0.1` and −199.840964 µA
with `nmos_6p0.0`. Inspect the selected model when the distance from an
edge is exactly 1 nm. Decimal rounding can change the comparison.

## Verify against the original wrappers

Run [validate.py](validate.py) with ngspice 47 compiled with KLU.
Use new paths for both optional outputs. For a shorter replay supply
`--corner ss`. Generated filenames name the output edge.

```sh
python3 bench/gf180/validate.py "$cache" --mirch out/mirch-bsim4 \
  --ngspice "$NGSPICE" --emit "$cache/decks" --report "$cache/gf180.json"
jq '.errors, .summary' "$cache/gf180.json"
out/mirch-bsim4 "$cache/decks/typical_25C_6p0-rise_mirch.cir" Cload.c=20f
```

The ngspice decks include the unmodified upstream files, override both
statistical switches and instantiate X devices. Compare each `show` bin
and BSIM revision with Mirch `--inspect`. Check the wrapper's zero
`delvto` and require every bin at every corner and temperature. Each
DC deck biases 36 interior geometries and 21 boundary probes with
|VDS| = 3.3 V or 6 V and VGS = VDS/2. Compare signed supply currents
within 10 pA plus 0.1 ppm.

Each inverter drives 10 fF with a full input ramp of 100 ps. Use 1.2 µm
and 2.4 µm widths and a common length of 280 nm or 700 nm. The
[accepted-point checks](../pdk/measure.py) verify rail voltages, unique
crossings, integrated load current against C ΔV and Mirch measurements
against their trace. Budgets are 1 ps plus 0.5% for delay and slew,
0.01 fJ plus 1% for signed supply energy and 0.01 fC plus 1% for load
charge. Mirch uses a 5 ps step limit with rtol 10⁻⁵ and atol 10⁻⁷.

Refine ngspice Gear from 2 ps to 0.5 ps maximum step and from 10⁻⁶ to
10⁻⁷ relative tolerance. Require the shift to stay within 10% of each
budget. Keep the first `tran` argument at 2 ps in both runs. Reducing it
to 0.5 ps as well stalled the 6 V falling output at FS, 125 °C before
the ramp, exceeding the 20 s timeout. A separate trial with default
integration and both settings at 0.5 ps timed out after 60 s at the
typical 6 V falling output at −40 °C.

With the bin selection change at `8955da3`, all 855 current checks and
60 edges passed at −40, 25 and 125 °C across all five corners. The
maximum absolute discrepancies were 2.17 × 10⁻¹⁸ A, 0.684 fs delay,
3.70 fs slew, 0.0315 fJ supply energy and 0.00651 fC load charge.
Both engines use the same Berkeley model evaluators. This checks the
translation, circuit solution and measurements. The comparison gives
no independent validation of the device equations or silicon accuracy.
