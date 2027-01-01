# GF180MCU transistors, junctions, resistors and capacitors

Start with a [biased transient receiver](#does-the-receiver-switch-by-17-ns) or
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

## Does mismatch shrink as the square root of area?

Run the original `.lib sm141064.ngspice statistical` directly, with the
same pinned inputs used above. [The pair test](statistical.py) enables
[seeded samples](../../docs/native.md#statistical-parameters) in Mirch.
It also compares against ngspice 47 with both variation switches off.

```sh
python3 bench/gf180/statistical.py "$cache" --mirch out/mirch-bsim4 --ngspice "$NGSPICE"
python3 bench/gf180/statistical.py "$cache" --mirch out/mirch-bsim4 --ngspice "$NGSPICE" --sampling ngspice47
```

The independent prediction comes from the wrapper. For two 1.2 × 0.35 µm
NMOS devices in bin 8 the difference in threshold shifts should have
standard deviation √2 × 0.7071 × 7.148 mV / √((1.2 + 0.1)(0.35 − 0.15)),
or 14.018 mV. Increasing width to 5.1 µm quadruples effective area and
must halve each shift at the same seed.

With [per-use sampling](../../docs/native.md#choosing-the-sampling-scope),
seeds 1 through 256 gave 15.250 mV and sibling correlation −0.0663.
All signed shifts halved within 1 fV. The
[synthetic BSIM4 test](../../tests/statistical/compact.py) also checks
that increasing multiplicity or finger count keeps a single device draw.

With native sampling, seeds 1 through
256 gave 14.318 mV standard deviation and −0.0103 sample correlation
between siblings. All 512 signed shifts halved within 1 fV.
At 1.15 V on the gate and 1 V on each drain, seed 1 gave −55.895 µA
and −52.827 µA into the drain supplies. Disabling mismatch made both
−54.375 µA. Disabling global variation as well gave −47.2792334 µA on
both devices in both simulators. The two hosts share BSIM4 equations.
This checks wrapper arithmetic and instance scope. It does not establish
silicon yield or reproduce another simulator's random sequence.

## Device grid

The [device adapter](../../docs/pdk.md#bind-gf180-resistors-capacitors-and-transistors)
uses the original cache. This opt-in check needs only a core binary and
ngspice 47. Choose a new report path for each run.

```sh
python3 bench/gf180/devices.py "$cache" --mirch out/mirch \
    --ngspice "$NGSPICE" --report out/gf180-devices.json
```

All 1,440 operating points passed the checks in [devices.py](devices.py).
Each of 40 device families runs at typical, FF and SS at −40, 25 and 125 °C
with four bias and capacitor dimension combinations. The report retains DC and
complex AC source currents for both simulators, including disagreements.

* At 25 °C typical, the 20 × 1 µm `ppolyf_u_1k` should have about twenty
  squares plus contacts. The original ngspice wrapper gives 176.113 Ω.
  Moving the explicit resistance before the dimensions in a temporary copy
  gives 20,786.091 Ω, agreeing with the sheet law and Mirch. The harness
  keeps both controls for every poly family. It never edits the cache.
* At FF, 125 °C and −0.5 V the `sc_diode` conductance is 18.313 nS
  in Mirch and 22.033 nS in ngspice. A scalar junction solve and the
  differential admittance predict each result separately. Mirch retains
  the exponential law. The reference uses a cubic reverse continuation
  and different thermal constants.
* For all eight MOS capacitors, compare AC susceptance with the original
  wrapper and the slope of the charge law. [The transient test](../../tests/pdk/passives.py)
  checks a separate prediction. A sweep from zero to twice the knee voltage
  integrates the odd part of the capacitance curve to zero. On a 20 × 5 µm
  `nmoscap_3p3` at FF, injecting 227.1402 fC should give 1.26 V across
  the plates even when the return moves by 1 V. BDF, trap and SDIRK2
  reached that endpoint and the opposite-polarity PMOS target within 0.2 µV.
* For MIM, compare the quadrature current to the original wrapper.
  Check DC leakage and the real admittance independently of the
  reference's extra numerical conductance.

This grid checks device equations and binding. The receiver below adds
an electrical decision with interacting MOS and passive corners.

## Bipolar devices

In the [temperature sensor](ptat.cir), one PNP and eight in parallel each
take **10 µA per branch**. The ideal junction prediction is ΔVEB = (kT/q) ln 8.
At 25 °C that gives 53.43 mV. The typical model gives 53.78 mV. Can a
single 54 mV threshold separate room temperature from a hot die?

```sh
out/mirch pdk gf180 bench/gf180/ptat.cir --cache "$cache" --bjt ss > out/ptat.cir
out/mirch run out/ptat.cir
python3 bench/gf180/bipolar.py "$cache" --mirch out/mirch \
    --ngspice "$NGSPICE" --report out/gf180-bipolar.json
```

| Ambient | FF | Typical | SS |
|---|---:|---:|---:|
| −40 °C | 42.026 mV | 42.072 mV | 42.132 mV |
| 25 °C | 53.750 mV | 53.781 mV | 53.826 mV |
| 125 °C | 71.965 mV | 71.971 mV | 71.986 mV |

All three corners clear that threshold at 125 °C and stay below it at
25 °C. The smallest room-temperature margin is just 174 µV. Mismatch,
readout offset and silicon calibration are outside this deterministic test.
The original wrappers in ngspice 47 agreed within 7 pV on these nine points.

The [bipolar grid](bipolar.py) checks all ten fixed layouts at these
temperatures and corners, with four bias pairs including saturation.
At 360 operating points the collector and base source currents matched
ngspice 47 within 3 × 10⁻⁸ relative. At 1 Hz the real response matched
a five-point slope of the reference DC currents within 1.7 × 10⁻⁶.
The reference warns about CBCP, CBEP and CCSP. The script verifies that
all three are zero on the supplied cards.

At 10 MHz the real collector response differed by 14.63% on `vnpn_10x10`
at SS, −40 °C, VCE = 1.2 V and VBE = 1.0005 V. The reference holds base
resistance at its DC value. Mirch [differentiates the contact](../../tests/bipolar/README.md#what-the-device-supports).
Replacing the contact with the reference bias resistance in a separate
control brought complex collector, base and substrate responses within
2 × 10⁻⁷ relative over the grid. The report keeps both comparisons.

## Does the receiver switch by 1.7 ns?

Use [pdk gf180](../../docs/pdk.md#bind-gf180-resistors-capacitors-and-transistors)
on the [receiver](biased.cir). From a 0.8 V operating point the input ramps
to 3 V between 1 and 1.2 ns. A 2 mm metal-1 resistor feeds a 30 × 40 µm
MIM and the gates of a loaded 3.3 V inverter. The illustrative deadline
is for a falling 1.65 V **output** edge. It was set after checking one
nominal ramp, before running the hot and reverse cases.

At 25 °C the drawn 0.5 µm route gives 4000 squares × 0.09 Ω = 360 Ω.
The area and perimeter terms give 1817.06 fF. Before gate loading and
voltage corrections the time constant is 654 ps. At SS, 125 °C, the
resistance grows to 543.864 Ω and the time constant to about 1.15 ns.
Doubling width halves both estimates. Expect the narrow route to be
vulnerable at the hot corner.

```sh
python3 bench/gf180/biased.py "$cache" --mirch out/mirch-bsim4 \
    --ngspice "$NGSPICE" --report "$cache/biased.json"
python3 tests/pdk/passives.py "$cache" --mirch out/mirch-bsim4 --biased "$cache/biased.json"
```

The optional `--mirch` check also works with a core build and the pinned
cache alone. At 85 °C it checks the charge and AC slope on a MIM biased
at −1.2 V, then integrates current over a ramp to +1 V.

The [comparison](biased.py) uses the same X lines for the pinned
ngspice 47 libraries and the Mirch host. Global variation and mismatch
are disabled. Mirch uses generic SDIRK with a 1 ps step ceiling. Refine
ngspice Gear from 1 ps to 0.5 ps, reducing relative tolerance from
10⁻⁷ to 10⁻⁸. Check one reference crossing and a completed trace.
Require edge agreement within 1 ps, initial gate bias within 0.1 µV
and the gate voltage at 2 ns within 5 µV. Allow half these discrepancies
between reference runs. All three runs must give the same decision.

| Width | Typical, 25 °C | SS, 125 °C |
|---|---:|---:|
| 0.5 µm | 1.519515 ns | **1.812514 ns** |
| 1 µm | 1.358309 ns | 1.527965 ns |

Choose **1 µm** for this screen. The [holdout](holdout.cir) changes to
a falling input, a two-layer route, reversed 1.0 fF/µm² plates on a
0.4 V reference, doubled output load, −40 °C and independent FS/FF/SS
MOS/resistor/MIM corners. Its rising edge takes until 1.916929 ns.
On base `bd828ca` with the capacitor law from `93a2987`, all five cases
agreed with the **unmodified** wrappers within 0.735 fs and 0.572 µV.
Freezing the nominal MIM at its zero-bias value moved the 2 ns gate
sample by 36.3 µV. The pinned MIM uses the ngspice `c=` differential
law. Mirch integrates it analytically. The ngspice 47 behavioral
realization adds a 1 fs internal RC and a 10¹⁵ Ω shunt, absent from
the ideal charge law.

A sixth run connects both substrate capacitors of a 20 × 1 µm poly
resistor to 0.2 V at 85 °C. Keep it separate because of the
[field-order discrepancy](FILTER.md#keep-the-original-ngspice-result).
Original ngspice 47 aborted at 1 ns with the fine settings. A loose
diagnostic (reltol 10⁻⁴, abstol 10⁻¹⁰ A, vntol 10⁻⁶ V) gave 1.187325 ns.
The temporary reordered wrapper gave 3.136447 ns and Mirch 3.136448 ns,
reversing the deadline decision. The JSON records which reference was
used. Neither the lumped metal model nor this screen includes routing
capacitance beyond the specified loads. Physical signoff needs layout
extraction, more corners and silicon evidence.

### Can the MOS capacitor corner alone change that decision?

Start the ramp at 0.2 V, set the wire width to 0.55 µm and keep the MOS,
resistor and MIM corners at FS, SS and FF. Add a 12 × 10 µm `nmoscap_3p3`
to ground and a 6 × 12 µm `pmoscap_3p3_b` to the 3.3 V rail. The width
was chosen to put the 1.7 ns deadline inside the range of these loads.

| MOS capacitor corner | Mirch falling edge | ngspice 47 falling edge | By 1.7 ns? |
|---|---:|---:|---|
| FF | 1693.767 ps | 1693.767 ps | Yes |
| Typical | 1708.292 ps | 1708.291 ps | No |
| SS | 1722.778 ps | 1722.778 ps | No |

At FF the original ngspice wrapper ran out of timestep at its internal
current probe before the ramp. For these three comparisons only, use
ngspice abstol 10⁻¹⁰ A and vntol 10⁻⁶ V. Refining its maximum step from
1 to 0.5 ps and reltol from 10⁻⁷ to 10⁻⁸ moved each crossing by less
than 1 fs. The Mirch settings and pass criteria are unchanged.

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
