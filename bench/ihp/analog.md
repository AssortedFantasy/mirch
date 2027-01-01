# SG13G2 analog devices

[Run the detector or heated divider](../../docs/pdk.md#charge-an-ihp-sg13g2-mim-capacitor).
All process inputs come from the [same pinned IHP release](https://github.com/IHP-GmbH/IHP-Open-PDK/tree/e73adb4045731ddec21634146d536380057f6a26/ihp-sg13g2/libs.tech).
The [adapter](analog.py) verifies the original bytes and writes selected
deterministic subcircuits with SI geometry. It leaves the upstream files
intact. Use `w=1um` in a checked design and `w=1u` in a native deck.

| Component | Ports in order | What to vary |
| --- | --- | --- |
| `dantenna`, `dpantenna` | p, n | `w` and `l` determine area, perimeter and four corner contacts |
| `schottky_nbl1` | a, c, s | `w`, `l` and array counts `nx`, `ny`. Connect the substrate |
| `pnpMPA` | c, b, e | Emitter area `a` and collector area `ac` in square metres. The original fit leaves `p` and `pc` unused |
| `cap_cmim` | plus, minus | `w`, `l`. Includes a 55 mΩ plate resistor |
| `cap_rfcmim` | plus, minus, bn | `w`, `l`, `wfeed`. Includes leads, skin branch and substrate network |
| `rsil`, `rhigh`, `rppd` with `--r3` | plus, minus, bn | `w`, `l`, parallel copies `m`, `trise`, `sw_et` and `postsim`. The two poly devices also accept bend count `b` |

Select `tt` for nominal. Each other section changes one family and
keeps the others typical. Use `dio_ss` or `dio_ff` for Schottky, `cap_bcs`
or `cap_wcs` for MIM, `hbt_bcs` or `hbt_wcs` for PNP, `res_bcs` or `res_wcs`
for R3. The antenna diodes have fixed coefficients. The MOS sections
`ss`, `ff`, `sf` and `fs` require `--analog`. For example, in the combined
starter add `components plates from "process.lib" section tt`, replace
the load with `load = plates.cap_cmim(plus=out, minus=0, w=4um, l=4um)`
and vary `plates.section=cap_wcs` independently of `process.section=ss`.

## What changes in translation

- The original MIM card expresses dimensions in micrometres. The SI
  export rescales area and fringe densities once and retains temperature
  coefficients and the RF network. The wrappers use their default
  initial conditions.
- At 27 °C the default Schottky substrate saturation current is already
  0.998375 fA. Heating or increasing area can put leakage above the 1 fA
  breakdown target. A net 1 fA at BV would require a negative avalanche
  contribution. The export uses the level 3 parallel law for that branch
  with **1 fA total avalanche at BV in addition to leakage**, normalized
  by the substrate area. The lock, generated card and setup output flag
  this choice. Substrate breakdown is outside the comparison below.
- The PNP uses Gummel–Poon equations. Its reverse junction current scales
  once with area, as four identical devices in parallel require. A hot
  four-unit PNP with `IS=2e-18`, `EG=.95`, `NR=.848`, collector at 310 mV,
  base and emitter grounded gives 13.36 nA at 125 °C either way.
  ngspice 47 gives 53.44 nA with `area=4` and 13.36 nA in parallel.
  This also affects the parasitic PNP of the Schottky array. See the
  [area experiment](../../tests/bipolar/README.md).
- The [R3 adapter](r3.py) binds IHP's R3_CMC Verilog-A device, preserving
  its two end partitions, local thermal terminal and extracted resistance
  correction. Mismatch is off. Length sensitivity includes both end
  partitions. A width derivative that changes a private model card
  still reports `E_SENSITIVITY`.

The export covers these specific devices. It excludes the VBIC HBTs,
MoM compact models, mismatch and statistical corners.

## Reproduce the checks

```sh
python3 tests/pdk/sg13analog.py out/mirch out/ihp-sources
python3 tests/pdk/sg13analog.py out/mirch out/ihp-sources \
  --r3 out/heated/process.osdi --ngspice "$NGSPICE"
```

Use a verified R3 module and OSDI-enabled ngspice 47 for the second run.
Add `--psp PATH_TO_PSP103` with the PSP files in the same cache to
check independent MOS and capacitor corners. The [driver](../../tests/pdk/sg13analog.py)
uses original parameter blocks, native X calls and unconverted geometry
on the reference side. It runs nine sections at −40, 27 and 125 °C,
two sizes and two biases, comparing DC and complex AC currents at
50 MHz or 10 GHz. In 1,944 comparisons based on `13103ee`, the largest
relative R3 discrepancy was below 3 × 10⁻¹³ and the largest Schottky AC
difference was 0.036%. Both hosts used the same R3 equations. Thirty
detector samples across five corners and three temperatures differed
by at most 7.3 µV. These are model comparisons, without silicon data.

Two checks avoid reference cancellation or a shared compact-model error.

- At −40 °C and −2 V, sum the saturation and recombination plateaus
  weighted by 15 µm², 16 µm and four corners. The expected reverse
  currents are 0.116709 aA and 0.070983 aA. Subtracting contact voltages
  to recover these currents loses precision.
- A 3 × 1 µm `rhigh` at TT has thermal conductance
  `(1 + 2) pW/K + 8 × 2 µW/K + 3 × 6 µW/K`. Divide its measured
  electrical power by this value to predict the 2.401 K temperature
  rise. The driver also checks the two resistor corners and compares
  terminal derivatives with ±0.1 nm length edits.

## Other targets

Build on Linux x86-64. Use `python3 tools/osdi_windows.py --model r3
--fetch out/r3.osdi` for Windows x64 or add `--r3` to the
[Linux ARM64 module build](../../docs/pdk.md#use-the-corresponding-compiled-model).
Transfer the matching trusted module and use `--module FILE` in place
of `--build-module`. The module is native code. `pdk verify` checks
the bytes offline without executing it.
