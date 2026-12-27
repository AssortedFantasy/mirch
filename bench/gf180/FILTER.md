# Which GF180 filter size survives passive variation?

Drive a 20 × 1 µm three-terminal `ppolyf_u_1k` with an ideal 1 V AC source
at 0 V DC. Ground its substrate. At the other end, connect a square
`mim_1p5fF` to ground and drive a 3.3 V CMOS inverter. Its 1.2 and 2.4 µm
transistors have 280 nm length and a 10 fF output load. Measure the complex
transfer to **the inverter input**. The illustrative magnitude screens are
at least 0.96 at 2 MHz and at most 0.80 at 12 MHz. These two frequencies
and thresholds were chosen after exploring the fixture.

## Replay

Use the [pinned cache and BSIM4 build](README.md). The screen works offline.
Give each run a new report path. Only the optional comparison needs ngspice.

```sh
m=out/mirch-bsim4
python3 bench/gf180/filter.py "$cache" --mirch "$m" --report "$cache/grid.json"
python3 tests/pdk/passives.py "$cache" --grid "$cache/grid.json"
jq '.coverage, .summary, .cases[0]' "$cache/grid.json"
```

Each of `--mos`, `--res`, and `--mim` fixes just that axis. Omitting one
varies it independently. Try a MOS-only sweep, then change the drawn geometry.

```sh
python3 bench/gf180/filter.py "$cache" --mirch "$m" --report "$cache/mos.json" \
    --res typical --mim typical
python3 bench/gf180/filter.py "$cache" --mirch "$m" --report "$cache/edit.json" \
    --mos fs --res ff --mim ss --r-length-um 40 --r-width-um 1.5 --side-um 18 28
```

The report identifies the selected sections, exact input and solver hashes,
MOS bins and versions, passive geometry and terminal corrections. Complex
values are `[real, imaginary]`. The full grid crosses five MOS sections with
three resistor and three MIM sections. No names are tied. The joint
occurrence of these combinations is unknown. This grid tests sensitivity
and cannot give a probability of passing.

| Square side | Nominal passives | All combinations | Minimum at 2 MHz | Maximum at 12 MHz |
|---|---:|---:|---:|---:|
| 20 µm | 5/5 | 40/45 | 0.97556 | 0.83347 |
| 22 µm | 5/5 | 45/45 | 0.96519 | 0.78190 |
| 24 µm | 5/5 | 40/45 | 0.95216 | 0.72714 |

Only **22 µm** passes both screens at every point. With `res_ff` and
`mimcap_ff`, 20 µm passes too much signal at 12 MHz. With `res_ss` and
`mimcap_ss`, 24 µm attenuates too much at 2 MHz. Each failure occurs
across all five MOS sections.

## What the reduction checks

The [reader](passives.py) checks both pinned file digests before reading
the selected sections and wrapper connections. `Passives(cache).bind(...)`
takes the independent `res` and `mim` selections and drawn `r_length_m`,
`r_width_m`, `c_length_m` and `c_width_m` in metres. It evaluates the body
resistance, two contacts, two substrate capacitances, MIM area and fringe
terms. Global variation and mismatch are off. Parallel count and series
scale are one, and local temperature offsets are zero.

**Only zero-bias AC at 25 °C with grounded substrate is supported.**
The host checks that the directly driven loaded receiver draws zero DC
input current at zero volts. The MIM voltage factor is unity here. A
differential capacitance law and a charge law of the form Q = V C(V) can
diverge away from zero. The adapter rejects nonzero bias and transient
use. It checks positive effective dimensions, with no layout-rule,
whole-band, mismatch or silicon validation.

The [host](filter.py) also computes the passive values by hand in µm and
fF, independent of the wrapper evaluator. With effective length
`L = drawn_L − 0.000077`, width `W = drawn_W − 0.0296` and square side D,

- `R = (sheet × L + 170.9) / W` Ω includes both ends.
- `Ce = 0.04425 × W × L` fF shunts each end to the substrate.
- `Cm = scale × (1.47 × D² + 1.516 × D)` fF includes area and perimeter.

For ff, typical and ss the sheet values are 800, 1000 and 1200 Ω per square.
The respective MIM scales are 0.845, 1 and 1.155. A separate solve at each
MOS section and frequency drives the loaded inverter input directly to
obtain its admittance Y. Using farads, the predictions for unit drive are

```text
H      = 1 / (1 + R (Y + jω (Cm + Ce)))
i(Vin) = (H − 1) / R − jω Ce
```

Absolute error limits are 10⁻¹⁰ in complex gain and 10⁻¹³ A in complex
source current. Across 270 mixed points on base `cbc5735`, the maxima
were 4.58 × 10⁻¹⁶ and 2.47 × 10⁻²⁰ A. The measured receiver admittance
shares the BSIM implementation. Removing the source-side shunt in a
scratch copy left the nominal 20 µm gain within 1.4 × 10⁻¹⁶ at 2 MHz.
The current check caught the missing 10.79 nA.

## Keep the original ngspice result

Start with a [one-resistor control](field_order.py) that requires no kit.
For the optional full comparison use ngspice 47 built with KLU.

```sh
python3 bench/gf180/field_order.py "$NGSPICE"
python3 bench/gf180/filter.py "$cache" --mirch "$m" --report "$cache/order.json" \
    --diagnose-ngspice-order "$NGSPICE"
jq '.isolated_ohm, .max_reordered_gain_error, .summary' "$cache/order.json"
```

The control drives 1 V and prints −1/i(Vin). On the tested ngspice 47
build, `l=len w=wid r='20000+abs(v(x,0))'` with parameter values 20u and
1u gave 0.000020 Ω. Moving width first gave 0.000001 Ω. Putting resistance
first, using literal dimensions or using constant resistance gave 20,001 Ω.

The diagnostic compares the original wrappers with a **temporary copy**
that moves the one body resistance assignment ahead of its named dimensions.
It preserves both sets of gains, the two source hashes and the isolated
1 V resistor measurements. It leaves the cache untouched.

| Resistor section | Raw ngspice | Reordered ngspice | Geometry |
|---|---:|---:|---:|
| res_ff | 176.113 Ω | 16,664.096 Ω | 16,664.096 Ω |
| res_typical | 176.113 Ω | 20,786.091 Ω | 20,786.091 Ω |
| res_ss | 176.113 Ω | 24,908.087 Ω | 24,908.087 Ω |

The raw run rejected all sizes. The reordered run agreed on all decisions
and the largest complex gain discrepancy was 3.75 × 10⁻⁸ or less
(limit 2 × 10⁻⁷). This observation is specific to this invocation and build.
Both engines use related BSIM4 equations. The separate geometry and circuit
checks explain why the passive interpretation matters.
