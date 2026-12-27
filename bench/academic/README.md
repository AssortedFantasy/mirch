# FreePDK45 and PTM with ngspice 47 semantics

The original bulk MOS cards say `level=54 version=4.0`. Mirch rejects this
revision by default. Choose **`--ngspice47`** to make a local conversion
that follows ngspice 47 and uses BSIM4.5.0. This does **not** reproduce the
original Berkeley 4.0 equations or establish HSPICE equivalence.

## Use the installed process command

The [checked examples](../../docs/pdk.md#academic-bulk-models) support
the same conversion from `out/models/mirch pdk init`. The installed
helper uses lowercase names, such as `ptm-45hp`. For FreePDK45,
`--all-corners` places `nom`, `ff` and `ss` in one named-section library.
Use `--cache DIR` for your existing files. Each starter drives 5 fF at
25 °C and reports both propagation delays and the supply energy. The
[installed workflow test](../../tests/pdk/academic.py) checks each library
against the conversion below and repeats the analysis with twice the load.

## Run a native inverter

Use Python 3.10+ and a [BSIM4 build](../../models/bsim4/README.md).
Only `--fetch` accesses the network. For an existing FreePDK45 v1.4 tree,
pass the parent of `FreePDK45/` as the cache and omit `--fetch`.
The default operation verifies the sources without converting them.

```sh
cache=$(mktemp -d)
python3 bench/academic/convert.py freepdk45-nom "$cache" --fetch --ngspice47 "$cache/nom"
out/mirch-models "$cache/nom/inverter-vtg.cir"
out/mirch-models "$cache/nom/inverter-vth.cir" Cload.c=10f
python3 bench/academic/convert.py ptm-45HP "$cache" --fetch --ngspice47 "$cache/hp"
out/mirch-models --inspect "$cache/hp/inverter.cir"
out/mirch-models "$cache/hp/inverter.cir"
```

Each new directory holds an editable inverter per device pair, a native
`process.inc` and `conversion.json` with source URLs, input and output
SHA256 hashes, repeated values and the revision mapping. Include the
numeric library from a different native deck with `.include process.inc`
or a checked design with `models process from "process.inc"`. Use the
model names in the JSON. Keep the inputs and generated files outside Git.

| Selection | Models | Example voltage and length |
|---|---|---|
| `freepdk45-nom`, `freepdk45-ff`, `freepdk45-ss` | nmos and pmos with suffixes `_vtg`, `_vtl`, `_vth`, `_thkox` | 1 V, 45 nm. THKOX trial at 3.3 V, 180 nm |
| `ptm-22HP`, `ptm-22LP` | nmos, pmos | 0.8 V, 0.95 V at 22 nm |
| `ptm-32HP`, `ptm-32LP` | nmos, pmos | 0.9 V, 1 V at 32 nm |
| `ptm-45HP`, `ptm-45LP` | nmos, pmos | 1 V, 1.1 V at 45 nm |
| `ptm-65`, `ptm-90`, `ptm-130` | nmos, pmos | Trials at 1 V, 1.2 V, 1.3 V and the named lengths |

THKOX and conventional 65–130 nm biases are test choices. They carry
no device rating claim. The examples use 200 and 400 nm widths, or
1 and 2 µm for THKOX. At 27 °C a 50 ps input ramp drives a 5 fF output.
Subtract 125 ps from `falling` and 1025 ps from `rising` for delays.

## Why the conversion is explicit

* The [Berkeley release archive](https://bsim.berkeley.edu/models/bsim4/)
  includes [4.0.0](https://bsim.berkeley.edu/BSIM4/BSIM400.zip). Its
  `BSIM400/src/BSIM400.tar.Z` model parameter table in `b4.c` lacks
  `XL`. FreePDK45 VTG and PTM 45 HP both supply a −20 nm correction.
  Removing it changes the device. The [converter](convert.py) keeps XL.
* In ngspice 47, `src/spicelib/parser/inpdomod.c` dispatches MOS levels
  14 and 54 with version 4.0 through 4.5 to BSIM4v5. The original
  `showmod` label still says 4.0. The table header identifies BSIM4v5.
  The conversion writes 4.5 explicitly, keeps the source decimals and
  joins card continuations across blank lines and comments.
* In the three FreePDK45 sections, `nmos_vth` supplies U0 twice and
  `pmos_vtg` and `pmos_vtl` supply TOXREF twice. Only those three repeats
  are accepted, under the [input hashes](files.sha256). The last value
  wins as verified against `showmod`. Taking the first U0 (0.05) in
  place of the last (0.049) changes nominal VTH falling delay from
  40.884 ps to 40.651 ps. The numerical difference exceeds 200 fs.
* Some runs warn that redundant DTOX is ignored. The model setup tests
  TOXE = TOXP + DTOX by exact floating-point comparison. The reader checks
  this identity in decimal arithmetic before accepting any such warning.
  All three fields are retained. The checker records these warnings and
  rejects other simulator warnings.

## Verification and limits

```sh
python3 bench/academic/validate.py "$cache" --fetch --mirch out/mirch-models \
  --ngspice "$NGSPICE" --report "$cache/academic.json"
```

Add `--kit freepdk45-nom` to check only the nominal set. The
[checker](validate.py) runs ngspice 47 with KLU on the original files.
It checks the selected revision, repeated keys and XL against
`showmod`, and every resolved coefficient against Mirch `--inspect`.
At |VDS| = supply, drive VGS to zero or VDS for each polarity.
Require signed DC branch currents within 1 pA plus 1 ppm. The DC fixture
uses the NMOS width for both polarities.

Independently interpolate both half-rail crossings and integrate
signed supply energy from accepted points. Require the correct rails
within 1 mV. Use 0.2 ps plus 0.5% for delay, 0.01 fJ plus 1% for energy.
Refine ngspice Gear from 1 ps to 0.25 ps maximum step and 10⁻⁶ to
10⁻⁷ relative tolerance. Limit the refinement shift to 10% of each
budget. Mirch uses 2 ps maximum step, rtol 10⁻⁴ and atol 10⁻⁶.

With the integrated BSIM4 solver all 21 pairs passed. The largest
discrepancies were 0.772 fA across 84 DC currents, 3.50 fs across
42 delays and 0.00977 fJ across 21 energies. Both programs evaluate
the same underlying Berkeley equations. These checks test translation,
circuit assembly and integration. They provide no silicon validation.

## Sources

[NC State's FreePDK45 v1.4](https://eda.ncsu.edu/freepdk/freepdk45/)
provides 45 nm HSPICE models derived from PTM. The optional downloader
uses a [pinned public mirror](https://github.com/baichen318/FreePDK45/tree/a75cb116a3efd1d3ae05b695285452e6ffbc7ca5/FreePDK45)
for its README and model files only. PTM inputs come directly from
the [Predictive Technology Model project](https://mec.umn.edu/ptm/)
(formerly http://ptm.asu.edu/). See W. Zhao and Y. Cao,
“New generation of predictive technology model for sub-45nm early design
exploration,” IEEE Transactions on Electron Devices 53(11), 2816–2823,
2006, and Y. Cao, [Predictive Technology Model for Robust Nanoelectronic
Design](https://doi.org/10.1007/978-1-4614-0445-3), 2011. The project's
180 nm bulk input declares an earlier BSIM3 model and is outside this tool.
