# IHP SG13G2 low-voltage MOS

For passives, PNP and diodes see the [analog adapter](analog.md).

A process corner supplies the parameters. The device equations come from
IHP's four-terminal PSP103VA Verilog-A source, compiled to a native OSDI
library. Both are needed. The default pair has one finger each, 130 nm
length and 1 µm NMOS / 2 µm PMOS width. Choose `tt`, `ss`, `ff`, `sf` or
`fs`. The [adapter](sg13.py) supports the schematic diffusion formulas
with `m=1`, `trise=0`, `rfmode=0` and no mismatch. Other model families,
HBTs, extracted junctions, statistical sections and RF mode are outside
this adapter. The [stationary noise analysis](../../models/osdi/README.md#stationary-noise)
uses the same isothermal PSP103VA evaluator.

## Build and run

From the repository root on Linux x86-64, set `NGSOURCE` to the
[ngspice 47 source tree](../../models/osdi/README.md#build-the-optional-solver-and-model)
and obtain the OpenVAF Reloaded v24.0.3mob archive as described there.
The solver only needs the OSDI header from ngspice.

```sh
make -j4 osdi NGSOURCE="$NGSOURCE"
python3 bench/ihp/build.py out/ihp-pdk out/openvaf.tgz out/ihp-models --fetch
python3 tools/pdk.py init sg13g2 out/ihp-tt --cache out/ihp-pdk
out/mirch --osdi out/ihp-models/psp103.osdi run out/ihp-tt/inverter.mi
```

With a checkout of [IHP-Open-PDK at e73adb4](https://github.com/IHP-GmbH/IHP-Open-PDK/tree/e73adb4045731ddec21634146d536380057f6a26/ihp-sg13g2/libs.tech),
replace `out/ihp-pdk` with its root and omit `--fetch`. The
[build script](build.py) verifies SHA-256 for six ngspice files, twelve
Verilog-A inputs, the compiler and both generic x86-64 modules. It
preserves existing files and rejects conflicting output. Only load a
trusted local module. The CLI loads native code before it can check the
descriptor. Repeat `--osdi` to load both trusted modules for the
original library, which also declares RF cards.

## Select the original wrapper's diffusion geometry

The [native wrapper check](choices.py) passes the unmodified
`cornerMOSlv.lib` and two `X` calls to both simulators. It verifies the
pinned files and modules before loading either. Supply an OSDI-enabled
ngspice 47 as the last argument.

```sh
python3 bench/ihp/choices.py out/mirch out/ihp-pdk/ihp-sg13g2/libs.tech \
    out/ihp-models "$NGSPICE"
```

At base `47fcc29` the native reader rejected `.if`. With
[instance selection](../../docs/hierarchy.md#select-a-circuit-at-elaboration)
and N-device binding, a 1.2 µm by 350 nm NMOS at 27 °C and
`Vgs = Vds = 1 V` selected three distinct branches. For one finger
the 0.34 µm source and drain end contacts each occupy 0.408 µm².
For two fingers the source still occupies 0.408 µm², while the shared
drain occupies 0.6 × 0.38 = 0.228 µm². Supplying extracted junction
areas and perimeters bypasses both formulas.

| TT case | Drain supply current (µA) | Imaginary current at 1 GHz (µA) |
| --- | ---: | ---: |
| 1 finger | −227.964683 | −7.376669 |
| 2 fingers | −220.061793 | −5.752385 |
| 3 fingers | −217.208946 | −6.044480 |
| 4 fingers | −217.423098 | −5.717895 |
| 2 fingers, supplied junctions | −220.061793 | −5.860635 |

The drain has a 1 V AC drive. The two-finger cases differ by only
3 × 10⁻¹⁸ A at DC but separate by 108 nA in quadrature. Testing DC alone
could miss a stale diffusion area. The largest discrepancy against
ngspice 47 across the two columns was below 5 × 10⁻¹⁹ A. Both hosts
use the same compact equations. The independent checks are the contact
counts, areas, perimeters, selected file lines and unchanged sibling.

The script also checks `mos_tt_stat` seeds 1, 2 and 1. Equal siblings
shared the process variation and returned to their first current
exactly. This tests replay and sharing, without establishing a process
distribution, local mismatch model, RF behavior or agreement with silicon.

## Change the geometry

Some IHP model fields use instance dimensions. For example, IGINVLW
uses W and L, and even finger counts give different source and drain
diffusions. Each generated card binds those fields and its OSDI
instance parameters together. A different width, length, finger count
or `pre_layout` value requires a new card. Bare instance edits that
would leave the binding stale fail. Use `compile_lv` for a new device.
It takes total width and length in metres, integer fingers and
`pre_layout=1` (default) or `0`. The checked range is 0.13–10 µm for L,
at least 0.15 µm per finger and at most 10 µm total width.

```sh
python3 - <<'PY'
from pathlib import Path
from bench.ihp.sg13 import compile_lv

models = Path("out/ihp-pdk/ihp-sg13g2/libs.tech/ngspice/models")
name, card, fields = compile_lv(models, "ff", "n", 1.2e-6, 180e-9, ng=2)
with Path("out/ihp-nfet.cir").open("x") as deck:
    print(card, file=deck)
    print("Vd d 0 1\nVg g 0 0.8", file=deck)
    print(f"M1 d g 0 0 {name} {fields}", file=deck)
    print(".op\n.measure drain_supply i(Vd)", file=deck)
PY
out/mirch --osdi out/ihp-models/psp103.osdi run out/ihp-nfet.cir
out/mirch --osdi out/ihp-models/psp103.osdi --inspect out/ihp-nfet.cir
```

This supply reports about −177.601 µA at 27 °C. Reuse the card once
per identical geometry in a larger circuit. For a sweep, regenerate
the card and instance together for each geometry. `--inspect` shows
the 103.8.2 evaluator version, Mirch dispatch level 103, model fields
and `fixed_*` instance fields. The ngspice wrapper's `LEVEL=103.60`
rounds to 104 for the evaluator's integer parameter. `DTA=0` appears on
both the model and instance in the kit. The compiler checks equality
and places it in the module's instance slot.

## Evidence

Run with an ngspice 47 executable built with OSDI. Add `--report` for
full-precision JSON lines.

```sh
python3 bench/ihp/check.py out/mirch out/ihp-pdk/ihp-sg13g2/libs.tech \
    out/ihp-models "$NGSPICE"
```

[The checks](check.py) compare Mirch against the original ngspice
`.lib` sections and `X` wrappers. Both use the same compiled PSP103VA
equations, so this tests the binding, solver and measurements. Twelve
devices cover both polarities, five corners, one through four fingers,
reversed drain and source, both layout flags and −40, 27 and 125 °C.
Across 144 signed currents and AC components at 1 GHz the largest
absolute discrepancy was 1.28 × 10⁻¹⁷ A, rounded up. The test also
rejects a modified wrapper, wrong library, malformed cards and stale
geometry on a second device sharing a card.

The check also compares inverter noise with the original ngspice
wrappers at all five corners. The TT pair at 27 °C, 0.6 V
gate bias and 5 fF load gave 1.83311 × 10⁻⁹ V²/Hz at the output at
100 Hz. Biases of 0.55, 0.60 and 0.65 V, each swept from 100 Hz through
100 GHz, gave 150 points. The largest relative discrepancy in input or
output power density was 3.57 × 10⁻¹⁰, rounded up. This checks the two
hosts' treatment of the same model at the selected bias points.

At revision `b6517cf` the 1.2 V typical inverter at 27 °C and 0.6 V
input gave 0.90069483367 V out. With a 5 fF load and 10 ps ramps,
the first two 0.6 V crossings were 125.29846 ps and 434.14737 ps.
Against refined ngspice the discrepancies were below 0.40 fs for the
crossings, 30.1 µV for extrema and 0.000013 fC for integrated supply
current. Each solver must refine within one fifth of the respective
0.1 ps, 0.5 mV and 0.005 fC budgets. ngspice used 1 pA absolute
current tolerance after 0.1 pA stalled at the first ramp. These are
observations on that circuit. The generated 25 °C example uses slower
ramps and reports delays relative to the input.

The tighter Mirch run originally stalled just after 100 ps. Gate
charge resides behind a contact resistor at private node GP. Summing
the G and GP current balances cancels that resistor and supplies the
charge scale for interpolating driver current. The solver still checks
both balances separately. The [OSDI bridge](../../src/osdi.cpp) also
checks that the noise-only flow equation fixes the white-noise source
current to zero in every deterministic evaluation.
