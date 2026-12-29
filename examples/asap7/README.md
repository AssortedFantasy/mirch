# Will the ASAP7 mux pass this pulse?

Want to wire your own circuit in `.mi`? [Choose cells by name](../../docs/pdk.md#wire-a-standard-cell-by-name)
or try the [mux driving an extracted inverter](path.md). The native
examples below use positional calls and the full library.

The public [7.5-track cell library](https://github.com/The-OpenROAD-Project/asap7sc7p5t_28/tree/97f13d43256d3c43e76688d90e6d4f708669351c/CDL)
contains schematic LVS netlists and Calibre xACT 3D extractions. The latter
include explicit resistance, capacitance and coupling. Use the
[ASAP7 process setup](../../docs/pdk.md#use-the-corresponding-compiled-model)
to build the CMG 107 module. Run from the project root.

```sh
solver=out/mirch
work=$(mktemp -d)
design="$work/design"
module="$design/process.osdi"
"$solver" pdk init asap7 "$design" --corner tt --cache "$work/models" --fetch --build-module
"$solver" pdk verify "$design" --cache "$work/models"
python3 examples/asap7/cells.py "$work/cells" "$design" --fetch
"$solver" --osdi "$module" run "$design/rvt/mux-schematic.cir" plateau=4p
"$solver" --osdi "$module" run "$design/rvt/mux-extracted.cir" plateau=5p
"$solver" --osdi "$module" run "$design/rvt/mux-extracted.cir" plateau=4p
```

The last command exits nonzero. With 20 ps edges, 4 ps at the high rail
and a 2 fF load, the extracted output reaches about 304 mV. It misses
both 350 mV crossings. In JSON expect `solve=ok`, `status=incomplete`
and two `no_crossing_in_window` results. At 5 ps it just clears the
midpoint. A pair of midpoint crossings says little about noise margin.

## Does the answer survive a corner change?

The same 5 ps extracted pulse passes the midpoint in the typical and
fast corners and misses it in the slow corner. These are refined Xyce
peaks with a fixed load, fixed parasitics and 20 ps input edges.

| High plateau | SS | TT | FF |
|---|---:|---:|---:|
| 4 ps | 31.782 mV | 304.073 mV | 551.766 mV |
| 5 ps | 68.915 mV | 364.742 mV | 586.641 mV |

Use the same caches from the first example and a fresh directory.

```sh
across="$work/across"
"$solver" pdk init asap7 "$across" --cache "$work/models" --all-corners --build-module
python3 examples/asap7/cells.py "$work/cells" "$across"
for corner in tt ff ss
do
    "$solver" --osdi "$across/process.osdi" run "$across/rvt/$corner/mux-extracted.cir" plateau=5p
done
```

The last run reports two missing crossings and exits 1. Each driver
selects a `.lib` section and includes `../mux-extracted.inc`. Edit that
one shared circuit to change the load, stimulus or observations in all
three runs. The procedure checks transistor process variation only.
It does not vary metal resistance, dielectric dimensions or temperature.

## Use a different cell

[The importer](cells.py) places the generated subcircuits in `rvt` under
the design. For another library add `--flavor lvt`, `--flavor slvt`
or `--flavor sram`. Each has 273 standard cells. SRAM here denotes a
threshold option. Each pair of views comes from its own
[pinned sources](../../bench/asap7/files.sha256). Only `--fetch` may download missing inputs.
These public predictive libraries are for research.

In a native circuit in the design directory, include `process.inc` once,
then one of `rvt/schematic.inc` and `rvt/extracted.inc` for the full
library. For faster input processing include just the cells needed.
Here is a complete DC example.

```spice
.include process.inc
.include rvt/extracted/MUX2x1_ASAP7_75t_R.inc
Vdd vdd 0 .7
Vselect sel 0 .7
Xu 0 vdd sel vdd 0 y MUX2x1_ASAP7_75t_R
.temp 25
.op
.measure high v(y)
.end
```

Use **LVS order in both views**. All 273 extracted pin lists differ in
order from their LVS counterparts. For this mux the source extraction
says `VSS VDD S Y B A`, while the circuit above uses `A B S VDD VSS Y`.
The converter checks names case-insensitively and reorders only the
outer formal ports. Internal calls and terminals stay in source order.
Read `cells.json` for the source pin lists, canonical ports, component
counts and file digests.

Every MOS uses the library's drawn length of 20 nm and its stated NFIN.
The importer checks W equals 27 nm times NFIN before omitting that
redundant field, which CMG 107 does not accept. It joins continuation
lines and removes layout metadata following `$`. It retains the device
order, internal hierarchy, separate transistor fingers and all electrical
R and C values. The extracted RVT mux has 11 MOS instances, 195 resistors
and 238 capacitors. Its schematic has ten MOS instances. Differences
between the views can include transistor representation as well as RC.

```sh
"$solver" pdk verify "$design" --cache "$work/models"
python3 examples/asap7/cells.py "$work/cells" "$design" --verify
```

These commands verify the process cards and regenerate the cell library
offline for comparison. Edit the example circuits freely. The library
check excludes editable experiments, including shared test circuits. The [four fixtures](fixtures.py)
drive the mux select, NAND A, full-adder carry input and asynchronous-reset
flip-flop. They use ideal sources at 700 mV and 25 °C. A change of process
corner leaves the extracted parasitic values unchanged.

## Check logic and global supplies across corners

Use the all-corners project `$across` from above. Run with just RVT for
a shorter check, or prepare the other three threshold options once.

```sh
for flavor in lvt slvt sram
do
    python3 examples/asap7/cells.py "$work/cells" "$across" --fetch --flavor "$flavor"
done
python3 bench/asap7/truth.py "$solver" "$across" --osdi "$across/process.osdi" \
    --jobs 4 > "$work/logic.jsonl"
python3 tests/hierarchy/asap7.py "$solver" "$across" --osdi "$across/process.osdi" \
    --jobs 4 > "$work/supplies.jsonl"
```

The [logic check](../../bench/asap7/truth.py) derives Boolean predictions
from the gate functions, drives 0 or 700 mV, and requires the DC output
within 70 mV of its predicted rail. It exercises 169 combinational cells
per threshold option, both views and three process corners. Each gate
reuses its deck across input edits. Gates with up to five inputs see
every combination. Larger gates see both uniform inputs and each single
change from those states. Expect 48,960 vectors with four libraries.
Add `--exhaustive` for all 190,272. To replay one five-input stack, add
`--cell AND5x1_ASAP7_75t_SRAM --corner tt --view schematic` and check the
alternating 01010 input. Logic levels alone cannot establish timing margins.

On Linux x86-64 with the global-net changes and the DC solver from
`0d0c0a0`, the shorter sweep hit 684 convergence failures. Correcting the
extracted wire solve left 12. The [paired contact check](../../tests/dc/README.md)
in `bf5760d` cleared those cases. The exhaustive sweep then passed all
190,272 vectors. The largest rail error was 0.359 mV on the FF extracted
SLVT NOR5xp2. A five-worker run on shared Intel hardware took 145 s
including process startup, deck generation, solving and JSON handling.

The [transient check](../../tests/hierarchy/asap7.py) compares the shipped
fixtures with nested instances using [global VDD](../../docs/hierarchy.md#global-supply-nets)
and the full library. It requires identical edge times, peaks and signed
supply charge. One case should have no crossings. The SS extracted flop
in the SRAM threshold library keeps QN above 350 mV over the entire
300 ps. A separate ngspice 47 replay with a 0.1 ps step cap found a
minimum near 572 mV. Keep the stock stimuli for these checks.

## Compare against the original pin lists

Use ngspice 47 with OSDI and Xyce 7.10.0 with ADMS CMG 107. For the
two RVT views alone, skip the loop and omit `--all-flavors`. For a
shorter run append `--tests mux`. Pass `--report` for JSON lines
containing both resolutions in SI units.

```sh
for flavor in lvt slvt sram
do
    python3 examples/asap7/cells.py "$work/cells" "$design" --fetch --flavor "$flavor"
done
python3 examples/asap7/check.py "$work/cells" "$work/models" "$solver" "$module" \
    "$NGSPICE" "$XYCE" --all-flavors
for corner in ss ff
do
    python3 examples/asap7/check.py "$work/cells" "$work/models" "$solver" "$module" \
        "$NGSPICE" "$XYCE" --corner "$corner" --tests mux
done
```

The [checker](check.py) regenerates the libraries in a private directory
and instantiates every cell to force elaboration. All 2,184 definitions
(273 cells × four libraries × two views) passed that check. The circuit
comparisons cover **twelve TT RVT transients** plus six RVT mux
transients each for SS and FF. The numbers below are
absolute crossing times from refined Xyce traces. Times start at the
beginning of each experiment. All thresholds are 350 mV.

| Observed output | Schematic first edge, ps | Extracted first edge, ps |
|---|---:|---:|
| MUX2x1 Y rising, 100 ps plateau | 53.532 | 75.995 |
| MUX2x1 Y rising, 5 ps plateau | 53.531 | 79.711 |
| MUX2x1 Y rising, 4 ps plateau | 53.532 | No edge |
| NAND2x1 Y falling | 40.939 | 43.510 |
| FAx1 SN rising | 80.048 | 87.586 |
| DFFASRHQNx1 QN falling | 125.277 | 155.476 |

At 4 ps the schematic peaks at 651.359 mV and the extraction at
304.073 mV. At 5 ps the extracted mux peaks at 364.742 mV. It spends
only 5.405 ps above the midpoint. Both engines used for comparison
read the original subcircuit port lists, with the caller wired by name.
The [ASAP7 reference harness](../../bench/asap7/check.py) selects the
CMG 107 implementation in each engine. ngspice shares Mirch's OSDI binary.
Xyce has a separate ADMS implementation of the same equations.

Three failures matter when reproducing the check.

- The first Mirch build failed DC initialization on the extracted NAND
  and adder with residuals around 20 fA. The extracted flip-flop failed
  the backward error check. The later build with corrected DC handling
  (executable SHA-256 starting `43d832f53023`) solved all three at the
  original transient tolerances.
- Without initial voltage estimates ngspice failed the extracted NAND
  operating point. Xyce returned success with singular matrix warnings
  during initialization of the extracted adder. Both engines also
  reported initialization trouble on the flip-flop. On the SS schematic
  mux, ngspice warned about a singular matrix despite exiting successfully.
  It needed a 0 V starting estimate on Y. Read the
  `.nodeset` hints in [original](check.py) before comparing another
  setup. They guide the reference DC iterations. No initial conditions
  or temporary clamps are imposed on the transient.
- The model cards give Xyce's [known EOTACC warning](../../bench/asap7/README.md).
  The harness matches this one specific warning, rejects other warnings
  and checks each waveform for finite samples, completion, edge count,
  order and end rails. The missing pair at 4 ps requires a completed solve.

All 24 cases passed. Mirch used a 1 ps step cap, rtol 10⁻⁴ and
atol 10⁻⁶, then 0.5 ps, 5 × 10⁻⁵ and 10⁻⁷. Both references used Gear
with 0.2 and 0.1 ps caps. Check every edge within 0.1 ps, peak voltage
within 0.5 mV and signed Vdd charge within 5 aC. Each engine must refine
within one fifth of each budget. Maximum differences between the first
Mirch run and either refined reference were 1.457 fs, 13.86 µV and
0.523 aC. These are observed numerical differences on specific stimuli.
They provide no margin for process variation or untested arcs.
