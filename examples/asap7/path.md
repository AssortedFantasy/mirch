# The mux crossed. Did the receiver?

A designer watching an extracted mux sees the output reach 572 mV on a
700 mV rail. Did the next stage see a pulse? [Run this circuit](../../docs/pdk.md#wire-a-standard-cell-by-name).
Change the high plateau from 4 ps to 5 ps. Now change only the transistor corner.

The [checked circuit](path.mi) connects the mux directly to an inverter.
Both use the same process, supply and view. The input rises after 20 ps
and takes 20 ps in each direction. The mux data pins are tied to the rails.
A 2 fF load sits **after the inverter**. The
[single-cell example](README.md) put that load directly on the mux.

| View | Corner | Plateau | Mux peak | Inverter minimum | Time below 350 mV |
|---|---|---:|---:|---:|---:|
| Schematic | TT | 4 ps | 740.15 mV | −6.26 mV | 26.15 ps |
| Extracted | TT | 4 ps | 571.59 mV | 423.43 mV | No crossing |
| Extracted | TT | 5 ps | 635.50 mV | 261.87 mV | 10.92 ps |
| Extracted | SS | 5 ps | 179.45 mV | 695.41 mV | No crossing |
| Extracted | FF | 5 ps | 705.05 mV | 1.25 mV | 23.93 ps |

These are refined Xyce results. All three simulators agreed about
crossings. A midpoint at one node cannot establish switching at the next
one. A 10.92 ps pulse there cannot establish capture by a flip-flop.
The input source and rails are ideal, both cells use RVT at 25 °C and
the project has no inter-cell wire parasitics. Metal and coupling within
the extracted cells stay fixed across process sections.

## Reproduce the checks

After [preparing the design](../../docs/pdk.md#wire-a-standard-cell-by-name),
set `NGSPICE` and `XYCE` to [the reference executables](../../docs/references.md).
Use the same ASAP7 cache as for `pdk init` and `pdk cells`.

```sh
cache=${XDG_CACHE_HOME:-$HOME/.cache}/mirch/asap7
solver=out/models/mirch
model=out/logic/process.osdi
python3 tests/pdk/cells.py "$cache" "$solver" "$model"
python3 examples/asap7/path_check.py "$cache" "$solver" "$model" "$NGSPICE" "$XYCE" --report
```

The [first check](../../tests/pdk/cells.py) instantiates every RVT cell
in both views, reverses the argument order and tries a misspelled pin,
a changed fin count, a missing corner and an edited library with a
matching edited manifest. A TT → SS → FF → TT stream at a 25 ps plateau
has to match fresh processes including section and source provenance.
To elaborate all 2,184 cell definitions, prepare the remaining flavors and
repeat with `--all-flavors`.

```sh
for flavor in lvt slvt sram
do
    "$solver" pdk cells out/logic INVx1 --flavor "$flavor" --fetch
done
python3 tests/pdk/cells.py "$cache" "$solver" "$model" --all-flavors
```

The [second check](path_check.py) builds the two-cell path from scratch.
Xyce 7.10.0 and ngspice 47 read the original CDL port lists. The harness
maps the nets by name and removes the redundant W field and layout
annotations. Xyce uses its own CMG 107 implementation. ngspice shares
the compiled device module with Mirch. Both references integrate with
Gear at 0.2 and 0.1 ps step caps and check the entire 300 ps trace for
finite values, event order and end rails.

Mirch uses 1 and 0.5 ps caps, relative tolerances of 10⁻⁴ and 5 × 10⁻⁵
and absolute tolerances of 1 and 0.1 µV. The budgets from the
[single-cell check](README.md#compare-against-the-original-pin-lists)
are 0.1 ps per edge, 0.5 mV per extremum and 5 aC for signed supply
charge. Each engine must refine within one fifth of these budgets.
Against either fine reference, the first Mirch grid differed by at
most 1.36 fs, 34.1 µV and 0.355 aC in this run.
