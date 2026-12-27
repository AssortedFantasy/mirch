# Which cells actually moved to the slow corner?

The [extracted mux and inverter](../asap7/path.md) can live in different
libraries. Give each stage its [own namespace](stages.mi), keeping both
on the same ASAP7 cards. A 5 ps select plateau produces a pulse at the
receiver under nominal conditions. Does it survive at SS?

| Mux | Inverter | Receiver minimum | Time below 350 mV |
|---|---|---:|---:|
| TT | TT | 261.853 mV | 10.924 ps |
| TT | SS | 338.432 mV | 4.481 ps |
| SS | SS | 695.410 mV | No crossing |
| FF | FF | 1.249 mV | 23.931 ps |

Setting only `receiver.process.section=ss` gives a perfectly valid
answer to a different question. The mux still drives the inverter as
a typical part. One more edit removes the crossing.

## Try it

Use the [ASAP7 standard cell setup](../../docs/pdk.md#wire-a-standard-cell-by-name)
to create and verify `out/logic` with MUX2x1 and INVx1. Then run the
[Python application](stages.py) from the root.

```sh
cp examples/python/stages.mi out/logic/
PYTHONPATH=python python3 examples/python/stages.py out/models/mirch out/logic
```

`ProcessCorners.bind(project, sample)` uses a recorded answer and the
project's `process.json` to find **every named model import**, including
imports nested inside components. It requires a single process library
built with `--all-corners`. Check `group.namespaces` and `group.sections`
to see what it found. For example, inside a [recorded study](../../docs/stream.md#use-ordinary-python),

```python
from mirch import ProcessCorners

group = ProcessCorners.bind(project, board.ask())
mixed = board.edit("receiver.process.section", "ss").ask()
slow = group.ask(board, "ss")
group.check(mixed, "ss")  # ValueError naming driver.process.section
```

The grouped request sets all sections and checks the recorded bindings
before returning the answer. A conflicting existing edit raises
`ValueError`. Manually chosen mixed corners remain useful for diagnosis.
The checks cover the recorded model imports, input paths and hashes,
solver and OSDI module. They do not vary inline devices, interconnect,
temperature or supply voltage. The helper reads a manifest and compares
hashes. Verify the project separately using `pdk verify` and
`pdk cells ... --verify`. Keep modules explicit and trusted.

## Independent check of the mixed case

The [reference check](../../tests/python/stages_reference.py) uses the
original extracted CDL pins in ngspice 47. Only the inverter's two
transistors refer to newly named SS model cards. The mux uses TT.
With the same verified ASAP7 cache as for `pdk cells`, set `NGSPICE`
to the [reference executable](../../docs/references.md) and run

```sh
cache=${XDG_CACHE_HOME:-$HOME/.cache}/mirch/asap7
python3 tests/python/stages_reference.py "$cache" out/logic out/models/mirch "$NGSPICE"
```

At 0.2 and 0.1 ps step caps, ngspice found minima of 338.459 and
338.457 mV. The refined pulse lasted 4.476 ps. Both engines share the
same BSIM-CMG module. The check uses the [two-cell error budgets](../asap7/path.md#reproduce-the-checks)
including refinement of both engines. The earlier three-way comparison
also checks the uniform corners against Xyce's separate CMG equations.

## Does a smaller settling time mean faster recovery?

Ask when the receiver stays above 350 mV until 200 ps. The comparison
reports the model section of both stages, including the unchanged mux.

```sh
out/models/mirch --osdi out/logic/process.osdi compare out/logic/stages.mi \
  --vary receiver.process.section tt ss --minimize ready 1ps \
  --ask 'ready = settled(step.v(sink.Y), lower=rail/2, from=20ps, to=200ps)'
```

The mixed pair recovers about 3.04 ps earlier than the nominal pair.
At uniform SS, `ready` is **20 ps**. The receiver was already above the
threshold and stayed there. Keep `dip` and `recovery` in the experiment
to tell a disappearing pulse from a faster recovery.

The reference check above goes from the mixed pair to uniform SS and
back to TT in one Python study. At TT it repeats the fifth refinement
level of [a deck comparison](../../bench/decision/README.md), with
a 62.5 fs step cap, relative tolerance 10⁻⁶ and absolute tolerance 10 nV.
This exposed a Newton stall just after the select ramp started at 20 ps.
With the short-step charge correction, Mirch found 94.1461 ps for both
`ready` and `recovery`. The original-order ngspice trace with a 0.1 ps
step cap has just one returning edge, at 94.1456 ps.
