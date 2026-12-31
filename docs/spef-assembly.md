# Connect several extractions

Two dies each have a driver and receiver. Their interposer couples the two
directions through 120 fF. At 400 ps, will the east receiver see a high?

```sh
p=examples/spef/stack
out/mirch spef --assemble "$p/package.json" --stitch link > out/link.inc
diff "$p/link.inc" out/link.inc
out/mirch run "$p/stack.cir" opposite=0
out/mirch run "$p/stack.cir" opposite=1
```

In this [MOS example](../examples/spef/stack/stack.cir) the east receiver
output crosses 0.5 V at 366 ps with both drivers switching the same way.
Reverse the other launch and it crosses at 769 ps. At the sample the
output changes from 0.860 V to 0 V. A [separately wired control](../tests/spef/assembly.py)
bypasses both the importer and hierarchy binding.

## Choose the electrical joints

The [assembly file](../examples/spef/stack/package.json) has three parts.
The two dies reuse one SPEF with different corner selections. Each part has
its own name map, pin syntax and units. The first joint is

```json
"westOut": ["west/send", "bridge/west.O|pad"]
```

Only these two pins share a node. The next joint, `eastIn`, is at the
other end of **400 Ω** of wire. Both belong to the logical net `ab`.
Giving the net a name never shorts its distributed nodes.

* `parts` maps a simple instance name to a file `path` relative to the JSON.
  Use SPEF, gzip or a [snapshot](spef.md#reuse-a-large-extraction).
  Each part optionally takes `corner`, a `nets` array and a coupling `hops`
  count. Select both sides of every coupling. Compose before compacting
  or reducing.
* `joins` maps a joint to two or more distinct `part/exact-pin` names.
  Use expanded `*I` or `*P` names. A pin can appear in one joint.
  Everything else stays in its part's namespace. Each connected net
  must still have an exposed pin.
* `nets` optionally gives a merged net a label. Name one constituent,
  e.g. `"bridge/forward": "ab"`. Distinct nets require distinct labels.
  For an exposed `*P` use a label or an explicit [binding](spef.md#insert-wiring-into-a-transistor-deck)
  to select the host node. In the default mapping `west/tx:Z` becomes
  `Xwest.Xtx.Z`.
* With `--emit`, connect the exposed pins yourself. With `--stitch`,
  Mirch checks the host terminals. Add `--json` to see the parts,
  original pins, joints, component origins and probe map. In the full
  example `Xlink.n_westOut` probes the first joint. The edit
  `Xlink.Rbridge_16.r=200` changes the first 180 Ω segment.
  Terminal-only exports can remove internal probes and edit handles.

```python
from mirch.spef import read_assembly

network = read_assembly("examples/spef/stack/package.json")
link = network.stitch("link")
print(link.nodes["westOut"])
print(link.deck)
```

For in-memory extractions, `mirch.spef.assemble(parts, joins, nets=..., overlaps=...)`
takes a name-to-network dictionary and the same connection rules.

## Who owns the parasitic?

Two extractors may both put an element of the same kind across the
same joints, or between one joint and ground. Specify the physical
interpretation in `overlaps`. For example, *if* two extractors report
the same pad capacitance, use

```json
"overlaps": [
  {"kind": "C", "between": ["westOut", "0"], "mirrors": ["west", "bridge"]}
]
```

`mirrors` retains the first part listed and checks matching counts and
values at the selected corners, allowing four floating-point steps for
unit conversion. `parallel` keeps all copies. Both require exactly the
participating parts. The same rules cover `"kind": "R"`. Ideal straps
count as shorts when locating plates. Use the alphabetically first joint
of a shorted group for a plate. Redundant ideal shorts are recorded.

In a 1 ps ramp test, counting a 50 fF coupling twice takes a quiet
victim from 0.332 V to 0.499 V and changes the answer at 0.4 V.
Mirch can flag an ambiguous pair of nodes. It cannot tell whether the
same geometry was extracted twice under different internal nodes.
Check the extraction boundaries, device loads and return reference.
All parts share SPICE ground.

See the [OpenROAD bond replay](../bench/spef/bond.md) for an independent
check of the delay and the capacitance downstream of a bond.
