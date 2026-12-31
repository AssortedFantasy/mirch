# Simulate routed wires from SPEF

Use `mirch spef` on the source build after 0.2.0. It reads distributed
resistance and capacitance, including coupling to nearby wires. Supply
the cell models, loads, stimulus and measurements in your circuit.
The importer uses Python 3.10+ and the standard library.

## One pair, two arrival times

```sh
make -j4
out/mirch spef examples/spef/pair.spef --net 'lane[0]'
out/mirch spef examples/spef/pair.spef --emit pair > out/pair.inc
cp examples/spef/pair.cir out/pair.cir
out/mirch run out/pair.cir
```

In the [testbench](../examples/spef/pair.cir) the second line falls as
the first rises. The receiver crosses 0.5 V at **149.13 ps**. Change
`pulse(1 0` to `pulse(0 1` on Vb. The crossing moves to **79.82 ps**.
Both wires have 1 kΩ series resistance and 100 fF to ground. The
[50 fF between them](../examples/spef/pair.spef) carries no current for
equal motion. With complementary motion the voltage across it changes
twice as fast, doubling the effective time constant from 100 to 200 ps.

The [generated include](../examples/spef/pair.inc) exposes each `*P`
port and `*I` instance terminal in file order. Its comments identify
each pin. For example, `Xbus a y b z pair` connects `a` to A, `y` to
top/rx:D0, `b` to B and `z` to top/rx:D1. Connect your transistor
drains and receiver gates in place of those nodes. Remove the original
ideal connection between each driver and load or it will bypass the wire.

## Find a victim and its neighbors

```sh
out/mirch spef chip.spef.gz --list
out/mirch spef chip.spef.gz --net 'req_msg[17]' --json
out/mirch spef chip.spef.gz --net 'req_msg[17]' --net 'req_msg[23]' \
    --boundary ground --emit bus > out/bus.inc
```

These two nets come from the [public GCD example](../bench/spef/README.md).
The [clock example](../bench/spef/README.md#did-every-clock-receiver-make-it)
shows why checking the first receiver can miss seven late pins.
Copy names exactly from `--list`. SPEF spelling, including backslashes,
hierarchy and case, distinguishes nets. The reader expands `*NAME_MAP`
references such as `*42:A` using the declared `*DELIMITER`. It generates
short local identifiers to avoid SPICE name collisions.
Internal connections use [explicit local names](hierarchy.md#global-supply-nets)
such as `./n1`, so a host declaration like `.global N1` cannot tie a
wire to a supply. The manifest and probes use `n1` and `v(Xbus.n1)`.

- With no `--net`, emission selects every distributed net. Repeat `--net`
  to select a set. `--hops 1` adds all neighbors reached by a nonzero
  coupling capacitor. Growth uses both directions even for one-sided records.
- Emission refuses to cut a coupling capacitor by default. Include its
  neighbor, or use `--boundary ground` to hold the omitted endpoint at
  zero volts. This approximation can miss a glitch. The include reports
  how much was grounded. JSON identifies every affected record.
- With `--boundary ports`, retain the capacitors and expose one extra pin
  per distinct outside node, after the selected terminals. Connect those
  pins to known waveforms or to the rest of the network. The JSON
  `outside` map gives each far endpoint's owning net, or `null` for a
  missing network. When connecting two cuts, include a shared capacitor
  on **one side only**. Two copies would double its current.
- Add `--json` to `--emit NAME` for the definition, source lines, original
  element indices, SI values and node mapping. A resistor recorded on line
  32 becomes `R32`. Edit it with `Xbus.R32.r=2k` on the example circuit,
  or measure its current with `i(Xbus.R32)`. Regenerate the mapping after
  editing the SPEF file.
- Use `--corner min`, `--corner typ` or `--corner max` for triplets.
  This selects a column in file order, independently of transistor corners.
  Scalar entries apply to every column. Use `-` for plain text on stdin.

## Bind by pin name in Python

```python
from mirch.spef import read_spef

design = read_spef("examples/spef/pair.spef")
print(design.neighbors("lane[0]"))  # Farads by neighboring net
w = design.extract("lane[0]", hops=1)
print(w.subckt())
print(w.instance({"A": "a", "B": "b", "top/rx:D0": "y", "top/rx:D1": "z"}))
```

`read_spef` accepts a path or open text stream. Reuse the parsed design
across selections. `instance` requires every terminal exactly once.
Give open loads distinct external node names. Reusing a node ties those
pins together. Use `w.manifest()` for the mapping and `w.summary()` for
physical element totals.

## Reproduce a glitch with an external aggressor

```sh
out/mirch spef examples/spef/pair.spef --net 'lane[0]' --boundary ports --emit victim > out/victim.inc
```

The third pin is the far plate of the 50 fF capacitor, `top/rx:D1`.
Run this circuit beside the include. The ramp injects 5 mA for 10 ps
into the parallel combination of 1 kΩ and 150 fF. Expect
5 V × (1 − exp(−10/150)) = **322.47 mV** at the end of the ramp.
Grounding the omitted endpoint would give zero.

```spice
.include "victim.inc"
Xv 0 quiet far victim
Va far 0 pulse(0 1 10p 10p 10p 2n 5n)
.tran to=250p
.measure peak v(quiet) at=20p
```

The voltage here is imposed **at the capacitor plate**. Driving that
pin with a waveform measured at the other end of a long wire can give
a different answer. Keep both nets when their loads interact.

## Which parts need a transient solve?

For passive trees behind ideal voltage sources, Mirch can solve the
[observed RC modes](../bench/spef/README.md#isolate-work-behind-an-ideal-driver)
directly. The JSON reports `stats.method` as `rc-forest` and
`stats.active_states` counts the free wire nodes retained. Zero timesteps
means a continuous response was evaluated. Automatic selection requires
an unobserved region. Use `--extract` to try the method on fully observed
trees as well. The direct eigensolve covers up to 48 free nodes per
measured component, including neighboring wires linked by capacitance.
Larger components, terminal-current requests, traces and unsupported
source or probe types keep the other solver paths. A saved waveform can
therefore exercise a different method. Use `tran.method=bdf` for an
independent numerical replay.

## Scope and checks

This is a line-oriented distributed RC subset. One record goes on each
line. Resistance units are OHM or KOHM. Supported capacitance units are
F, NF, PF and FF. Each scale must be positive. Ground capacitors return
to SPICE node 0. Neither the `*D_NET` total nor pin load metadata `*L`
adds a second capacitor. Check `design_flow` and the extractor's pin
capacitance policy before adding device loads. Header totals can follow
different coupling conventions and are reported separately.

Parallel elements survive. For two-sided coupling, both nets must list
the same multiset of values between the same nodes across all columns. Only the first
copy is emitted. A zero-ohm resistor becomes an ideal 0 V source. Additional
shorts closing a short-only loop, self-loops and zero capacitors are
counted as omissions. Every selected net needs pins and a resistive path
between its terminals and internal storage nodes. A declared `*N` belongs
to that net, even on a one-sided coupling. A used `*PORTS` entry must
have a matching `*P`. The JSON retains `*C` coordinates in source units.

The reader rejects unsupported sections such as reduced `*R_NET` models
and inductance, unresolved map entries, duplicate ownership and malformed
elements. It does not stitch hierarchy across files, infer missing cell
connections, import a logic netlist or compare geometry with a layout.
The whole file is parsed and indexed in memory. Only the selected RC
network is emitted. Run `python3 tools/test.py spef` for the small checks.
